"""Independent integer replay of the five-frame files and all activation settings."""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import gzip
import json
from pathlib import Path
from struct import Struct


CAL = Path(__file__).resolve().parents[2] / "calibration"
PREFIX = Struct(">4sIIIHHHH")
HASH_BYTES = 32
UNIT = 1 << 532


def read(path):
    buf = path.read_bytes()
    return json.loads(gzip.decompress(buf) if path.suffix == ".gz" else buf)


def fields(buf, count, width):
    integer = int.from_bytes(buf, "little")
    assert integer >> (width * count) == 0
    return [(integer >> (i * width)) % (1 << width) for i in range(count)]


def packet_tables(path, shape, baseline_pin):
    """Read primitives directly from the bytes in the declared frame order."""
    raw = path.read_bytes()
    cursor = 0
    frames = []
    for ordinal in range(5):
        tag, m, k, g, u, w, v, h = PREFIX.unpack_from(raw, cursor)
        assert tag == b"Q4E1" and [m, k] == shape and g * 64 == m
        max_offset = 1046 + (32 * m - 1).bit_length() + 2 * (k - 1).bit_length()
        max_change = 517 + 2 * (k - 1).bit_length()
        assert w >= 1 and u + w <= max_offset and h >= 1 and v + h <= max_change
        start = cursor + PREFIX.size
        split = start + (2 * w + 7) // 8
        end = split + (2 * g * h + 7) // 8
        assert sha256(raw[cursor:end]).digest() == raw[end:end + HASH_BYTES]
        if ordinal == 0:
            assert sha256(raw[cursor:end + HASH_BYTES]).hexdigest() == baseline_pin
        offsets = [a << u for a in fields(raw[start:split], 2, w)]
        delta = []
        for word in fields(raw[split:end], 2 * g, h):
            assert word != 1
            sign = -1 if word % 2 else 1
            delta.append(sign * (word // 2) * (1 << (219 + v)))
        frames.append([(offsets[t], *delta[t::2]) for t in range(2)])
        cursor = end + HASH_BYTES
    assert cursor == len(raw)

    tables = []
    for task in range(2):
        base = frames[0][task]
        deltas = [[b - a for a, b in zip(base, frame[task], strict=True)]
                  for frame in frames[1:]]
        menus = []
        for mask in range(16):
            active = [index for index in range(4) if mask >> index & 1]
            menus.append(tuple(v + sum(deltas[j][i] for j in active)
                               for i, v in enumerate(base)))
        tables.append(menus)
    return tables


def check_cells(rows, tables):
    """Recover the polynomial coefficients directly from the four cell values."""
    nonzero = sum(a[1][1] + a[0][0] != a[1][0] + a[0][1]
                  for row in rows for a in row)
    for task, menu in enumerate(tables):
        for mask, (offset, *steps) in enumerate(menu):
            by_group = []
            for row in rows:
                block = row[4 * task:4 * task + 4]
                by_group.append([sum(cell[w][mask >> j & 1] for j, cell in enumerate(block))
                                 for w in (0, 1)])
            assert offset == sum(first for first, _ in by_group)
            assert steps == [second - first for first, second in by_group]
    return nonzero


def count_failed_corrections(tables):
    groups = len(tables[0][0]) - 1
    all_bits = (1 << groups) - 1
    even = sum(1 << j for j in range(0, groups, 2))
    failures = 0
    for weights in (0, all_bits, even, all_bits ^ even):
        for menu in tables:
            for row in menu:
                discrepancy = sum(row[j + 1] - menu[0][j + 1] for j in range(groups)
                                  if weights >> j & 1)
                failures += discrepancy != 0
    return failures


def pareto(points):
    kept = []
    for second, first in sorted(points):
        if not kept or first < kept[-1][1]:
            kept.append((second, first))
    return kept


def fixed_activations(first, second):
    """Keep the efficient sums after each group, in the original group order."""
    offset_b, offset_a = second[0], first[0]
    points = [(0, 0)]
    trades = 0
    for db, da in zip(second[1:], first[1:], strict=True):
        if db <= 0 and da <= 0:
            offset_b += db
            offset_a += da
        elif db < 0 or da < 0:
            shifted = [(b + db, a + da) for b, a in points]
            points = pareto(points + shifted)
            trades += 1
    return [(b + offset_b, a + offset_a) for b, a in points], trades


def every_branch(tables):
    overall = []
    sizes = {}
    for activation in range(256):
        curve, trades = fixed_activations(tables[0][activation % 16], tables[1][activation // 16])
        sizes[activation] = len(curve), trades
        if activation == 0:
            original = curve
        overall = pareto(overall + curve)
    return original, overall, sizes


def all_weights(rows):
    """Gray-order enumeration leaves only the best independent inputs per weight mask."""
    costs = [[sum(row[j][0][x] for row in rows) for x in (0, 1)] for j in range(8)]
    differences = [[[c[1][x] - c[0][x] for x in (0, 1)] for c in row] for row in rows]
    frontier = []
    for number in range(1 << len(rows)):
        if number:
            bit = number & -number
            sign = 1 if (number ^ (number >> 1)) & bit else -1
            for pair, change in zip(costs, differences[bit.bit_length() - 1], strict=True):
                pair[0] += sign * change[0]
                pair[1] += sign * change[1]
        first = sum(map(min, costs[:4]))
        second = sum(map(min, costs[4:]))
        if all(second < b or first < a for b, a in frontier):
            frontier = pareto(frontier + [(second, first)])
    return frontier


def check_meter(tables, proof, old, sol):
    """Independently price the published sequence of logical admissions to the search."""
    used = peak = operations = 0
    for kind, retained in (("original", 0), ("joint", len(old))):
        envelope = []
        for branch in proof[kind]["branches"]:
            x = branch["x"]
            first, second = tables[0][x % 16], tables[1][x // 16]
            curve, _ = fixed_activations(first, second)
            shifts = [(abs(b), abs(a)) for b, a in zip(second[1:], first[1:], strict=True)
                      if a * b < 0]
            shifts.sort(key=lambda pair: Fraction(pair[1], pair[0]), reverse=True)
            points = [(0, 0)]
            work = 0
            hold = retained + len(envelope)
            peak = max(peak, hold + 1)
            for db, gain in shifts:
                n = len(points)
                work += 2 * n
                peak = max(peak, hold + 3 * n)
                points = pareto(points + [(b + db, a - gain) for b, a in points])
            assert work == branch["work"] and len(points) == len(curve)
            used += 1 + work
            operations += 1 + len(shifts)
            if envelope:
                n = len(envelope) + len(curve)
                used += n
                peak = max(peak, retained + 2 * n)
                operations += 1
            envelope = pareto(envelope + curve)
    trace = proof["trace"]
    assert (used, peak, operations) == (trace["used"], trace["peak"], trace["operations"])
    if sol["blind"] is not None:
        amount = 1 << (len(tables[0][0]) - 1)
        assert sol["blind"] == {"tested": amount, "size": len(envelope)}
        used += amount
        peak = max(peak, len(old) + len(envelope) + 2 * amount)
        operations += 1
    meter = sol["meter"]
    assert (used, peak, operations) == (meter["used"], meter["peak"], meter["operations"])


def signed_eliminations(rows, proof, baseline, sizes):
    """Check each stored certificate on its full remaining box."""
    weights = [(0, 1) for _ in rows]
    inputs = [(0,) if baseline else (0, 1) for _ in range(8)]
    for kind, index, keep, *bounds in proof["reductions"]:
        if kind == "x":
            assert len(inputs[index]) == 2
            values = [[row[index][w][1] - row[index][w][0] for w in available]
                      for row, available in zip(rows, weights, strict=True)]
            lo, hi = sum(map(min, values)), sum(map(max, values))
            assert bounds == [lo, hi]
            inputs[index] = (keep,)
        else:
            assert kind == "w" and len(weights[index]) == 2
            intervals = []
            for start in (0, 4):
                cells = rows[index][start:start + 4]
                changes = [sum(cell[1][x] - cell[0][x] for cell, x in zip(cells, xs, strict=True))
                           for xs in product(*inputs[start:start + 4])]
                intervals.append([min(changes), max(changes)])
            assert intervals == bounds
            lo = min(pair[0] for pair in intervals)
            hi = max(pair[1] for pair in intervals)
            weights[index] = (keep,)
        assert (keep == 0 and lo >= 0) or (keep == 1 and hi <= 0)
    assert proof["choices_x"] == [list(xs) for xs in inputs]
    assert proof["remaining_w"] == weights.count((0, 1))
    branches = {sum(x << i for i, x in enumerate(xs)) for xs in product(*inputs)}
    assert branches == {d["x"] for d in proof["branches"]}
    assert len(branches) == len(proof["branches"])
    for branch in proof["branches"]:
        assert sizes[branch["x"]] == (branch["width"], branch["trades"])
    return len(proof["reductions"])


def check_witness(rows, point):
    second, first, mask = point
    g = len(rows)
    assert 0 <= mask < 1 << (g + 8)
    costs = [0, 0]
    for index, row in enumerate(rows):
        for j, cell in enumerate(row):
            costs[j // 4] += cell[mask >> index & 1][mask >> (g + j) & 1]
    assert costs == [first, second]


def archived_costs(rec):
    old_dir = CAL.parents[1] / "tc-overnight/shared/tables"
    pos = rec["pos"]
    earlier = read(old_dir / f"projection-{pos:03}.json.gz")
    data = earlier["costs"]
    assert earlier["bank"] == rec["bank"] and data["sizes"] == rec["shape"] + [32, 32]
    assert data["x_sha256"] == rec["check"]["x"]["hashes"][0]
    step = data["gcd"] << (532 + data["unit"])
    for group, cells in enumerate(rec["blocks"]):
        original = data["rows"][64 * group:64 * (group + 1)]
        for w, task in product((0, 1), repeat=2):
            assert step * sum(row[w][task] for row in original) == sum(
                cell[w][0] for cell in cells[4 * task:4 * task + 4])
    return 4 * len(rec["blocks"])


def first_at(curve, budget):
    i = bisect_right(curve, budget, key=lambda point: point[0]) - 1
    return curve[i][1] if i >= 0 else None


def check_public_reader(raw, curve):
    import sys
    sys.path.insert(0, str(CAL))
    from packet import at
    checks = 0
    for second, _ in curve:
        for tick in (Fraction(second) - Fraction(1, 2), Fraction(second), Fraction(second) + Fraction(1, 2)):
            expected = first_at(curve, tick)
            answer = at(raw, tick / UNIT)
            if expected is None:
                assert answer["status"] == "infeasible"
                assert Fraction(answer["minimum_second"]) * UNIT == curve[0][0]
            else:
                assert answer["status"] == "attained"
                assert Fraction(answer["first"]) * UNIT == expected
                assert Fraction(answer["second"]) * UNIT <= tick
            checks += 1
    return checks


def main():
    assert __debug__
    pins = read(CAL.parent / "plans/qwen-pins.json")
    reported = read(CAL / "report.json")
    counts = Counter()
    widths = Counter()
    no_gain, feasibility_only = [], []
    for layer_file in sorted((CAL / "clipping").glob("layer-*.json.gz")):
        for rec in read(layer_file)["rows"].values():
            pos = rec["pos"]
            rows = rec["blocks"]
            g = len(rows)
            wire = CAL / "packets" / f"{pos:03}.q5"
            sol = read(CAL / "curves" / f"solve-{pos:03}.json.gz")
            proof = sol["curve"]
            tables = packet_tables(wire, rec["shape"], pins["sketches"][pos])
            nonzero = check_cells(rows, tables)
            assert nonzero == rec["check"]["packets"]["nonzero"]
            failures = count_failed_corrections(tables)
            assert failures == rec["check"]["packets"]["errors_reuse"]
            counts["failed_constant_correction"] += failures
            old, new, sizes = every_branch(tables)
            for key, curve in (("old", old), ("new", new)):
                assert curve == [(b, a) for b, a, _ in proof[key]]
                for witness in proof[key]:
                    check_witness(rows, witness)
            assert first_at(new, old[0][0]) <= old[0][1]
            thresholds = sorted({b for b, _ in old + new if b >= old[0][0]})
            gains = [(first_at(old, b) - first_at(new, b), b) for b in thresholds]
            assert min(gains)[0] >= 0 and old[0][0] >= new[0][0]
            improved = sum(delta > 0 for delta, _ in gains)
            if improved == 0:
                no_gain.append(pos)
                if old[0][0] > new[0][0]:
                    feasibility_only.append(pos)
            changes = proof["changes"]
            assert changes["cells"] == len(gains) and changes["improved"] == improved
            assert changes["minimum"] == list(min(gains)) and changes["maximum"] == list(max(gains))
            assert changes["feasible_gain"] == old[0][0] - new[0][0]
            assert changes["endpoint_gain"] == old[-1][1] - new[-1][1]
            width = max(n for n, _ in sizes.values())
            widths[g] = max(widths[g], width)
            counts.update(maps=1, branches=256, old=len(old), new=len(new), cells=len(gains),
                          improved=improved, improved_maps=int(improved > 0), interactions=8 * g,
                          nonzero=nonzero, conflicts=int(len(new) > 1), strict=int(min(gains)[0] > 0))
            counts["earlier_feasible"] += new[0][0] < old[0][0]
            counts["better_terminal"] += new[-1][1] < old[-1][1]
            for key in ("original", "joint"):
                counts["reductions"] += signed_eliminations(rows, proof[key], key == "original", sizes)
            needs_blind = g == 2 or (g == 14 and pos < 14)
            assert (sol["blind"] is not None) == needs_blind
            if needs_blind:
                assert all_weights(rows) == new
                counts["exhaustive_maps"] += 1
                counts["weight_masks"] += 1 << g
            check_meter(tables, proof, old, sol)
            assert sol["outcome"] == "ok"
            assert sol["meter"]["used"] <= sol["inputs"]["work"] == 50_000_000
            assert sol["meter"]["peak"] <= sol["inputs"]["slots"] == 1_000_000
            summary = reported["all"]["maps"][pos]
            assert (summary["n_new"], summary["n_old"], summary["interactions"]) == (len(new), len(old), 8*g)
            if pos == 9:
                counts["archived_tile_costs"] = archived_costs(rec)
                counts["boundary_queries"] = check_public_reader(wire.read_bytes(), new)
                print("Map 009 activation and weight masks",
                      [(hex(s >> g), hex(s % (1 << g))) for _, _, s in proof["new"]])
            if pos == 1:
                assert len(new) == 1
                values = []
                for x in (0, 16):
                    values.append(tuple(menu[(x >> (4*t)) % 16][0] + menu[(x >> (4*t)) % 16][2]
                                        for t, menu in enumerate(tables)))
                assert values[0][0] == values[1][0] == new[0][1]
                assert values[0][1] == new[0][0] < values[1][1]
                print("Map 001 second losses for equal first loss",
                      [format(second / UNIT, ".9f") for _, second in values])
            if pos == 14:
                assert len(new) == 1 and proof["joint"]["remaining_w"] == 1
                assert len(proof["joint"]["branches"]) == 4
    assert counts["maps"] == 168
    print("Integer replay", dict(sorted(counts.items())))
    print("Largest single-activation frontier by group count", dict(sorted(widths.items())))
    print("No strict common-budget improvement", sorted(no_gain))
    print("Feasibility-only improvements", sorted(feasibility_only))


if __name__ == "__main__":
    main()
