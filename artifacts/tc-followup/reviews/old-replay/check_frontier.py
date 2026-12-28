"""Check archived accounting and reprove selected claims with bounded searches."""

from bisect import bisect_right
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import groupby, pairwise
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[4] / "artifacts"
OLD = ROOT / "tc-overnight"
NEW = ROOT / "tc-followup" / "frontier"
sys.path.insert(0, str(NEW))
import run


def read(path):
    return json.loads(path.read_bytes())


def digest(points):
    return sha256(b"".join(f"{b} {a} {t:x}\n".encode("ascii") for b, a, t in points)).hexdigest()


def receipts():
    setup, *log = map(json.loads, (NEW / "timing.jsonl").read_text().splitlines())
    assert setup["driver"] == sha256((NEW / "run.py").read_bytes()).hexdigest()
    assert round(setup["setup_s"], 3) == 0.082
    snapshot = sha256((OLD / "SHA256SUMS").read_bytes()).hexdigest()
    records, size = {}, 0
    for item in log:
        name = item["case"]
        raw = (NEW / "receipts" / f"{name}.json").read_bytes()
        size += len(raw)
        assert item["sha256"] == sha256(raw).hexdigest()
        assert item["status"] == "complete" and name not in records
        body = json.loads(raw)
        own_digest = body.pop("sha256")
        canonical = json.dumps(body, sort_keys=True, separators=(",", ":")) + "\n"
        assert own_digest == sha256(canonical.encode()).hexdigest()
        assert (body["case"], body["driver"], body["snapshot"]) == (name, setup["driver"], snapshot)
        assert sum(v for k, v in item.items() if k.endswith("_s") and k != "wall_s") <= item["wall_s"]
        records[name] = body["result"]
    assert list(records) == list(run.CASES) + ["penalty"]
    assert size == 9650 and round(sum(x["wall_s"] for x in log), 3) == 49.576
    assert max(x["peak_rss"] for x in log) == 230660
    print("10 receipts", size, "bytes, logged case seconds", round(sum(x["wall_s"] for x in log), 3))
    return records


def row_checks(records):
    census = read(OLD / "reports" / "census.json")["projections"]
    assert len(census) == 168
    assert [r["pos"] for r in census if not r["row"]["completed"]] == list(run.ROWS)
    totals = dict(points=0, hull_points=0, pairs_with_tile=0, tile_pairs=0, probes=0)
    displayed_past_old = []
    for i in run.ROWS:
        with gzip.open(OLD / "shared" / "tables" / f"projection-{i}.json.gz") as f:
            projection = json.load(f)
        cert = read(OLD / "shared" / "midpoints" / f"midpoint-{i}.json")
        old = projection["results"]
        costs = projection["costs"]
        rows = costs["rows"]
        current = records[f"row-{i}"]
        tile, row = old["tiled"], old["row"]
        tile_pairs = tile["expanded"] + tile["control_expanded"]
        assert current["tile_pairs"] == tile_pairs
        next_count = row["refusal"]["before"]
        assert old["expanded"] + 2 * next_count > 50_000_000
        assert 3 * next_count + row["reserve"] <= row["start_slots"]
        assert current["history"] == {"census": old["expanded"], "midpoint": 4 * len(cert["proof"]["tree"])}
        assert sum(current["history"].values()) <= 50_000_000
        assert current["reserve"] == tile["output_points"] + 64 + row["reserve"]
        assert (current["reserved_peak"] - current["reserve"]) % 3 == 0
        assert current["reserved_peak"] <= 1_000_000
        assert (current["pairs_with_tile"] - tile_pairs) % 2 == 0
        assert current["pairs_with_tile"] <= 50_000_000 < old["expanded"] + current["pairs_with_tile"] - tile_pairs

        choice = [min((0, 1), key=lambda j: (*rows[k][j][::-1], j)) for k in range(len(rows))]
        b = sum(r[j][1] for r, j in zip(rows, choice, strict=True))
        a = sum(r[j][0] for r, j in zip(rows, choice, strict=True))
        tag = sum(j << k for k, j in enumerate(choice))
        switches = []
        for k, (r, j) in enumerate(zip(rows, choice, strict=True)):
            cost = r[1 - j][1] - r[j][1]
            gain = r[j][0] - r[1 - j][0]
            if gain > 0:
                assert cost > 0
                switches.append((F(gain, cost), cost, gain, k))
        mixed = [(b, a, tag)]
        for _, group in groupby(sorted(switches, reverse=True), key=lambda event: event[0]):
            for _, cost, gain, k in group:
                b, a, tag = b + cost, a - gain, tag ^ (1 << k)
            mixed.append((b, a, tag))
        assert len(switches) == current["switches"] and len(mixed) == current["hull_points"]
        assert digest(mixed) == current["hull_sha256"] == row["mixed_sha256"]

        m = current["midpoint"]
        point = cert["check"]
        assert (m["budget"], m["second"], m["first"]) == (cert["budget"], point["second"], point["first"])
        mask = int(cert["proof"]["candidate"], 16)
        encoded = [r[(mask >> k) & 1] for k, r in enumerate(rows)]
        assert (sum(r[1] for r in encoded), sum(r[0] for r in encoded)) == (m["second"], m["first"])
        unit = F(costs["gcd"]) * F(2) ** costs["unit"]
        assert F(current["unit"]) == unit
        assert mixed[0][0] <= m["second"] <= F(m["budget"]) < point["before_tick"] < m["before"]
        rounded = round(F(m["budget"]) * unit, 6) / unit
        assert m["second"] <= rounded < m["before"]
        if rounded >= point["before_tick"]:
            displayed_past_old.append(i)
        found = [run.price_tree.solve(rows, q, cert["cap"])["check"]
                 for q in (m["second"] - 1, m["before"] - 1, m["before"])]
        assert all(x["status"] == "exact" for x in found), (i, found)
        assert found[0]["first"] > m["first"] == found[1]["first"] > found[2]["first"]
        for field in totals:
            totals[field] += current[field]
    assert displayed_past_old == [158, 165]
    assert totals == dict(points=784791, hull_points=4645, pairs_with_tile=208710996, tile_pairs=186, probes=42)
    print("7 exact midpoint plateaus", totals, "rounded beyond the old proof", displayed_past_old)


def slope(l, h):
    return F(l[1] - h[1], h[0] - l[0])


def exposed(parts):
    knots = set()
    for _, menu, _, _ in parts:
        assert menu
        assert all(l[0] < h[0] and l[1] > h[1] for l, h in pairwise(menu))
        local = []
        for point in menu:
            while len(local) >= 2 and slope(local[-2], local[-1]) <= slope(local[-1], point):
                local.pop()
            local.append(point)
        knots.update(slope(l, h) for l, h in pairwise(local))
    knots = sorted(knots, reverse=True)
    prices = [knots[0] + 1, *((l + h) / 2 for l, h in pairwise(knots)), F(0)]
    out = []
    for price in prices:
        b = a = tag = 0
        for _, menu, offset, _ in parts:
            j = min(range(len(menu)), key=lambda k: (price.numerator * menu[k][0]
                                                    + price.denominator * menu[k][1], k))
            b += menu[j][0]
            a += menu[j][1]
            tag |= j << offset
        out.append((b, a, tag))
    return out


def bank_prefix(parts, end, budget_axis=0):
    """Use only the choices affordable under an absolute cap on one loss."""
    loss_axis = 1 - budget_axis
    minima = [min(p[budget_axis] for p in menu) for _, menu, _, _ in parts]
    floor = sum(minima)
    spare = end - floor
    menus = [sorted((p[budget_axis] - least, p[loss_axis], j << offset)
                    for j, p in enumerate(menu) if p[budget_axis] - least <= spare)
             for (_, menu, offset, _), least in zip(parts, minima, strict=True)]
    live, charge = {0: (0, 0)}, 0
    for menu in sorted(menus, key=len, reverse=True):
        charge += len(live) * len(menu)
        assert charge <= 2_000_000
        nxt = {}
        for b, (a, tag) in live.items():
            for c, d, sub in menu:
                if b + c > spare:
                    break
                spend, value = b + c, (a + d, tag | sub)
                if spend not in nxt or value < nxt[spend]:
                    nxt[spend] = value
        live, best = {}, None
        for spend in sorted(nxt):
            loss, tag = nxt[spend]
            if best is None or loss < best:
                live[spend], best = (loss, tag), loss
    return [(b + floor, a, tag) for b, (a, tag) in live.items()], charge


def optimum(points, x):
    return bisect_right(points, x, key=lambda p: p[0]) - 1


def mix_loss(points, i, x):
    b, a, _ = points[i]
    if x is None or i + 1 == len(points):
        return a
    return a - (x - b) * slope(points[i], points[i + 1])


def penalty_check(records, parts, hulls, unit):
    separate, fused = hulls
    start = max(separate[0][0], fused[0][0])
    cuts = sorted({b for h in hulls for b, _, _ in h if b >= start})
    report = records["penalty"]
    minimum = F(report["minimum"]["delta"]) / unit
    maximum = F(report["maximum"]["delta"]) / unit
    assert len(cuts) == 368
    suspect = []
    for lo, hi in zip(cuts, cuts[1:] + [None], strict=True):
        i, j = optimum(separate, lo), optimum(fused, lo)
        lower = mix_loss(fused, j, hi) - separate[i][1]
        upper = fused[j][1] - mix_loss(separate, i, hi)
        assert lower >= minimum
        if lower == minimum and hi is not None:
            assert j + 1 < len(fused)
        if upper >= maximum:
            suspect.append((lo, hi))
    assert suspect == [(fused[0][0], fused[1][0])]
    assert fused[-1][1] - separate[-1][1] == minimum
    assert report["minimum"] == report["tail"] == dict(delta=str(unit * minimum),
                                                        left=str(unit * cuts[-1]), before=None)

    lo, hi = suspect[0]
    (s, sc), (f, fc) = [bank_prefix(p, hi) for p in parts]
    clipped_keys = sorted({b for curve in (s, f) for b, _, _ in curve if lo <= b < hi} | {hi})
    cells = [(f[optimum(f, b)][1] - s[optimum(s, b)][1], b, end) for b, end in pairwise(clipped_keys)]
    best = max(cells, key=lambda x: x[0])
    assert best[0] == maximum
    assert report["maximum"] == dict(zip(("delta", "left", "before"), map(lambda x: str(x * unit), best), strict=True))
    assert sum(b < start for b, _, _ in s) == 7059
    assert records["separate"]["points"] + records["fused"]["points"] - 7059 == report["cells"] == 52565
    print("penalty extrema", str(unit * minimum), str(unit * maximum), "prefix pair bounds", sc, fc)
    print("7,059 separate breakpoints precede common feasibility")


def heap_tail(current, part, unit, order):
    length, bank = order[-1]
    _, menu, offset, _ = part[bank]
    reserve = current["heap"]["materialized_reserve"]
    assert [i for m, i in order[90:] if reserve % (1 + 2 * m) == 0] == [bank]
    incoming = reserve // (1 + 2 * length)
    prev = [p for p in part if p[0] != bank]
    last_b = sum(m[-1][0] for _, m, _, _ in prev)
    last_a = sum(m[-1][1] for _, m, _, _ in prev)
    last_tag = sum((len(m) - 1) << off for _, m, off, _ in prev)
    endpoints = [(last_b + b, last_a + a, last_tag | (j << offset)) for j, (b, a, _) in enumerate(menu)]

    # Budget by first loss to recover the end of the second-budget frontier.
    tail, checked = bank_prefix(part, last_a + menu[-1][1] + F(1, 2) / unit, budget_axis=1)
    assert len(tail) >= length
    output = current["points"]
    peak = 0
    for k, (a, b, tag) in enumerate(reversed(tail[:length]), start=output - length + 1):
        heads = sum(p > (b, a, tag) for p in endpoints)
        peak = max(peak, incoming + heads + k)
    assert peak == current["heap"]["live_peak"]
    print("final heap merge", incoming, "incoming", output, "outgoing", peak, "live", checked, "tail pairs")


def bank_checks(records):
    archive = read(OLD / "shared" / "fused" / "stack.json")
    unit = F(2) ** archive["meta"]["unit"]
    banks = archive["banks"]
    assert len(banks) == 96 and [i for x in banks for i in x["ids"]] == list(range(168))
    hulls, all_parts, at_middle = [], [], []
    for policy in ("separate", "fused"):
        old = archive["answers"][policy]
        current = records[policy]
        assert not old["done"]
        part = []
        offset = 0
        for i, bank in enumerate(banks):
            menu = bank["curves"][policy]
            assert all(len(tags) == len(bank["ids"]) for _, _, tags in menu)
            if policy == "fused":
                assert all(len({arm for arm, _ in tags}) == 1 for _, _, tags in menu)
            width = (len(menu) - 1).bit_length()
            part.append((i, menu, offset, width))
            offset += width
        all_parts.append(part)
        hull = exposed(part)
        hulls.append(hull)
        assert hull == [(b, a, int(t, 16)) for b, a, t in old["expected"]]
        assert current["minimum_second"] == hull[0][0] and current["hull_points"] == len(hull) == 222
        assert digest(hull) == current["hull_sha256"] == old["mixed_sha256"]
        hist = old["work"]
        stages = hist["stages"]
        order = sorted((len(menu), i) for i, menu, _, _ in part)
        assert [(m, i) for i, _, m, _ in stages] == order[:90]
        assert [n for _, n, _, _ in stages] == [1] + [k for _, _, _, k in stages[:-1]]
        used = sum(n * m for _, n, m, _ in stages)
        last = stages[-1][-1]
        m, i = order[90]
        stop = [i, last * m, last * (1 + 2 * m)]
        assert current["history"] == dict(matched_stages=90, pairs=used, stop=stop)
        assert stop == hist["stop"] and used == hist["used"] and stop[-1] > 1_000_000
        assert max(n + 2 * n * m for _, n, m, _ in stages) == hist["peak"] < 1_000_000
        assert current["heap"]["live_with_reference"] == current["heap"]["live_peak"] + current["points"]
        assert current["largest"]["live_peak"] <= current["largest"]["materialized_reserve"] <= 1_000_000
        assert current["heap"]["live_with_reference"] < 1_000_000 < current["heap"]["materialized_reserve"]
        assert used < current["heap"]["pairs"] < 50_000_000 and current["largest"]["pairs"] < 50_000_000
        heap_tail(current, part, unit, order)

        packet = read(OLD / "shared" / "fused" / f"point-{policy}.json")
        q = F(current["midpoint"]["budget"])
        proof = run.stack_point.verify(run.stack_point.tables(archive, policy), q, packet["result"])
        assert proof == packet["check"]
        assert (current["midpoint"]["first"], current["midpoint"]["second"]) == (
            packet["result"]["first"], packet["result"]["second"])
        at_middle.append(current["midpoint"]["first"])
        print(policy, "prior stages", len(stages), "prior pairs", used, "stop reservation", stop[-1],
              "recorded heap peak with reference", current["heap"]["live_with_reference"])
    assert (at_middle[1] - at_middle[0]) * unit == F(records["penalty"]["midpoint"]["delta"])
    penalty_check(records, all_parts, hulls, unit)


def equal_cost_control():
    points, peak = run.streamed([(0, 8, 0), (1, 6, 1), (2, 0, 2)],
                               [(0, 4, None), (1, 2, None), (2, 0, None)], 2, 8)
    assert points == [(0, 12, 0), (1, 10, 1), (2, 4, 2), (3, 2, 6), (4, 0, 10)]
    assert peak == 8


if __name__ == "__main__":
    reports = receipts()
    equal_cost_control()
    row_checks(reports)
    bank_checks(reports)
