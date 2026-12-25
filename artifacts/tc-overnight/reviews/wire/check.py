"""Read-only review of frozen W4A8 tables, run with Python 3.11 from the repository root."""
from base64 import b64decode
from collections import Counter
from fractions import Fraction
from gzip import decompress as gunzip
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
from zlib import decompress

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

root = Path("artifacts/tc-overnight")
shared = root / "shared"
index = shared / "wire"
config = shared / "wire-inputs.json"
digest = lambda data: sha256(data).hexdigest()
policies = ("base", "joint")


def load(path):
    return json.loads(path.read_bytes())


def price(m, k, bits):
    return 2 * m + 1 + min((bits + 7) // 8, (m * k) // 2)


def frontier(candidates):
    """Entries are first loss, second loss, price and tag. Retain the cheapest tie."""
    best = {}
    for a, b, c, tag in candidates:
        if b not in best or (a, c, tag) < best[b]:
            best[b] = (a, c, tag)
    stairs = []
    for b in sorted(best):
        a, c, tag = best[b]
        if not stairs or a < stairs[-1][0]:
            stairs.append((a, b, c, tag))
    return stairs


def values(stairs):
    return [(a, b) for a, b, c, t in stairs]


def bound_check(stairs, fee):
    """The first second-loss breakpoint losing its witness certifies necessity."""
    return next((b for a, b, c, tag in stairs if c > fee), None)


def clean(entries):
    """Detect any dominated saved triple by merging adjacent price intervals."""
    cols = [(c, b, a) for a, b, c, _ in entries]
    assert all(x < y for x, y in zip(cols, cols[1:]))
    level = [[(b, a)] for _, b, a in cols]
    while len(level) > 1:
        parent = []
        for i in range(0, len(level) - 1, 2):
            left, right = level[i:i + 2]
            j = 0
            least = None
            for b, a in right:
                while j < len(left) and left[j][0] <= b:
                    if least is None or left[j][1] < least:
                        least = left[j][1]
                    j += 1
                assert least is None or least > a
            # Higher prices can improve both losses. Keep every right entry.
            parent.append(sorted(left + right))
        if len(level) % 2:
            parent.append(level[-1])
        level = parent


def projected_costs(t, p, z, row):
    m, k, g = (row[q] for q in ("m", "k", "g"))
    assert g * 64 == m and k % 16 == 0
    assert t["costs"]["sizes"] == [m, k, 32, 32]
    assert t["x_bits"] == 8 * row["xbytes"] == 64 * (8 * k + 16)
    assert t["w_bits"] == m * (4 * k + 16)
    assert p["covered"] and p["result"]["complete"] and z["codes_checked"]
    assert p["allowed"] == p["groups"]["predicted"] == row["arms"]
    counts = p["groups"]["counts"]
    assert all(sum(c[j] for c in counts) > 0 for j in (0, 1))
    ratios = {Fraction(u, u + v) for u, v in counts}
    assert row["arms"] == (["00", "11"] if len(ratios) == 1 else ["00", "01", "10", "11"])
    assert len(z["profiles"]) == 2
    rate = []
    for prof in z["profiles"]:
        rr = []
        for counts, n in zip(prof["tags"], prof["exceptions"], strict=True):
            h, i, j, l = counts
            assert min(counts) >= 0 and 16 * sum(counts) == k
            assert i + 2*j + 3*l <= n <= i + 2*j + 16*l
            rr.append(3*k + k//8 + 4*i + 7*j + 16*l)
        assert len(rr) == m
        rate.append([sum(rr[n:n+64]) for n in range(0, m, 64)])
    assert all(x <= y for x, y in zip(*rate))
    old, new = t["costs"], p["extra"]
    assert len(old["rows"]) == m and len(new["tiles"]) == g
    unit = lambda s: Fraction(2)**s["unit"] * s["gcd"]
    u = unit(row["units"])
    assert row["units"] == p["units"] and u > 0
    ratio = [unit(table) / u for table in (old, new)]
    assert all(y.denominator == 1 for y in ratio) and math.gcd(*map(int, ratio)) == 1
    ordinary = []
    for s in range(0, m, 64):
        ordinary.append([[sum(row[d][q] for row in old["rows"][s:s+64])
                          for q in (0, 1)] for d in (0, 1)])
    losses = (ordinary, new["tiles"])
    arms = {}
    for name in row["arms"]:
        arm = []
        for j in range(g):
            pair = []
            for d in (0, 1):
                a, b = [losses[int(digit)][j][d][q] * int(ratio[int(digit)])
                        for q, digit in enumerate(name)]
                assert min(a, b) >= 0
                pair.append((a, b, rate[d][j]))
            arm.append(pair)
        arms[name] = arm
    oldcurve = [(int(ratio[0])*a, int(ratio[0])*b, "00", int(mask, 16))
                for b, a, mask in t["results"]["tiled"]["deterministic"]]
    assert oldcurve == [(a, b, "00", int(mask, 16)) for b, a, mask in p["result"]["arms"]["00"]]
    joint = [(a, b, name, int(mask, 16)) for b, a, name, mask in p["result"]["steps"]]
    mid = Fraction(oldcurve[0][1] + oldcurve[-1][1], 2)
    least, most = [price(m, k, sum(q)) for q in rate]
    for label, amount in (("uniform7", least), ("uniform8", most)):
        trial = z["trials"][label]
        assert amount == trial["charged"]["bytes"]
        assert trial["raw"]["bytes"] == m*k//2 + 2*m
    return arms, u, mid, (oldcurve, joint), least, most


def lookup(m, k, name, choices):
    """Price complete masks by direct sums of local byte contributions."""
    g = len(choices)
    prefix = int(name, 2) << g
    # Each coordinate fits in one field even after summing all tiles.
    size = max(sum(max(x[d], y[d]) for x, y in choices) for d in range(3)).bit_length()
    field = (1 << size) - 1
    enc = lambda a, b, z: (a << (2 * size)) + (b << size) + z
    zero = sum(enc(*x) for x, y in choices)
    delta = [enc(*y) - enc(*x) for x, y in choices]
    blocks = []
    for start in range(0, g, 8):
        partial = [0]
        for step in delta[start:start+8]:
            partial += [v + step for v in partial]
        blocks.append(partial)

    def evaluate(mask):
        val = zero
        rest = mask
        for block in blocks:
            val += block[rest & 255]
            rest >>= 8
        assert rest == 0
        return val >> (size*2), (val >> size) & field, price(m, k, val & field), prefix + mask
    return evaluate


def unrestricted(arms, fn, counts, ties):
    """No prefix search. Only opposing two-loss preferences need enumeration."""
    rows = []
    for name, costs in arms.items():
        fixed = 0
        vary = []
        for j, ((a, b, z), (d, e, w)) in enumerate(costs):
            assert z <= w
            if (a, b) == (d, e):
                ties["group"] += 1
            if a <= d and b <= e:
                continue
            if d <= a and e <= b:
                fixed |= 1 << j
            else:
                vary.append((0, 1 << j))
        assert len(vary) <= 14
        counts[len(vary)] += 1
        rows.extend(fn[name](fixed + sum(bits)) for bits in product(*vary))
    result = frontier(rows)
    seen = Counter(values(rows))
    prices = {}
    for a, b, c, _ in rows:
        prices.setdefault((a, b), set()).add(c)
    for pair in values(result):
        if seen[pair] > 1:
            ties["pairs"] += 1
        if len(prices[pair]) > 1:
            ties["distinct bytes"] += 1
    return result


def saved(book, functions, g):
    width = (g+9)//8
    raw = decompress(b64decode(book["data"], validate=True))
    assert width == book["width"] and len(raw) == width * book["n"]
    assert digest(raw) == book["sha256"]
    rows = []
    for offset in range(0, len(raw), width):
        tag = int.from_bytes(raw[offset:offset+width], "little")
        code, mask = divmod(tag, 1 << g)
        rows.append(functions[format(code, "02b")](mask))
    clean(rows)
    return rows


def literal(m, k, arm, mask, choices):
    a, b, z = (sum(options[(mask >> j) & 1][q] for j, options in enumerate(choices))
               for q in range(3))
    return a, b, price(m, k, z), (int(arm, 2) << len(choices)) | mask


def example():
    arms = {"00": [[(3, 0, 3200), (1, 1, 3216)]],
            "11": [[(1, 1, 3200), (4, 2, 3216)]]}
    pts = [literal(64, 16, tag, mask, options)
           for tag, options in arms.items() for mask in range(2)]
    for data, target in ((pts[:2], 531), (pts, 529)):
        full = frontier(data)
        assert values(full) == [(3, 0), (1, 1)]
        assert max(c for a, b, c, _ in full) == target
        for fee in range(528, 533):
            restricted = frontier(p for p in data if p[2] <= fee)
            assert (values(full) == values(restricted)) == (fee >= target)
    assert [price(64, 16, z) for z in (3204, 3208, 4089, 4096, 4104)] == [530, 530, 641, 641, 641]
    print("Synthetic tie preserves all values at 531 bytes for base and 529 for joint")


def insert_minimal(kept, p):
    key = p[:3]
    if any(x <= key[0] and y <= key[1] and z <= key[2] for x, y, z in kept):
        return
    kept[:] = [(x, y, z) for x, y, z in kept
               if x < key[0] or y < key[1] or z < key[2]]
    kept.append(key)


def witness_check(i, m, k, arms, functions, checked, limits, mid, stats):
    """Only two tiny all-budget examples and incomplete small integer caps."""
    g = m // 64
    exact = i in (1, 118)
    assert g <= 14
    cap = limits["13"]
    restricted = []
    clean_set = []
    for name, choices in arms.items():
        for mask in range(1 << g):
            point = functions[name](mask)
            if exact:
                assert point == literal(m, k, name, mask, choices)
                insert_minimal(clean_set, point)
            if point[2] <= cap:
                restricted.append(point)
        stats["masks"] += 1 << g
        if name in ("00", next(reversed(arms))):
            key = "base" if name == "00" else "joint"
            if exact:
                assert sorted(clean_set) == sorted(p[:3] for p in checked[key])
            budget = frontier(restricted)
            got = frontier(p for p in checked[key] if p[2] <= cap)
            assert [p[:3] for p in budget] == [p[:3] for p in got]
            if exact:
                reply = min((p for p in budget if p[1] <= mid), default=None)
                msg = "infeasible" if reply is None else (
                    f"{reply[2]} bytes, arm {reply[3] >> g:02b}, mask {hex(reply[3] % (1 << g))}")
                print(f"Position {i} {key}, {len(clean_set)} minimal triples, 3.25 midpoint {msg}")


def validate_policy(rows, reference, original, arms, summary, limits, lo, hi, mid, unit, m, k):
    old = values(original)
    oldprices = [literal(m, k, name, mask, arms[name])[:3] for a, b, name, mask in original]
    stairs = frontier(rows)
    assert values(stairs) == old
    assert oldprices == [p[:3] for p in stairs] == [p[:3] for p in reference]
    sharp = max(c for a, b, c, tag in reference)
    assert bound_check(reference, sharp) is None
    assert bound_check(reference, sharp - 1) is not None
    assert min(p[2] for p in rows) == lo <= sharp <= hi
    assert summary["least"] == lo and summary["all_masks"] == hi
    assert summary["all_answers"] == sharp
    assert len(rows) == summary["points"] and len(stairs) == summary["unlimited"]
    assert Fraction(summary["rate"]) == Fraction((sharp - 2*m)*8, m*k)
    assert Fraction(summary["bound"]) == mid * unit
    free = min(p for p in stairs if p[1] <= mid)
    assert list(free) == summary["mid"] and free[0] * unit == Fraction(summary["mid_first"])
    assert set(summary["limits"]) == set(limits)
    for name, cap in limits.items():
        local = frontier(p for p in rows if p[2] <= cap)
        assert bool(local) == (cap >= lo)
        eq = values(local) == old
        assert eq == (cap >= sharp)
        hit = min((p for p in local if p[1] <= mid), default=None)
        assert hit is None or hit[0] >= free[0]
        detail = dict(floor=local[0][1] if local else None, values=len(local),
                      limit=cap, full=eq, mid=list(hit) if hit else None,
                      status="infeasible" if not hit else "higher" if hit[0] > free[0] else "equal")
        assert summary["limits"][name] == detail
    return sharp


def charges(row, saved_row, out):
    run = saved_row["study"]
    assert run["complete"] and run["stop"] is None
    assert set(run["stages"]) == set(row["arms"])
    g = row["g"]
    generated = verified = held = 0
    for stage in run["stages"].values():
        h = stage["retained"]
        assert len(h) == g and min(h) > 0 and 0 < stage["framed"] <= h[-1]
        held = max(held, *h)
        n = 2 + 2 * sum(h[:-1])
        assert stage["expanded"] == n
        generated += n
        verified += n + h[-1] + stage["framed"]
    assert generated == row["expanded"] == out["expanded"] == run["expanded"] <= 10_000_000
    assert held == row["peak"] == run["peak"] <= 200_000
    assert verified == row["verified"] == run["verified"]
    assert run["union"] == sum(v["framed"] for v in run["stages"].values())
    assert row["exhaustive"] == run["exhaustive"] == (len(row["arms"]) << g if g <= 14 else 0)
    assert 0 < row["peak_kib"] == saved_row["peak_kib"] < 8388608
    parts = {label: run[label] for label in ("search_s", "verify_s", "exhaustive_s", "output_s")}
    assert sum(parts.values()) <= saved_row["build_s"] + 1e-6
    parts.update(read_s=saved_row["read_s"], build_s=saved_row["build_s"],
                 elapsed=out["elapsed"], write_s=out["output_s"])
    assert all(math.isfinite(v) and v >= 0 for v in parts.values())
    assert parts["read_s"] + parts["build_s"] + parts["write_s"] <= parts["elapsed"] + 1e-6
    assert parts == row["times"]


def receipts(i, row, pins, out):
    raw = (index / f"wire-{i:03d}.json").read_bytes()
    saved_row = json.loads(raw)
    assert digest(raw) == row["sha256"] == out["sha256"]
    assert len(raw) == row["size"] == out["bytes"] and out["completed"]
    assert i == row["pos"] == saved_row["pos"] == out["pos"]
    assert saved_row["pins"] == pins["code"]
    for key in ("units", "m", "k", "g", "xbytes", "arms", "refs"):
        assert row[key] == saved_row[key]
    reserve = (index / f"wire-reserve-{i:03d}.json").read_bytes()
    assert digest(reserve) == saved_row["reserve"]
    assert json.loads(reserve) == dict(pos=i, inputs=digest(config.read_bytes()), refs=row["refs"])
    inputs = [(shared / path).read_bytes() for path in (
        f"tables/projection-{i:03d}.json.gz", f"private/private-{i:03d}.json",
        f"transfer/lowbits-{i:03d}.json")]
    assert list(map(digest, inputs)) == row["refs"] == pins["data"][i]
    t, p, z = map(json.loads, (gunzip(inputs[0]), inputs[1], inputs[2]))
    assert p["table"] == z["table"] == row["refs"][0]
    for rec in (t, p, z):
        for key in ("pos", "name", "layer"):
            assert rec[key] == row[key]
    charges(row, saved_row, out)
    return saved_row["study"], projected_costs(t, p, z, row)


def summary(key, report):
    group = report[key]
    rows = [r[key] for r in report["rows"]]
    assert group["all_strict"] == sum(x["all_answers"] < x["all_masks"] for x in rows)
    assert group["points"] == sum(x["points"] for x in rows)
    assert group["raw_index_bytes"] == sum(x["index_bytes"] for x in rows)
    rates = [Fraction(x["rate"]) for x in rows]
    assert max(rates) == Fraction(group["rate"]) and group["peak"] == rates.index(max(rates))
    print(key, "unrestricted pairs", sum(x["unlimited"] for x in rows),
          "points", group["points"], "raw bytes", group["raw_index_bytes"],
          "worst rate", max(rates), "at", group["peak"], "strict", group["all_strict"])
    for name in ("13", "14", "15"):
        details = [x["limits"][name] for x in rows]
        full = sum(x["full"] for x in details)
        partial = [j for j, x in enumerate(details) if x["values"] and not x["full"]]
        statuses = Counter(x["status"] for x in details)
        assert group["limits"][name] == dict(full=full, some_loss=partial,
            nonempty=full+len(partial), midpoint=dict(statuses))
        print(key, int(name)/4, "full", full, "partial", len(partial),
              "empty", len(rows)-full-len(partial), "midpoints", sorted(statuses.items()))


def main():
    for line in Path(__file__).with_name("inputs.sha256").read_text().splitlines():
        fingerprint, source = line.split("  ", 1)
        assert digest(Path(source).read_bytes()) == fingerprint, source
    example()
    pins = load(config)
    for name, expected in pins["code"].items():
        directory = root/"checks" if name == "night_guard.py" else shared
        assert digest((directory/name).read_bytes()) == expected
    report = load(root / "reports/wire.json")
    lines = [json.loads(line) for path in sorted(index.glob("wire*.out"))
             for line in path.read_text().splitlines()]
    rows = report["rows"]
    assert len(rows) == len(lines) == len(pins["data"]) == 168
    assert len({(x["layer"], x["name"]) for x in rows}) == 168
    count = Counter()
    ties = {key: Counter() for key in policies}
    stats = Counter()
    partial, misses = [], []
    for i, row in enumerate(rows):
        run, (arms, unit, mid, original, lo, hi) = receipts(i, row, pins, lines[i])
        m, k, g = (row[q] for q in ("m", "k", "g"))
        limits = {str(x): m*k*x//32 + 2*m for x in (13, 14, 15)}
        if hi > limits["14"]:
            misses.append(i)
        functions = {name: lookup(m, k, name, pairs) for name, pairs in arms.items()}
        solo, joint = {"00": arms["00"]}, arms
        front = {}
        for j, key in enumerate(policies):
            menu = (solo, joint)[j]
            checked = {"00": functions["00"]} if j == 0 else functions
            book = run["books"][key]
            front[key] = saved(book, checked, g)
            assert row[key]["index_bytes"] == book["width"] * book["n"]
            assert run["results"][key] == {q: row[key][q] for q in run["results"][key]}
            target = unrestricted(menu, functions, count if j == 1 else Counter(), ties[key])
            sharp = validate_policy(front[key], target, original[j], menu, row[key],
                                    limits, lo, hi, mid, unit, m, k)
            if any(lo <= cap < sharp for cap in limits.values()):
                partial.append(i)
                assert all(cap >= sharp for name, cap in limits.items() if name != "13")
            if i in (1, 118, 166):
                print(f"Position {i} {key} bytes {lo} / {sharp} / {hi}, A8 {row['xbytes']}")
        if i in partial or i in (1, 118):
            witness_check(i, m, k, arms, functions, front, limits, mid, stats)
    print("Source rows, receipts and reserves", len(rows), "arms", sum(count.values()))
    print("Reservation bytes", sum(p.stat().st_size for p in index.glob("wire-reserve-*.json")),
          "worker log bytes", sum(p.stat().st_size for p in index.glob("wire*.out")))
    print("Largest conflict count", max(count), "unrestricted candidates",
          sum(n << q for q, n in count.items()))
    print("Partial 3.25 positions", sorted(set(partial)))
    print("Literal complete masks for partial positions and position 1", stats["masks"])
    print("3.50 all-mask misses", misses)
    print("3.25 joint higher midpoint", [i for i, r in enumerate(rows)
                                        if r["joint"]["limits"]["13"]["status"] == "higher"])
    for key in policies:
        print(key, "equal-cost groups", ties[key]["group"], "nondominated pairs with ties",
              ties[key]["pairs"], "including distinct prices", ties[key]["distinct bytes"])
        summary(key, report)
    total = report["total"]
    for key in ("verified", "expanded", "exhaustive", "size"):
        assert total[key] == sum(x[key] for x in rows)
    for key in ("peak_kib", "peak"):
        assert total[key] == max(x[key] for x in rows)
    for key, value in total["times"].items():
        assert value == math.fsum(x["times"][key] for x in rows)
    print("Max expansions per projection", max(x["expanded"] for x in rows))
    print("Worker totals", json.dumps(total, sort_keys=True))
    print("All checks passed")


if __name__ == "__main__":
    main()
