"""From the project root, verify archived decisions and losses without a frontier search."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
import gzip
import json
import math
import sys


if not __debug__:
    raise RuntimeError("This check requires assertions")
ROOT = Path("artifacts/tc-overnight")
SRC = ROOT / "shared"
SHEARS = SRC / "shears"
TABLES = SRC / "tables"
PRIMES = [65521, 65519, 65497]
for p in PRIMES:
    assert all(p % i for i in range(2, math.isqrt(p) + 1))
    assert 8192 * p * p + p < 2**46


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


manifest = Path(__file__).with_name("inputs.sha256")
files = {}
for line in manifest.read_text().splitlines():
    pin, name = line.split("  ", 1)
    assert name not in files and digest(Path(name)) == pin, name
    files[name] = pin
assert digest(SRC / "theory/forced.md") == "5ab85f9bb46eb50cce3a393cb1c66ea59f64f418754a44701d7b5ace8f237f63"
assert digest(ROOT / "reports/linear.json") == "b668a7982dc9892aa6640705f4ad8c0eac4f516c6b154f69cedd8655f77ef8ad"
print("Pinned inputs", len(files))
report = read(ROOT / "reports/linear.json")
original = read(ROOT / "reports/shear.json")["phases"]
cap = read(TABLES / "capture.json")
logs = {}
for path in sorted(TABLES.glob("quant*.out")):
    for line in path.read_text().splitlines():
        rec = json.loads(line)
        i = rec["pos"]
        assert i not in logs and rec["file"] == f"projection-{i:03}.json.gz"
        table = TABLES / rec["file"]
        assert rec["sha256"] == digest(table) and rec["compressed_bytes"] == table.stat().st_size
        logs[i] = rec
assert sorted(logs) == list(range(168))
drivers = {name: read(SHEARS / (name + ".json"))
           for name in ("deficiency", "obstruction", "linear-rank", "fixed-loss")}
source = drivers["obstruction"]["sources"]
for file, pin in source.items():
    path, = [folder / file for folder in (SRC, ROOT / "t", ROOT / "checks") if (folder / file).is_file()]
    assert digest(path) == pin
for driver, data in drivers.items():
    assert data["activation"] == cap["activation_sha256"] and data["sources"] == source
    assert data["code"] == digest(SRC / (driver.replace("-", "_") + ".py"))
    assert data["run"]["threads"] == 1
    assert all(val == cap[k] for k, val in data["run"].items() if not k.endswith("_s"))
    if driver != "deficiency":
        parent = "deficiency" if driver == "obstruction" else "obstruction"
        assert data["previous"] == digest(SHEARS / (parent + ".json"))
    if driver == "fixed-loss":
        assert data["linear"] == drivers["linear-rank"]["code"]
    for r in data["results"]:
        assert r["parent"] == digest(SHEARS / r["source"])
        assert r["source"].endswith(f"-{r['pos']:03}.json")
    if driver not in ("linear-rank", "fixed-loss"):
        continue
    group = "linear" if driver == "linear-rank" else "fixed"
    rows = data["results"]
    assert len(rows) == data["checked"]
    charge = report["costs"][group]
    assert charge["sha256"] == digest(SHEARS / (driver + ".json"))
    times = ["read", "encode", "check", "linear"]
    if group == "fixed":
        times.extend(["force", "reduced"])
    for item in times:
        t = [r[item + "_s"] for r in rows]
        assert all(math.isfinite(x) and x >= 0 for x in t) and math.fsum(t) == charge[item]
    assert all(sum(r[j + "_s"] for j in times) <= r["all_s"] + 1e-7 for r in rows)
    assert charge["setup"] == data["setup_s"] >= 0
    assert charge["wall"] == data["wall_s"] >= charge["setup"] + math.fsum(r["all_s"] for r in rows)
    assert charge["wall"] < (180 if group == "linear" else 200)
    assert 0 < data["peak_kib"] == charge["peak_kib"] < 8388608
    print(driver, len(rows), "entries", " ".join(f"{k}={charge[k]:.6f}s" for k in ["setup", *times, "wall"]),
          f"peak={data['peak_kib']}KiB")


def indexed(name):
    rows = drivers[name]["results"]
    assert [r["pos"] for r in rows] == sorted(set(r["pos"] for r in rows))
    return {r["pos"]: r for r in rows}


past, linear, fixed = map(indexed, ("obstruction", "linear-rank", "fixed-loss"))
assert len(past) == 20 and set(fixed) == {i for i, r in past.items() if r["fixed"]["blocked"]}
assert set(linear) == {i for i in past if i not in fixed or not past[i]["wider"]["certified"]}
basis = {row["source"]: row for row in drivers["deficiency"]["results"]}


def minor(proof, n, left, right, s, powers=False):
    assert proof["certified"] and n <= left * s
    failures = proof.get("failed", proof.get("failures"))
    p = proof["prime"]
    assert [a[0] for a in failures] + [p] == PRIMES[:len(failures) + 1]
    frame = proof["frame"]
    keep, pivot = (frame["kept"], frame["pivot"]) if powers else (frame["keep"], frame["pivots"])
    assert keep == sorted(set(keep)) and set(keep) <= set(range(64))
    assert pivot == sorted(set(pivot)) and len(keep) == len(pivot)
    free = sorted(set(range(right)) - set(pivot))
    assert len(free) >= s and len(free) + len(pivot) == right and 0 < frame["det"] < p
    if powers:
        assert not failures and (frame["left"], frame["right"]) == (left, right)
        assert frame["piv"] == free[:s]
        # Right frame has columns j^1,...,j^s on free coordinates j=1,...,s.
        det = math.prod(range(1, s + 1)) * math.prod(j - i for j in range(1, s + 1) for i in range(1, j))
        assert frame["detfree"] == det % p != 0
    else:
        assert (proof["left"], proof["right"]) == (left, right) and frame["free"] == free
    check = proof["check" if powers else "response"]
    blocks = check["pivots"]
    assert check["block"] == 384 and len(blocks) == (n + 383) // 384
    assert all(0 < x < p for x in blocks) and math.prod(blocks) % p == check["det"] != 0
    assert len(bytes.fromhex(check["residue_sha256"])) == 32
    return check["det"]


shapes = dict(q_proj=(896, 896), k_proj=(128, 896), v_proj=(128, 896), o_proj=(896, 896),
              gate_proj=(4864, 896), up_proj=(4864, 896), down_proj=(896, 4864))
tasks = list(product([0, 12] + [j for j in range(1, 24) if j != 12], shapes))
assert len(report["rows"]) == len(tasks)
for stage, width in (("tile", 64), ("thin", 1)):
    ranks, methods = Counter(), Counter()
    for i, (layer, name) in enumerate(tasks):
        line = report["rows"][i]
        m, k = shapes[name]
        g = m // width
        s = next(j for j in range(1, min(k // 2, k - 64) + 1) if j * (k - j) >= g)
        assert (line["pos"], line["layer"], line["name"], line["m"], line["k"]) == (i, layer, name, m, k)
        fname = f"shear-{stage}-{i:03}.json"
        rec = read(SHEARS / fname)
        assert (rec["phase"], rec["pos"], rec["layer"], rec["name"]) == (stage, i, layer, name)
        assert rec["run"]["activation"] == cap["activation_sha256"] and rec["run"]["sources"] == source
        assert rec["table"] == logs[i]["sha256"] and original[stage]["rows"][i]["sha256"] == digest(SHEARS / fname)
        proof = rec["sparse"]
        method = "original"
        if not proof["certified"]:
            assert [a[0] for a in proof["failed"]] == PRIMES
            if fname in basis:
                method, proof = "basis", basis[fname]["sparse"]
                assert proof["frame"]["keep"] == basis[fname]["frame"]["basis"]
        assert (proof["s"], proof["width"], proof["g"]) == (s, width, g)
        if proof["certified"]:
            det = minor(proof, g, k - 64 - s, 64 + s, s)
        else:
            assert stage == "thin" and past[i]["source"] == fname
            w = past[i]["wider"]
            left = (m + s - 1) // s
            assert (w["left"], w["right"], w["rank"]) == (left, k - left, s)
            if w["certified"]:
                method, det = "wider", minor(w, g, left, k - left, s)
            else:
                assert [a[0] for a in w["failures"]] == PRIMES and i in linear
            if i in linear:
                x = linear[i]
                short = i not in fixed
                assert (x["m"], x["k"], x["s"], x["restricted"]) == (m, k, s, short)
                assert short == w["certified"] and x["source"] == fname
                method = "short" if short else "dense"
                l, r = (k - 64 - s, 64 + s) if short else (k - s, k)
                det = minor(x["proof"], m, l, r, s, True)
                if not short:
                    assert (m, k, s) == (4864, 896, 6) and 5 * (k - 5) < m <= 6 * (k - 6)
                    blocked = sorted(set(x["zero_delta"] + x["zero_left"]))
                    assert blocked == line["also_blocked_on_wider"] and blocked[0] == x["first"]
                    assert int(x["excluded"], 16) == int(Q(x["twice_constant"]) >= 0) << blocked[0]
                    assert x["first"] == past[i]["fixed"]["first"]
                    assert x["twice_constant"] == past[i]["fixed"]["twice_constant"]
                    print("Dense", i, "rank", s, "det", det, "wider blockers", blocked)
        assert line[stage] == dict(rank=s, source=method, det=det)
        ranks[str(s)] += 1
        methods[method] += 1
    assert report["summary"][stage] == dict(rank=ranks, source=methods)
    print(stage, "ranks", dict(ranks), "sources", dict(methods))


def price(rows, mask):
    assert 0 <= mask < 1 << len(rows)
    a = b = 0
    for i, pair in enumerate(rows):
        x, y = pair[mask >> i & 1]
        a += x
        b += y
    return b, a, mask


def curve_hash(points):
    payload = "".join(f"{b} {a} {mask:x}\n" for b, a, mask in points)
    return sha256(payload.encode("ascii")).hexdigest()


def exposed(rows, prescribed):
    """Track changes in the row minimizers of first + lambda * second."""
    moves = defaultdict(list)
    mask = 0
    for j, pair in enumerate(rows):
        bit = prescribed.get(j, int(pair[1][::-1] < pair[0][::-1]))
        mask |= bit << j
        (a, b), (c, d) = pair[bit], pair[1 - bit]
        if j not in prescribed and c < a:
            assert d > b
            moves[Q(a - c, d - b)].append((j, c - a, d - b))
    b, a, mask = price(rows, mask)
    points = [(b, a, mask)]
    for threshold in sorted(moves, reverse=True):
        for j, da, db in moves[threshold]:
            a += da
            b += db
            mask ^= 1 << j
        points.append((b, a, mask))
    assert price(rows, mask) == points[-1]
    return points


def pareto(points):
    out = []
    for x in sorted(points):
        if not out or x[1] < out[-1][1]:
            out.append(x)
    return out


def lower(points):
    corners = []
    for t in points:
        while len(corners) > 1:
            u, v = corners[-2:]
            if Q(v[1] - u[1], v[0] - u[0]) < Q(t[1] - v[1], t[0] - v[0]):
                break
            corners.pop()
        corners.append(t)
    return corners


def recover(curve, packet, rows, bits, flip, p, q, trade, expected):
    j, gain, spend = trade
    assert j == 620 and bits[j] == 1 and gain > 0 and spend > 0
    assert curve["completed"]
    held, hull = [[(b, a, int(m, 16)) for b, a, m in curve[key]] for key in ("deterministic", "expected")]
    assert curve_hash(held) == curve["deterministic_sha256"]
    assert curve_hash(hull) == curve["mixed_sha256"] and hull == lower(held) == expected
    assert held == pareto(held)
    for b, a, mask in held:
        assert all((mask >> t & 1) == bit for t, bit in bits.items())
        assert price(rows, mask) == (b, a, mask)
    sizes = curve["work"]["sizes"]
    assert len(sizes) == curve["shifts"] + 1 and sizes[0] == 1 and sizes[-1] == len(held)
    assert all(0 < y <= 2 * x for x, y in zip(sizes, sizes[1:]))
    expanded = 2 * sum(sizes[:-1])
    assert expanded == curve["work"]["expanded"] <= 50_000_000 and 3 * max(sizes) <= 1_000_000
    # Free the jointly dominated bits and include both choices for the one remaining trade.
    pool = [(b - q + z * spend, a - p - z * gain, mask ^ flip ^ (z << j))
            for b, a, mask in held for z in (0, 1)]
    free = pareto(pool)
    free_hull = lower(free)
    assert curve_hash(free) == packet["deterministic_sha256"] and len(free) == packet["count"]
    assert curve_hash(free_hull) == packet["mixed_sha256"] and len(free_hull) == packet["mixed_count"]
    print("83 held, hull, two copies, recovered, recovered hull, recorded expansions",
          len(held), len(hull), len(pool), len(free), len(free_hull), expanded)
    print("83 free deterministic", curve_hash(free))
    print("83 free expected", curve_hash(free_hull))
    print("83 alternative saves first ticks", gain, "spends second ticks", spend)
    return dict(added_first=gain, added_second=spend, expanded=expanded, expected=len(hull),
                old=len(free), old_expected=len(free_hull), points=len(held), trade_row=j)


def query_probes(item, entry, rows, bits, tick, hull):
    """Optional comparison against the query implementation, with no row rebuild."""
    (b0, a0, _), (b1, a1, _) = hull[:2]
    targets = [b0 - 1, b0, Q(b0 + b1, 2), sum(max(x[1], y[1]) for x, y in rows)]
    for t, mean in product(targets, (False, True)):
        reply = fixed_query.answer(item, entry, str(t * tick), mean, rebuild=False)
        assert reply["pos"] == item["pos"]
        middle = b0 < t < b1
        if t < b0:
            assert reply["status"] == "infeasible" and Q(reply["min_second"]) == b0 * tick
        elif middle and not mean and not entry["curve"]:
            assert reply["status"] == "unresolved" and Q(reply["lower_first"]) == (a0 + a1) * tick / 2
            witness = int(reply["feasible_mask_hex"], 16)
            assert price(rows, witness) == hull[0] and Q(reply["feasible_first"]) == a0 * tick
        else:
            assert reply["status"] == "optimal" and Q(reply["min_second"]) == b0 * tick
            assert reply["mean"] == mean and Q(reply["max_second"]) == t * tick
            if middle and mean:
                expected = (a0 + a1) * tick / 2
            elif middle:
                expected = min(a for b, a, _ in entry["curve"]["deterministic"] if b <= t) * tick
            else:
                expected = (a0 if t == b0 else hull[-1][1]) * tick
            first = second = weight = Q(0)
            assert 1 <= len(reply["modes"]) <= 1 + mean
            for mode in reply["modes"]:
                mask = int(mode["mask_hex"], 16)
                assert all((mask >> j & 1) == bit for j, bit in bits.items())
                b, a, _ = price(rows, mask)
                w = Q(mode["probability"])
                assert w > 0 and Q(mode["first"]) == a * tick and Q(mode["second"]) == b * tick
                weight += w
                first += a * tick * w
                second += b * tick * w
            assert weight == 1 and Q(reply["first"]) == first == expected
            assert Q(reply["second"]) == second <= t * tick
        query_counts[reply["status"]] += 1


query_counts = Counter()
if sys.argv[1:]:
    assert sys.argv[1:] == ["--query"]
    sys.path.insert(0, str(SRC.resolve()))
    import fixed_query


first_bad, any_bad, totals = [], [], Counter()
assert set(fixed) == {r["pos"] for r in report["rows"] if "restricted" in r}
for i, entry in fixed.items():
    line = report["rows"][i]
    prior = past[i]["fixed"]
    m, k, s = line["m"], line["k"], line["thin"]["rank"]
    assert (entry["m"], entry["k"], entry["s"]) == (m, k, s) and entry["source"] == past[i]["source"]
    factors = entry["factors"]
    bits = {f["row"]: int(Q(f["twice_constant"]) < 0) for f in factors}
    assert list(bits) == prior["blocked"] == prior["zero_delta"] == sorted(bits)
    assert len(factors) == len(bits) and not prior["zero_left"] and not prior["in_span"]
    assert all(f["bit"] == bits[f["row"]] and 0 <= f["row"] < m for f in factors)
    assert all(factors[0][key] == prior[key] for key in ("twice_constant", "bit"))
    assert factors[0]["row"] == prior["first"]
    assert int(prior["excluded_mask"], 16) == (1 - prior["bit"]) << prior["first"]
    det = minor(entry["proof"], m - len(bits), k - 64 - s, 64 + s, s, True)
    assert entry["proof"]["frame"]["det"] == prior["screen"]["det"]
    raw = gzip.decompress((TABLES / logs[i]["file"]).read_bytes())
    assert len(raw) == logs[i]["source_bytes"]
    item = json.loads(raw)
    assert all(item[z] == line[z] for z in ("pos", "layer", "name"))
    assert item["run"]["capture"] == digest(TABLES / "capture.json")
    assert all(source[name] == pin for name, pin in item["run"]["source"].items())
    old = read(SHEARS / entry["source"])
    assert all(old[key] == item[key] for key in ("tensor", "bank"))
    assert old["codes_checked"] == 2 * len(item["costs"]["pieces"])
    assert item["costs"]["sizes"] == [m, k, 32, 32]
    assert item["w_bits"] == m * (4 * k + 16) and item["x_bits"] == 64 * (8 * k + 16)
    rows = item["costs"]["rows"]
    tick = Q(2) ** item["costs"]["unit"] * item["costs"]["gcd"]
    assert len(rows) == m and tick > 0
    packet = item["results"]["row"]
    assert packet["completed"] and packet["width"] == 1
    bad, good, trades = [], [], []
    p = q = 0
    for j, bit in bits.items():
        (a, b), (c, d) = rows[j][bit], rows[j][1 - bit]
        if a > c and b > d:
            bad.append(j)
            p += a - c
            q += b - d
        elif a < c and b < d:
            good.append(j)
        else:
            assert a > c and b < d
            trades.append((j, a - c, d - b))
    if prior["first"] in bad:
        first_bad.append(i)
    if bad:
        any_bad.append(i)
    totals.update(worse=len(bad), best=len(good), trade=len(trades))
    print(f"{i:3} fixed", " ".join(f"{j}={b}" for j, b in bits.items()),
          "worse", bad, "best", good, "trade", [t[0] for t in trades], "det", det)
    free, constrained = exposed(rows, {}), exposed(rows, bits)
    assert curve_hash(free) == packet["mixed_sha256"] and len(free) == packet["mixed_count"]
    assert list(free[0][:2]) == packet["first"] and list(free[-1][:2]) == packet["last"]
    flip = sum(1 << j for j in bad)
    check = dict(blocked=len(bits), joint_loss=len(bad), first_blocked_bad=prior["first"] in bad,
                 det=det, first=str(p * tick), second=str(q * tick))
    for name, point in (("free", free), ("forced", constrained)):
        check[name + "_min_first"] = str(point[-1][1] * tick)
        check[name + "_min_second"] = str(point[0][0] * tick)
    if i == 83:
        trade, = trades
        check["trade"] = recover(entry["curve"], packet, rows, bits, flip, p, q, trade, constrained)
    else:
        assert not trades and entry["curve"] is None
        assert constrained == [(b + q, a + p, mask ^ flip) for b, a, mask in free]
    assert check == line["restricted"]
    assert constrained[0][0] == free[0][0] + q
    assert constrained[-1][1] == free[-1][1] + p + sum(t[1] for t in trades)
    if sys.argv[1:]:
        query_probes(item, entry, rows, bits, tick, constrained)
print("First blocked strictly worse", first_bad)
print("All affected", any_bad, "remaining", sorted(set(fixed) - set(any_bad)))
print("Blocked rows", dict(totals))
assert totals == dict(worse=21, best=12, trade=1) and set(any_bad) - set(first_bad) == {66}
assert report["summary"]["short"] == dict(negative=len(fixed), positive=168 - len(fixed),
                                         first_worse=len(first_bad), worse=len(any_bad),
                                         forced=totals.total(), worse_rows=totals["worse"])


# Two tiny boundary checks independent of the measured words.
A, U0, U1 = (0, 1, 0), (0, 2, 0), (-1, 2, 0)
B = [(0, 127, 0), (127, 127, 0)]
assert tuple(x - y for x, y in zip(B[0], B[1])) == tuple(127 * (x - y) for x, y in zip(U1, U0))
for U, loss, error in [(U0, 1, 2), (U1, 2, 1)]:
    residual = [x - y for x, y in zip(A, U)]
    assert sum(x**2 for x in residual) == loss
    assert sum(sum(x * y for x, y in zip(residual, col))**2 for col in B) == error * 127**2
print("Boundary with H in span(B) yields fixed/free product errors 2/1 in units of 127^2")
example = [[(1, 0), (0, 2)], [(5, 0), (0, 3)], [(2, 0), (0, 1)]]
held = pareto(price(example, mask) for mask in range(4))
missing = [t for t in held if t[:2] != (2, 7)]
assert len(held) == len(missing) + 1 and lower(held) == lower(missing)
assert pareto(price(example, mask) for mask in range(8)) == pareto(
    missing + [(b + 1, a - 2, m ^ 4) for b, a, m in missing])
print("Omitting (second, first) = (2, 7) changes the restricted staircase only")
if query_counts:
    assert query_counts == dict(infeasible=36, optimal=91, unresolved=17)
    print("Additional production query comparisons", dict(query_counts))

