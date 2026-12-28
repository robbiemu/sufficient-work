"""Check bank products, exact costs and supporting lines on pinned receipts only."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
import gzip
from hashlib import sha256
from itertools import pairwise, product
import json
from math import fsum, gcd, isqrt, prod
from pathlib import Path


ROOT = Path("artifacts/tc-overnight")
S = ROOT / "shared"
D = S / "fused"
FROZEN = "83e0205f52129dd029fd7d1ca1dfd931b880214804933fb7bea6ac0ab3722514"
PLAN = "dc25d967de07c8cbfdb9eadceb080823e9ecabd90ff9ce2ec3605f475f5ec6ec"
TARGET = "dc8ffa6976749970e12b2495ad783a89987b0daaef47b4eaec1125e8ac2b9fc9"
PRIME = 65521
MEM, WORK = 1_000_000, 50_000_000
UNIT = 2**160
POLICIES = ("separate", "fused")
NAMES = "q k v o gate up down".split()
ORDER = [0, 12] + [i for i in range(1, 24) if i != 12]
if not __debug__:
    raise ValueError("Run with assertions enabled")


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def read(file):
    return json.loads(file.read_bytes())


assert digest(ROOT / "plans/fused.md") == PLAN
assert digest(D / "stack.json") == TARGET
assert digest(ROOT / "checks/worker.json") == FROZEN
snapshot = read(ROOT / "checks/worker.json")
root = read(D / "stack.json")
assert len(snapshot["jobs"]) == 121 and root["meta"]["unit"] == -160
assert all(PRIME % j for j in range(2, isqrt(PRIME) + 1))


@cache
def source(name):
    path, = (d / name for d in (S, ROOT / "checks", ROOT / "t") if (d / name).is_file())
    h = digest(path)
    if name not in ("fusion.py", "measure_fusion.py", "fused_rank.py"):
        assert h == snapshot["scripts"][name]["sha256"]
    return h


def archive(path):
    z = path.read_bytes()
    ref = snapshot["files"][path.name]
    h = sha256(z).hexdigest()
    assert h == ref["sha256"] and len(z) == ref["bytes"]
    return json.loads(gzip.decompress(z) if path.suffix == ".gz" else z), h


assert set(root["pins"]) == set("budget.py frontier.py wire.py joint_menu.py "
                                "night_guard.py fusion.py measure_fusion.py".split())
assert all(source(k) == v for k, v in root["pins"].items())
cap, cap_hash = archive(S / "tables/capture.json")
assert cap["capture_sha256"] == source("capture_shared.py")
supp = read(ROOT / "reports/support.json")
repair, repair_hash = archive(S / "shears/deficiency.json")
assert repair_hash == supp["costs"]["deficiency"]["sha256"]
assert repair["code"] == source("deficiency.py") and repair["failures"]["tile"] == [87]
assert repair["activation"] == cap["activation_sha256"]
patched, = (x for x in repair["results"] if x["source"] == "shear-tile-087.json")
log = {}
for file in sorted((S / "tables").glob("quant*.out")):
    assert digest(file) == snapshot["files"][file.name]["sha256"]
    for line in file.read_text().splitlines():
        item = json.loads(line)
        assert item["pos"] not in log
        log[item["pos"]] = item
assert set(log) == set(range(168))


def response(proof, width, keep, stacked=False):
    assert proof["certified"] and not proof["failed"] and proof["prime"] == PRIME
    assert 1 <= proof["g"] == width <= 152
    frame, check = proof["frame"], proof["check" if stacked else "response"]
    assert frame["keep"] == keep and 0 < frame["det"] < PRIME
    assert len(frame["pivots"]) == len(keep) and frame["free"]
    assert sorted(frame["pivots"] + frame["free"]) == list(range(65))
    assert check["block"] == 384 and check["pivots"] == [check["det"]]
    assert 0 < check["det"] < PRIME and len(bytes.fromhex(check["residue_sha256"])) == 32
    assert width*PRIME**2 + PRIME < 2**51 and 65*PRIME**2 < 2**40
    return frame


def receipt(i):
    name = NAMES[i % 7] + "_proj"
    layer = ORDER[i // 7]
    module, family, m, k = cap["layout"][name]
    bank = f"b{layer:02d}_{family}"
    path = S / f"tables/projection-{i:03d}.json.gz"
    prior, tag = archive(path)
    assert log[i]["file"] == path.name and log[i]["sha256"] == tag
    private, _ = archive(S / f"private/private-{i:03d}.json")
    shear, shash = archive(S / f"shears/shear-tile-{i:03d}.json")
    wire, _ = archive(S / f"transfer/lowbits-{i:03d}.json")
    assert private["shear"] == shash and shear["phase"] == "tile"
    for entry in (prior, private, wire, shear):
        info = entry["run"]
        assert (entry["pos"], entry["name"], entry["layer"], entry["bank"]) == (i, name, layer, bank)
        assert entry["tensor"] == f"model.layers.{layer}.{module}.{name}.weight"
        assert info["capture"] == cap_hash and info["threads"] == 1
        assert all(info[a] == cap[a] for a in ("checkpoint", "revision", "data_sha256", "panels_sha256"))
        if entry is not prior:
            assert info["activation"] == cap["activation_sha256"] and entry["table"] == tag
        pins = info["source" if entry is prior else "sources"]
        assert all(source(key) == h for key, h in pins.items())
    assert prior["w_bits"] == (4*k + 16)*m and prior["x_bits"] == 64*(8*k + 16)
    assert prior["costs"]["sizes"] == [m, k, 32, 32]
    assert m % 128 == k % 16 == 0
    assert 2*len(prior["costs"]["pieces"]) == m//64 == private["checks"]
    assert shear["codes_checked"] == private["checks"] == wire["codes_checked"]
    reserved, _ = archive(S / f"tables/reserved-{i:03d}.json")
    assert reserved == dict(pos=i, slots=MEM, cap=WORK, sources=prior["run"]["source"])
    extra, _ = archive(S / f"private/private-reserve-{i:03d}.json")
    assert extra == dict(pos=i, memory=MEM, work=WORK, driver=source("measure_private.py"))
    assert private["covered"] and private["result"]["complete"] and prior["results"]["tiled"]["completed"]
    assert private["result"]["peak"] <= MEM and private["result"]["expanded"] <= WORK
    classes = private["groups"]
    bins = [list(range(64))] if i < 3 else [[j] for j in range(64)]
    ids = [b[0] for b in bins]
    assert classes["bins"] == bins and classes["ids"] == ids and classes["zeros"] == []
    assert classes["active"] == [True]*len(ids)
    counts = [[sum(j < 32 for j in b), sum(j >= 32 for j in b)] for b in bins]
    assert classes["counts"] == counts
    a, b = counts[0]
    mixed = any(a*d != b*c for c, d in counts)
    assert classes["predicted"] == private["allowed"] == (
        ["00", "01", "10", "11"] if mixed else ["00", "11"])
    q = classes["proof"]
    assert q["p"] == PRIME and 0 < q["det"] < PRIME and q["pivots"] == list(range(len(ids)))
    proof = shear["sparse"]
    if i == 87:
        assert not proof["certified"] and private["weight"] == "gram" and shear["test"]["certified"]
        assert repair["sources"] == shear["run"]["sources"] and patched["parent"] == shash
        proof = patched["sparse"]
        f = patched["frame"]
        ids = f["basis"]
        assert f["columns"] == f["nonzero_distinct"] == 64
        assert f["rank"] == len(set(ids)) == len(ids) == len(f["pivots"]) == 10
        assert f["pivots"] == proof["frame"]["pivots"] and len(bytes.fromhex(f["echelon"])) == 32
        rec, = (x for x in supp["span"] if x["phase"] == "tile")
        assert rec["pos"] == i and rec["dim"] == rec["activation_rank"] == 10
        assert rec["minor"] == proof["response"]["det"] == 5928 and rec["prime"] == PRIME
        print("87", bank, "full activation rank", len(q["pivots"]), "suffix", len(ids),
              "basis and tile determinants", proof["frame"]["det"], rec["minor"])
    else:
        assert private["weight"] == "minor"
    assert (proof["s"], proof["left"], proof["right"], proof["width"]) == (1, k - 65, 65, 64)
    frame = response(proof, m//64, ids)
    code = prior["costs"]["x_sha256"], private["x_alt"]
    assert all(len(bytes.fromhex(h)) == 32 for h in code)
    return prior, private, wire, (code, classes, frame, 64*(k + 2))


def certify(curve, pool):
    """Check each witness and cover every supplied point at its own budget."""
    assert curve and all(b < d and a > c for (b, a), (d, c) in pairwise(curve))
    for b, a in pool:
        assert any(x <= b and y <= a for x, y in curve)


def verify_tiles(rows, points):
    # Drop only strictly dominated choices. Inspect all remaining small combinations.
    fixed_b = fixed_a = 0
    trades = []
    for u, v in rows:
        b, a = min(u, v)
        d, c = max(u, v)
        assert b < d and a != c
        if a < c:
            fixed_b += b
            fixed_a += a
        else:
            trades.append((u, v))
    assert len(trades) <= 12
    options = ((fixed_b + sum(b for b, a in z), fixed_a + sum(a for b, a in z))
               for z in product(*trades))
    certify(points, options)
    return 2**len(trades)


def amt(info):
    return info["gcd"] << (info["unit"] + 160)


def leaf(i, prior, private, wire, totals, slacks):
    raw, alt = prior["costs"], private["extra"]
    m, k, _, _ = raw["sizes"]
    g = m//64
    assert len(raw["rows"]) == m and len(alt["tiles"]) == g
    assert amt(private["units"]) == gcd(amt(raw), amt(alt))
    base = [[tuple(amt(raw)*sum(v[j][t] for v in raw["rows"][r:r+64]) for t in range(2))
             for j in range(2)] for r in range(0, m, 64)]
    clipped = [[tuple(amt(alt)*x for x in w) for w in tile] for tile in alt["tiles"]]
    bits = [[0, 0] for _ in range(g)]
    assert len(wire["profiles"]) == 2
    for arm, profile in enumerate(wire["profiles"]):
        assert len(profile["tags"]) == m
        for j, (a, b, c, d) in enumerate(profile["tags"]):
            assert min(a, b, c, d) >= 0 and 16*(a+b+c+d) == k
            bits[j//64][arm] += 3*k + 2*(k//16) + 4*b + 7*c + 16*d
    limit = 2*m + 7*m*k//16

    def framed(n):
        return 2*m + 1 + min((n+7)//8, m*k//2)

    if framed(sum(max(row) for row in bits)) > limit:
        totals["any_mask_can_exceed"] += 1
        assert i == 1 and framed(sum(z[1] for z in bits)) == 50_657 and limit == 50_432
        print("over cap", i, "all /8, size and limit", 50_657, limit)
    pairs = {}
    for key in private["allowed"]:
        totals["allowed_arms"] += 1
        lhs, rhs = ((base, clipped)[int(bit)] for bit in key)
        costs = [[(y[j][1], x[j][0]) for j in range(2)] for x, y in zip(lhs, rhs, strict=True)]
        curve = []
        for b, a, word in private["result"]["arms"][key]:
            mask = int(word, 16)
            assert 0 <= mask < 1 << g
            choices = [(mask >> t) & 1 for t in range(g)]
            price = framed(sum(bits[t][w] for t, w in enumerate(choices)))
            slacks.append((limit - price, i, key, word, price, limit))
            assert price <= limit
            pair = tuple(sum(costs[t][w][l] for t, w in enumerate(choices)) for l in range(2))
            assert pair == (amt(private["units"])*b, amt(private["units"])*a)
            pairs[key, mask] = pair
            curve.append(pair)
        if key == "00":
            assert curve == [(amt(raw)*b, amt(raw)*a)
                             for b, a, _ in prior["results"]["tiled"]["deterministic"]]
        totals["tile_cases"] += verify_tiles(costs, curve)
    totals["saved_masks"] += len(pairs)
    totals["weight"] += m*(2+k//2)
    totals["separate"] += 64*(k+2)
    totals["tile_checks"] += g
    return pairs


def recover(bank, leaves, totals):
    """Compare both policies to the full unpruned Cartesian product of allowed arm curves."""
    sources = [leaves[i] for i in bank["ids"]]
    universe = {}
    for labels in product(*sources):
        costs = [s[c] for s, c in zip(sources, labels, strict=True)]
        universe[labels] = tuple(map(sum, zip(*costs)))
    totals["bank_cases"] += len(universe)
    shared = {k: v for k, v in universe.items() if len({arm for arm, z in k}) == 1}
    assert len(shared) == bank["count"]["fused"]
    for pol, candidates in zip(POLICIES, (universe, shared)):
        table = bank["curves"][pol]
        pairs = []
        for b, a, tags in table:
            assert candidates[tuple(map(tuple, tags))] == (b, a)
            pairs.append((b, a))
        certify(pairs, candidates.values())
        totals[pol+"_pairs"] += len(pairs)
        totals[pol+"_generated"] += bank["count"][pol]
    # The timed comparator first reduces each single-consumer union.
    def count(opts):
        unique = set(opts.values())
        return sum(not any(c <= b and d <= a and (c, d) != (b, a) for c, d in unique)
                   for b, a in unique)
    assert prod(map(count, sources)) == bank["count"]["separate"]


def load_banks():
    totals, groups = Counter(), defaultdict(list)
    slacks, leaves, frames = [], [], []
    for i in range(168):
        prior, private, wire, frame = receipt(i)
        groups[prior["bank"]].append(i)
        frames.append(frame)
        leaves.append(leaf(i, prior, private, wire, totals, slacks))
    banks = root["banks"]
    assert len(banks) == len(groups) == len(cap["banks"]) == 96
    rank_rows = []
    rank_log = (D / "fusedcheck01.out").read_text().splitlines()
    for bank, (name, ids) in zip(banks, groups.items(), strict=True):
        assert bank["bank"] == name and bank["ids"] == ids and name in cap["banks"]
        frame = frames[ids[0]]
        assert all(frames[i] == frame for i in ids) and bank["activation"] == frame[-1]
        totals["fused"] += frame[-1]
        assert name.endswith({1: ("_down", "_o"), 2: "_gate_up", 3: "_qkv"}[len(ids)])
        if len(ids) > 1:
            j = len(rank_rows)
            file = D / f"fused-rank-{j:02d}.json"
            h = digest(file)
            assert h == root["ranks"][j] and rank_log[j].split() == [file.name, "True", h]
            row = read(file)
            assert row["source"] == source("fused_rank.py") and row["snapshot"] == FROZEN
            assert (row["idx"], row["positions"], row["bank"]) == (j, ids, name)
            n = {2: 152, 3: 18}[len(ids)]
            assert row["checked"] == n and frame[-1] == 64*(896+2)
            assert response(row["proof"], n, frame[1]["ids"], True) == frame[2]
            totals["stack_checks"] += n
            rank_rows.append(row)
        recover(bank, leaves, totals)
    assert len(rank_rows) == len(root["ranks"]) == len(rank_log) == 48
    meta = root["meta"]
    assert not meta["misses"] and meta["checks"] == totals["allowed_arms"]
    assert meta["masks"] == len(slacks) == totals["saved_masks"]
    assert meta["weight_bytes"] == totals["weight"]
    for pol in POLICIES:
        assert meta[pol+"_xbytes"] == totals[pol]
    assert report["rank"]["positions"] == len(rank_rows)
    assert report["rank"]["checks"] == totals["stack_checks"]
    assert report["rank"]["peak"] == max(r["peak_kib"] for r in rank_rows)
    for key, value in report["rank"]["times"].items():
        assert all(r[key] >= 0 for r in rank_rows)
        assert abs(value - fsum(r[key] for r in rank_rows)) < 1e-10
    print("stacked widths", dict(Counter(r["proof"]["g"] for r in rank_rows)), "prime", PRIME)
    print("rank time incl setup %.6f peak KiB %d" % (
        fsum(r["setup_s"] + r["elapsed_s"] for r in rank_rows), max(r["peak_kib"] for r in rank_rows)))
    print("stack time before publication %.6f peak KiB %d" % (root["total_s"], root["peak_kib"]))
    print("tables", dict(sorted(totals.items())))
    print("least slack bytes, position, arm, hex mask, size, limit", min(slacks))
    print("separate and fused payloads", *(totals["weight"] + totals[p] for p in POLICIES),
          "saved", totals["separate"] - totals["fused"])
    return banks


def global_cert(banks, pol):
    """Only check accounting on the capped deterministic search. Prove the mean via duality."""
    curves = [b["curves"][pol] for b in banks]
    ans = root["answers"][pol]
    reserve = read(D / f"stack-{pol}.reserve")
    assert reserve == dict(policy=pol, pins=root["pins"], work=WORK, memory=MEM)
    assert not ans["done"] and "deterministic" not in ans
    work = ans["work"]
    order = sorted(range(96), key=lambda i: (len(curves[i]), i))
    current, cost, peak = 1, 0, 0
    assert len(work["stages"]) == 90
    for idx, (i, n, k, retained) in enumerate(work["stages"]):
        assert i == order[idx] and n == current and k == len(curves[i]) and 1 <= retained <= n*k
        current, cost, peak = retained, cost+n*k, max(peak, n+2*n*k)
    i = order[90]
    next_pairs = current*len(curves[i])
    bound = current+2*next_pairs
    assert work["stop"] == [i, next_pairs, bound]
    assert peak == work["peak"] <= MEM < bound and cost == work["used"] <= WORK-next_pairs
    assert loss_log[POLICIES.index(pol)].split() == [pol, "False", str(len(ans["expected"])),
                                                   "0", str(cost), str(peak)]
    print(pol, "charged pairs, peak, stop", cost, peak, work["stop"])
    h = sha256()
    pairs = []
    for b, a, word in ans["expected"]:
        h.update(f"{b} {a} {word}\n".encode())
        label = int(word, 16)
        x = y = 0
        for curve in curves:
            label, index = divmod(label, 1 << (len(curve)-1).bit_length())
            c, d, _ = curve[index]
            x += c
            y += d
        assert label == 0 and (b, a) == (x, y)
        pairs.append((b, a))
    assert ans["mixed_sha256"] == h.hexdigest()
    assert pairs[0] == tuple(map(sum, zip(*(c[0][:2] for c in curves))))
    assert pairs[-1] == tuple(map(sum, zip(*(c[-1][:2] for c in curves))))
    prev = None
    for (b, a), (d, c) in pairwise(pairs):
        u, v = a-c, d-b
        assert u > 0 and v > 0 and (prev is None or prev > Q(u, v))
        prev = Q(u, v)
        lower = sum(min(u*t + v*f for t, f, _ in row) for row in curves)
        assert u*b + v*a == u*d + v*c == lower
    summary = report[pol]
    assert summary["vertices"] == len(pairs)
    assert summary["completed"] == len(work["stages"]) and summary["stop"] == work["stop"]
    assert summary["expanded"] == cost and summary["peak"] == peak
    assert Q(summary["lower_second"]) == Q(pairs[0][0], UNIT)
    assert Q(summary["lower_first"]) == Q(pairs[-1][1], UNIT)
    assert Q(summary["max_drop"]) == max(Q(a-c, UNIT) for (_, a), (_, c) in pairwise(pairs))
    assert Q(summary["relative"]) == max(Q(a-c, c) for (_, a), (_, c) in pairwise(pairs))
    print(pol, len(pairs), "vertices", len(pairs)-1, "supporting lines", h.hexdigest())
    print(pol, "second range and least first", *(float(Q(z, UNIT)) for z in
          (pairs[0][0], pairs[-1][0], pairs[-1][1])))
    return pairs


def tangent(curve):
    # At each exposed point, go to the furthest point at the steepest improvement.
    vertices = [curve[0]]
    while vertices[-1] != curve[-1]:
        b, a = vertices[-1]
        vertices.append(max((z for z in curve if z[0] > b),
                            key=lambda z: (Q(a-z[1], z[0]-b), z[0])))
    return vertices


def price(curve, budget, mean):
    for i, (b, a) in enumerate(curve):
        if b > budget:
            if not i:
                return None
            x, y = curve[i-1]
            return y + Q(a-y, b-x)*(budget-x) if mean else y
    return curve[-1][1]


def compare(left, right, mean):
    def status(b):
        a, c = (price(path, b, mean) for path in (left, right))
        assert a is not None and (c is None or c >= a)
        return "unavailable" if c is None else "loss" if c > a else "equal"

    mid = Q(left[0][0]+left[-1][0], 2)
    marks = sorted({p[0] for path in (left, right) for p in path})
    tally = Counter(status(b) for b in marks)
    return tally, status(mid), mid


def compare_banks(banks):
    for mean in (False, True):
        marks, midpoint, ever = Counter(), Counter(), Counter()
        for bank, row in zip(banks, report["local"], strict=True):
            x, y = [[(b, a) for b, a, _ in bank["curves"][p]] for p in POLICIES]
            if not mean:
                stats, _, _ = compare(x, y, False)
                assert row == dict(bank=bank["bank"], positions=bank["ids"],
                                   points=[len(x), len(y)], candidates=bank["count"], identical=x == y,
                                   lost_feasibility=stats["unavailable"], worse=stats["loss"], same=stats["equal"])
            if len(bank["ids"]) == 1:
                assert x == y
                continue
            if mean:
                x, y = tangent(x), tangent(y)
            scores, m, _ = compare(x, y, mean)
            marks.update(scores)
            midpoint[m] += 1
            ever["higher_floor"] += x[0][0] < y[0][0]
            ever["higher_best"] += x[-1][1] < y[-1][1]
            ever["strict_common"] += scores["loss"] > 0
            ever["same"] += x == y
        if not mean:
            assert report["tally"] == dict(identical=ever["same"], lost=ever["higher_floor"],
                                           higher=ever["strict_common"],
                                           alternatives=sum(sum(b["count"].values()) for b in banks))
        print("expected" if mean else "deterministic", "shared banks", dict(ever),
              "breakpoints", dict(marks), "midpoints", dict(midpoint))


file = ROOT / "reports/fusion.json"
assert digest(file) == "a476c3d89ba2c9e20108ff0f48d260f838a46ee236760a4a178ae6dcc6006f9a"
report = read(file)
assert report["meta"] == root["meta"] and report["work_s"] == root["total_s"]
assert report["peak"] == root["peak_kib"]
banks = load_banks()
compare_banks(banks)
loss_log = (D / "fusedloss01.out").read_text().splitlines()
assert loss_log[2].split()[:3] == ["stack.json", str((D / "stack.json").stat().st_size), TARGET]
left, right = (global_cert(banks, p) for p in POLICIES)
counts, outcome, mid = compare(left, right, True)
print("global expected breakpoints", dict(counts), "midpoint", outcome)
print("midpoint second budget", mid/UNIT, float(mid/UNIT))
vals = []
for pol, curve in zip(POLICIES, (left, right)):
    val = price(curve, mid, True)/UNIT
    feasible = Q(price(curve, mid, False), UNIT)
    assert val == Q(report[pol]["expected_middle"]) < feasible
    vals.append(val)
    print(pol, "expected first", val, float(val), "left vertex first", float(feasible))
print("expected first difference", float(vals[1]-vals[0]))


# Distinct from computing either full deterministic staircase. Monotone chords
# bound every interval, and each vertex has a deterministic attaining action.
common = right[0][0]
cuts = sorted({x for c in (left, right) for x, _ in c if x >= common})
ranges = [(price(right, y, True) - price(left, x, False),
           price(right, x, False) - price(left, y, True)) for x, y in pairwise(cuts)]
tail = right[-1][1] - left[-1][1]
ranges.append((tail, tail))
assert all(0 < lo <= hi for lo, hi in ranges)
lower, upper = min(l for l, u in ranges), max(u for l, u in ranges)


def separate_bounds(first, second):
    # Use only the intervals of the policy supplying the deterministic vertex.
    vals = [price(second, end, True) - y
            for (_, y), (end, _) in pairwise(first) if end > common]
    return min(vals + [second[-1][1]-first[-1][1]])


assert lower == separate_bounds(left, right) == tail
assert upper == -separate_bounds(right, left)
print("finite cells plus tail", len(cuts)-1, 1)
print("global deterministic gap lower", Q(lower, UNIT), float(Q(lower, UNIT)))
print("global deterministic gap upper", Q(upper, UNIT), float(Q(upper, UNIT)))

bounds = report["bounds"]
assert Q(bounds["low"])*UNIT == lower and Q(bounds["high"])*UNIT == upper
assert bounds["events"] == len(cuts)
for record, x, (lo, hi) in zip(bounds["cells"], cuts, ranges, strict=True):
    assert record == dict(start=str(Q(x, UNIT)), low=str(Q(lo, UNIT)), high=str(Q(hi, UNIT)))
print("report agrees on bank tables, mean curves, stack caps and every band")


def verify_queries(query):
    """Optional external comparison against a supplied production query function."""
    checked = Counter()
    for pol, points in zip(POLICIES, (left, right)):
        probes = {Q(x) for x, y in points}
        probes.update(Q(x+d, 2) for (x, _), (d, _) in pairwise(points))
        probes.update((points[0][0]-1, points[-1][0]+1, mid))
        for bound in sorted(probes):
            for mean in (False, True):
                out = query(root, "middle" if bound == mid else str(Q(bound, UNIT)), pol, mean)
                assert Q(out["second_budget"])*UNIT == bound
                best = price(points, bound, True)
                seen = price(points, bound, False)
                if best is None:
                    assert out["status"] == "infeasible"
                elif not mean and best != seen:
                    assert out["status"] == "unresolved"
                    assert (Q(out["lower"])*UNIT, Q(out["feasible"])*UNIT) == (best, seen)
                else:
                    assert out["status"] == "optimal" and Q(out["first"])*UNIT == best
                    assert Q(out["second"])*UNIT <= bound
                    modes = out["modes"]
                    assert 1 <= len(modes) <= 1 + int(mean)
                    assert sum(Q(v["probability"]) for v in modes) == 1
                    for key in ("first", "second"):
                        assert sum(Q(v["probability"])*Q(v[key]) for v in modes) == Q(out[key])
                    for mode in modes:
                        actions = mode["actions"]
                        assert len(actions) == 168 and Q(mode["probability"]) > 0
                        total_b = total_a = 0
                        for bank in banks:
                            chosen = [[actions[i][1], int(actions[i][2], 16)] for i in bank["ids"]]
                            pair, = ((b, a) for b, a, t in bank["curves"][pol] if t == chosen)
                            total_b += pair[0]
                            total_a += pair[1]
                        assert Q(mode["first"])*UNIT == total_a and Q(mode["second"])*UNIT == total_b
                checked[out["status"]] += 1
    assert checked == Counter(optimal=1336, unresolved=444, infeasible=4)
    print(checked)
