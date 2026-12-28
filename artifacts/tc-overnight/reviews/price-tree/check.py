"""Offline review of the supplied midpoint certificates from artifacts/tc-overnight.

Run with Python 3.11, assertions on. No solver imports, search or construction.
"""
from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import accumulate, pairwise
import json
from math import isfinite
from pathlib import Path
from statistics import median


REV = Path(__file__).resolve().parent
TABLES, PROOFS = Path("shared/tables"), Path("shared/midpoints")
STAGES = ("read", "prep", "search", "verify", "compare", "save", "wall")
WORK, SLOTS = 50_000_000, 1_000_000
NEW = [123, 138, 144, 151, 158, 165, 166]


def digest(b):
    return sha256(b).hexdigest()


def index(paths):
    logs = [json.loads(line) for p in paths for line in p.read_text().splitlines()]
    assert [v["pos"] for v in logs] == list(range(168))
    return logs


def sums(table, mask):
    assert 0 <= mask < (1 << len(table))
    a, b = zip(*(row[(mask >> i) & 1] for i, row in enumerate(table)))
    return [sum(b), sum(a)]


def endpoints(rows, old):
    # Two independent rowwise minimizations retain only strict tradeoffs.
    left = right = 0
    switches = []
    for i, (x, y) in enumerate(rows):
        assert len(x) == len(y) == 2 and all(type(n) is int and n >= 0 for n in x+y)
        left |= int(y[::-1] < x[::-1]) << i
        right |= int(y < x) << i
        if (x[0]-y[0]) * (x[1]-y[1]) < 0:
            switches.append((abs(x[1]-y[1]), abs(x[0]-y[0]), i))
    b, a = sums(rows, left)
    h, z = sums(rows, right)
    assert [b, a] == old["first"] and [h, z] == old["last"]
    assert (left ^ right) == sum(1 << i for c, v, i in switches)
    assert (len(rows), 1, len(switches)) == (old["blocks"], old["width"], old["conflicts"])
    switches.sort(key=lambda x: F(x[0], x[1]))
    for (c, v, _), (d, u, _) in pairwise(switches):
        assert v*d > u*c
    return b, a, h, z, left, right, switches


def certificate(steps, allowance, gain, proof, result):
    # Validate the existing array in storage order. No unlisted node is visited.
    m = len(steps)
    costs = list(accumulate((c for c, v, _ in steps), initial=0))
    values = list(accumulate((v for c, v, _ in steps), initial=0))
    tree = proof["tree"]
    paths = {0: {}}
    splits, priced, needs = {}, [], []
    infeasible = cover = leaf_checks = zero = 0
    pending = peak_min = possible = peak_max = best_prefix = 0
    for n, token in enumerate(tree):
        if n % 2:
            # One parent was popped immediately before each saved child pair.
            assert 0 < pending <= possible
            pending -= 1
            possible -= 1
        fixed = paths.pop(n)
        yes = [i for i in fixed if fixed[i]]
        forced = sum(steps[i][0] for i in yes)
        branch = isinstance(token, list)
        if branch:
            label, off = token
            assert type(label) is type(off) is int and n < off < len(tree)-1 and off % 2
            pivot = label-1
            assert off not in paths and off+1 not in paths
            paths[off], paths[off+1] = fixed | {pivot: 0}, fixed | {pivot: 1}
        else:
            assert type(token) is int and token <= 0
            cover += 1 << (m-len(fixed))
            if token == -1:
                assert forced > allowance
                needs.append(forced)
                infeasible += 1
                leaf_checks += len(yes)
                continue
            pivot = m if token == 0 else -token-2
            leaf_checks += m
        # Prefix before the recorded price cut, corrected for fixed switches.
        # Its margins equal the sum of all forced and profitable free margins.
        if branch or token != 0:
            assert 0 <= pivot < m and pivot not in fixed
        used, earned = costs[pivot], values[pivot]
        for i, on in fixed.items():
            delta = on - int(i < pivot)
            used += delta*steps[i][0]
            earned += delta*steps[i][1]
        assert forced <= used <= allowance
        best_prefix = max(best_prefix, earned)
        assert best_prefix <= gain
        if pivot == m:
            assert earned <= gain
            zero += 1
            priced.append((earned, -n))
            continue
        c, v, _ = steps[pivot]
        assert allowance < used+c
        upper = earned + (allowance-used)*v//c
        # Every recorded split required a push. Other pushes could only
        # occur above the best already feasible prefix in storage order.
        if upper > best_prefix:
            possible += 1
            peak_max = max(peak_max, possible)
        if branch:
            assert upper > best_prefix
            pending += 1
            peak_min = max(peak_min, pending)
            splits[off] = (upper, -n)
            continue
        priced.append((upper, -n))
        assert upper <= gain
        # Last integer extra cost still excluding gain+1, then one more.
        target = (gain+1-earned)*c
        need = used + (target-1)//v + 1
        assert allowance < need and (need-1-used)*v < target <= (need-used)*v
        needs.append(need)
    assert not paths and cover == (1 << m)
    leaves = len(priced) + infeasible
    assert leaves == result["leaves"] == len(splits)+1
    assert len(tree) == 2*leaves-1
    assert max(priced)[0] == gain
    # Child pairs mark the order of splits. Fractional bounds only decrease.
    order = [splits[j] for j in range(1, len(tree), 2)]
    assert order == sorted(order, reverse=True)
    assert not order or order[-1] >= max(priced)
    assert proof["checks"] == (len(tree)-infeasible)*m
    assert result["checks"] == leaf_checks
    assert pending == 0 and peak_min <= proof["peak"] <= peak_max <= leaves
    return min(needs, default=None), infeasible, zero


def probe_check(rows, base, q, old, r, certified):
    b, a, h, z, left, right, steps = base
    # The best allowed prefix and the expectation from the marginal price.
    x, y = b, a
    relaxed = F(z)
    for c, v, i in steps:
        if x+c > q:
            relaxed = y - (q-x)*v/c
            break
        x, y = x+c, y-v
    assert z <= relaxed <= certified <= y
    assert r["prefix"] == y and r["continuous"] == str(relaxed)
    assert r["prefix_exact"] is (y == certified)
    assert r["mixed_gap"] is (relaxed < certified)
    a0, a1 = sums(rows, 0), sums(rows, (1 << len(rows))-1)
    assert a0 == old["absmax"] and a1 == old["clipped"] and min(a0[0], a1[0]) >= h
    queries = (b-1, b, q, h, a0[0], a1[0])
    det = (None, a, certified, z, z, z)
    mean = (None, a, relaxed, z, z, z)
    def fmt(x):
        return None if x is None else str(x)
    assert old["probes"] == [[str(budget), fmt(u)] + ([fmt(d)] if old["completed"] else [])
                             for budget, u, d in zip(queries, mean, det)]


def allowance_check(data, r, m):
    full = data["results"]
    old, tile = full["row"], full["tiled"]
    exhaustive = (2 << tile["blocks"])-1 if tile["blocks"] <= 16 else 0
    assert tile["control_expanded"] == exhaustive and old["control_expanded"] == 0
    assert tile["start_work"] == WORK and tile["start_slots"] == SLOTS
    assert WORK-tile["expanded"]-exhaustive == old["start_work"]
    spent = tile["expanded"] + exhaustive + old["expanded"]
    assert full["expanded"] == r["original"] == spent
    if not old["completed"]:
        stop = old["refusal"]
        assert spent + 2*stop["before"] > WORK
        assert 2*sum(stop["sizes"][:-1]) == old["expanded"] == stop["expanded"]
        assert stop["sizes"][-1] == stop["before"]
    out = len(tile["expected"]) + len(tile["deterministic"])
    assert tile["output_points"] == out and old["start_slots"] == SLOTS-out-64
    assert old["reserve"] == old["conflicts"]+65
    fixed = out + 128 + old["reserve"]
    cap = min(12_001, (WORK-spent)//4, (SLOTS-fixed)//4)
    assert 1 <= r["nodes"] <= cap == m["cap"] == r["cap"]
    assert r["charge"] == m["reserved"] == 4*r["nodes"]
    assert 0 <= r["headroom"] == WORK-spent-r["charge"]
    assert fixed+r["charge"] <= fixed+4*cap <= SLOTS
    return fixed+r["charge"]


def rounded(x):
    return "%d.%06d" % divmod(round(x*1_000_000), 1_000_000)


def example():
    rows = [[(3, 0), (0, 2)], [(4, 0), (0, 3)]]
    assert [sums(rows, j) for j in range(4)] == [[0, 7], [2, 4], [3, 3], [5, 0]]
    proof = dict(tree=[[2, 1], 0, -2], checks=6, peak=1)
    assert certificate([(2, 3, 0), (3, 4, 1)], 3, 4, proof,
                       dict(checks=4, leaves=2)) == (4, 0, 1)


def check(i, table_log, log, r, sources, capture, text):
    path = f"projection-{i:03d}.json.gz"
    assert table_log["file"] == path
    packed = (TABLES/path).read_bytes()
    assert len(packed) == table_log["compressed_bytes"] and digest(packed) == table_log["sha256"]
    raw = gzip.decompress(packed)
    assert len(raw) == table_log["source_bytes"]
    data = json.loads(raw)
    assert data["run"]["capture"] == capture
    receipt = (PROOFS/f"midpoint-{i:03d}.json").read_bytes()
    assert digest(receipt) == log["sha256"] == r["proof_sha256"]
    assert len(receipt) == log["bytes"] == r["bytes"]
    m = json.loads(receipt)
    assert m["table"] == table_log["sha256"] and m["sources"] == sources
    assert data["pos"] == m["pos"] == r["pos"] == i
    assert data["layer"] == r["layer"] and data["name"] == r["projection"]
    rows = data["costs"]["rows"]
    unit = data["costs"]["gcd"] * F(2)**data["costs"]["unit"]
    assert unit > 0 and str(unit) == r["tick"]
    old = data["results"]["row"]
    base = endpoints(rows, old)
    b, a, h, z, left, right, steps = base
    q = F(b+h, 2)
    assert str(q) == m["budget"] == r["second_budget"]
    assert (b == h) == (i in (0, 1, 2))
    p, result = m["proof"], m["check"]
    mask = int(p["candidate"], 16)
    assert format(mask, "x") == p["candidate"] and not ((mask ^ left) & ~(left ^ right))
    used, value = sums(rows, mask)
    assert b <= used <= q and used == result["second"] == r["valid_from"]
    assert value == r["first"] == r["first_bound"] == result["first"] == result["lower"]
    assert result["status"] == "exact" and r["max_regret"] == 0
    assert r["nodes"] == len(p["tree"]) and r["peak_heap"] == p["peak"]
    assert r["leaves"] == result["leaves"] and r["bounds_checked"] == result["checks"]
    assert r["steps_checked"] == p["checks"]
    need, bad, zero = certificate(steps, int(q)-b, a-value, p, result)
    end = None if need is None else b+need
    assert end == r["before"] == result["before_tick"] and (end is None or q < end)
    assert (end is None) == (b == h)
    probe_check(rows, base, q, old, r, value)
    assert old["completed"] is (i not in NEW)
    assert m["comparison"] == r["status"] == ("match" if old["completed"] else "new")
    slots = allowance_check(data, r, m)
    timing = {k: (log if k in ("save", "wall") else m)[k+"_s"] for k in STAGES}
    assert timing == r["timing"] and all(isfinite(t) and t >= 0 for t in timing.values())
    assert timing["wall"] >= sum(timing[k] for k in STAGES[:-1])
    assert m["first"] == 0 and r["setup"] == (m["process_setup_s"] if i == 0 else 0)
    assert r["peak_kib"] == log["peak_kib"] > 0
    if i in NEW:
        assert not r["prefix_exact"] and r["mixed_gap"]
        name = data["name"].split("_")[0].capitalize()
        display = rounded(unit*q)
        assert (f"| {i} | {r['layer']} | {name} | {display} | {rounded(unit*value)} | "
                f"{r['nodes']} | {r['headroom']} |") in text
        assert (F(display) >= unit*end) == (i in (158, 165))
        assert F(display) >= used*unit
        print(f"{i}: [{float(unit*(q-used)):.9g} left, {float(unit*(end-q)):.9g} right) "
              f"cap {r['cap']}, nodes {r['nodes']}, visits left {r['headroom']}")
    return slots, bad, zero, m["process_setup_s"]


def aggregate(rows, totals):
    assert totals["n"] == len(rows)
    assert totals["results"] == dict(Counter(r["status"] for r in rows))
    for key in ("nodes", "charge", "steps_checked", "bounds_checked", "prefix_exact", "mixed_gap", "bytes"):
        assert totals[key] == sum(r[key] for r in rows)
    assert totals["unsupported"] == sum(r["first"] < r["prefix"] for r in rows)
    assert totals["median_nodes"] == median(r["nodes"] for r in rows)
    for k, item, f in [("max_heap", "peak_heap", max), ("max_nodes", "nodes", max),
                       ("min_headroom", "headroom", min), ("peak_kib", "peak_kib", max)]:
        assert totals[k] == f(r[item] for r in rows)
    assert totals["setup_s"] == sum(r["setup"] for r in rows)
    assert totals["stage_s"] == {k: sum(r["timing"][k] for r in rows) for k in STAGES}


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    example()
    pins = {}
    for line in (REV/"inputs.sha256").read_text().splitlines():
        h, file = line.split()
        assert digest(Path(file).read_bytes()) == h
        pins[Path(file).name] = h
    sources = {k: pins[k] for k in ("measure_tree.py", "price_tree.py", "budget.py",
                                    "frontier.py", "night_guard.py", "one_cpu.sh")}
    report = json.loads(Path("reports/midpoint.json").read_text())
    text = Path("reports/midpoint.md").read_text()
    tables = index([TABLES/f"quant0{k}.out" for k in (1, 2, 3)])
    logs = index([PROOFS/"tree01.out"])
    rows = report["rows"]
    assert len(rows) == 168
    records = [check(i, tables[i], logs[i], r, sources, pins["capture.json"], text)
               for i, r in enumerate(rows)]
    live, bad, zero, setups = zip(*records)
    assert len(set(setups)) == 1 and setups[0] > 0
    assert all(x["peak_kib"] <= y["peak_kib"] for x, y in pairwise(logs))
    aggregate(rows, report["all"])
    aggregate([rows[i] for i in NEW], report["capped"])
    t = report["all"]
    leaves = sum(r["leaves"] for r in rows)
    print("presets", 6*len(rows), "infeasible", len(rows), "midpoints", t["results"])
    print("prefix exact", t["prefix_exact"], "unsupported", t["unsupported"], "strict mean gap", t["mixed_gap"])
    print("nodes", t["nodes"], "leaves", leaves, "infeasible", sum(bad),
          "zero price", sum(zero), "positive price", leaves-sum(bad)-sum(zero))
    print("unbounded", [r["pos"] for r in rows if r["before"] is None])
    print("reserved", t["charge"], "max live reservation", max(live), "min spare visits", t["min_headroom"])
    print("switch checks", t["steps_checked"], t["bounds_checked"])
    print("receipt bytes", t["bytes"], "peak KiB", t["peak_kib"])
    print(f"setup {t['setup_s']:.6f}", " ".join(f"{k} {t['stage_s'][k]:.6f}" for k in STAGES))


if __name__ == "__main__":
    main()
