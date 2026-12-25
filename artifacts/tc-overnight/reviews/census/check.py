"""Review the saved census from artifacts/tc-overnight with Python 3.11 -B.

Use (D1,D2) throughout. The saved points reverse these coordinates. The
production implementation is used only as a CLI under test. No row search
is resumed. Small oracles compare complete assignments by direct dominance.
"""
from collections import defaultdict
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import product
import json
from math import isclose
from pathlib import Path
from statistics import median
import subprocess
import sys


PINS = {
    "plans/shared.md": "6ad98b56c050bf09ee627ff8c312bd50e068097593f7e560dd89cb8720d16fae",
    "shared/census.py": "75182956a54df41e1be31a4404618f428c9743672ddb35597305f21eac9aa3de",
    "shared/budget.py": "ecc561cf145e24a57d043fb00bc20ec128a836b5ce40b2c6db0ad5890fb2860f",
    "reports/census.json": "8f96a5cf23d1d4a2e37960de324fa8ad6c5855e9839d32269db208a6ac43ae7e",
    "shared/tables/capture.json": "eab7b51094fc3a0fecc68effe415797b6403f3baccecd33e1ba89743cd508c2e",
    "shared/tables/quant01.out": "c2fa8f5febf7fe24b6ff73d4ad888692ddcb391dea087a48d7216f101e63dbe0",
    "shared/tables/quant02.out": "459cdd743a151fe5e75bfdc928341db67a4c23a1a1a9b2eb39a528616c23a911",
    "shared/tables/quant03.out": "6e5b8ae4519fffc26d30ab6b293266c427155049497793f65defe7241e773a17",
}
TABLES = Path("shared/tables")
FAMILIES = ["q_proj", "k_proj", "v_proj", "o_proj", "gate_proj", "up_proj", "down_proj"]
LAYERS = [0, 12, *range(1, 12), *range(13, 24)]


def add(pairs):
    a = b = 0
    for x, y in pairs:
        a += x
        b += y
    return a, b


def cost(groups, mask):
    assert 0 <= mask < 1 << len(groups)
    return add(pair[mask >> j & 1] for j, pair in enumerate(groups))


def crossed(pair):
    (a, b), (x, y) = pair
    return (a-x)*(b-y) < 0


def oracle(groups):
    fixed = add(min(g) for g in groups if not crossed(g))
    free = [g for g in groups if crossed(g)]
    assert len(free) <= 10
    all_costs = {add((fixed, *choices)) for choices in product(*free)}
    return sorted((a, b) for a, b in all_costs if not any(
        x <= a and y <= b and (x, y) != (a, b) for x, y in all_costs))


def interpolate(points, budget):
    """Interior two-point mixtures, including chords between non-neighbors."""
    for (a, b), (x, y) in product(points, repeat=2):
        if b < budget < y:
            yield a + F(budget-b, y-b)*(x-a)


def optimum(points, budget, mean=False):
    values = [a for a, b in points if b <= budget]
    if mean:
        values.extend(interpolate(points, budget))
    return min(values, default=None)


def dual(groups, trades, first, last, bound):
    """Check row means via the supporting line min(D1 + lambda D2)."""
    if bound < first[1]:
        return None
    if bound >= last[1]:
        return last[0]
    # Raise lambda from zero. A crossed choice flips exactly where its
    # two weighted costs agree. Stop when the two minimizers span bound.
    b = last[1]
    for slope, drop in sorted((F(a-x, y-v), abs(y-v)) for ((a, v), (x, y)) in trades):
        b -= drop
        if b <= bound:
            n, d = slope.numerator, slope.denominator
            score = sum(min(d*x+n*y for x, y in g) for g in groups)
            return F(score-n*bound, d)
    raise AssertionError("missing supporting line")


def check_cli(pos, groups, points, unit, preset, bound, policy):
    args = [sys.executable, "-B", "shared/budget.py", str(pos), preset, "--policy", policy]
    z = json.loads(subprocess.check_output(args))
    assert F(z["max_second"]) == unit*bound and F(z["units"]) == unit
    val = optimum(points, bound, policy.endswith("-mean"))
    if val is None:
        assert z["status"] == "infeasible"
    elif z["status"] == "unresolved":
        assert policy == "row"
        a, b = cost(groups, int(z["feasible_mask_hex"], 16))
        assert b <= bound and unit*a == F(z["feasible_first"])
        assert F(z["lower_first"]) == unit*optimum(points, bound, True) <= unit*val <= unit*a
    else:
        assert z["status"] == "optimal" and F(z["first_error"]) == unit*val
        probs, first, second = F(), F(), F()
        assert len(z["modes"]) in ([1, 2] if policy.endswith("-mean") else [1])
        for mode in z["modes"]:
            w = F(mode["probability"])
            a, b = cost(groups, int(mode["mask_hex"], 16))
            assert w > 0 and (unit*a, unit*b) == (F(mode["first"]), F(mode["second"]))
            probs += w
            first += w*a
            second += w*b
        assert probs == 1 and first == val and F(z["second_error"]) == unit*second <= unit*bound
    return [pos, policy, preset, z["status"]]


def policy(groups, z, i, kind, unit, stats):
    first = add(min(g, key=lambda p: (p[1], p[0])) for g in groups)
    last = add(min(g) for g in groups)
    assert list(first[::-1]) == z["first"] and list(last[::-1]) == z["last"]
    trades = [g for g in groups if crossed(g)]
    slopes = {F(a-x, y-b) for ((a, b), (x, y)) in trades}
    assert len(trades) == z["conflicts"] == len(slopes) == z["mixed_count"]-1
    assert len(groups) == z["blocks"]
    stats[kind+"_crossings"].append(len(trades))
    recipes = [add(g[k] for g in groups) for k in range(2)]
    assert [list(v[::-1]) for v in recipes] == [z["absmax"], z["clipped"]]
    middle = F(first[1]+last[1], 2)
    bounds = [first[1]-1, first[1], middle, last[1], recipes[0][1], recipes[1][1]]
    if kind == "tile" or (z["completed"] and len(trades) <= 5):
        points = oracle(groups)
        assert len(points) == z["count"]
        if kind == "tile":
            for a, b in points:
                chord = min(interpolate(points, b), default=None)
                assert chord != a, "collinear nonvertex is supported"
                if chord is not None and chord < a:
                    stats["unsupported"].append(i)
            assert sorted((a, b) for b, a, _ in z["deterministic"]) == points
            for key in ("deterministic", "expected"):
                for b, a, mask in z[key]:
                    assert cost(groups, int(mask, 16)) == (a, b)
                    if key == "expected":
                        assert (a, b) in points and a == optimum(points, b, True)
            assert len(points) - stats["unsupported"].count(i) == z["mixed_count"]
        else:
            stats["small_rows"].append(i)
        for bound, probe in zip(bounds, z["probes"], strict=True):
            assert F(probe[0]) == bound
            for j in (1, 2):
                value = optimum(points, bound, j == 1)
                assert probe[j] == (str(value) if value is not None else None)
        if kind == "tile" and i in (9, 11):
            for key in ("tile", "tile-mean"):
                stats["queries"].append(check_cli(i, groups, points, unit, "middle", middle, key))
            if i == 11:
                # One unsupported point and one exact cost tick to its left.
                u = sorted(points, key=lambda p: p[1])[1][1]
                assert optimum(points, u-1) > optimum(points, u) > optimum(points, u, True)
                for b in (u-1, u):
                    stats["queries"].append(check_cli(i, groups, points, unit, str(b*unit), b, "tile"))
                stats["queries"].append(check_cli(i, groups, points, unit, "below", bounds[0], "tile"))
        if kind == "row" and i == 37:
            for key in ("row", "row-mean"):
                stats["queries"].append(check_cli(i, groups, points, unit, "middle", middle, key))
    if not z["completed"]:
        return
    if kind == "row":
        for bound, probe in zip(bounds, z["probes"], strict=True):
            assert F(probe[0]) == bound
            value = dual(groups, trades, first, last, bound)
            assert probe[1] == (str(value) if value is not None else None)
    for j, name in enumerate(("absmax", "clipped")):
        a, b = recipes[j]
        best = min(x for x, y in recipes if y <= b)
        # For every completed row table, these two probes are at the D1 floor.
        ans = optimum(points, b) if kind == "tile" else last[0]
        assert kind == "tile" or last[1] <= b
        assert F(z["probes"][j+4][2]) == ans and 0 < ans <= best <= a
        stats[kind+"_"+name].append((i, 1-F(ans, a), 1-F(ans, best), best < a, b < last[1]))


def one(meta, report, stats):
    i = meta["pos"]
    assert meta["file"] == f"projection-{i:03}.json.gz"
    raw = (TABLES/meta["file"]).read_bytes()
    assert len(raw) == meta["compressed_bytes"] and sha256(raw).hexdigest() == meta["sha256"]
    data = gzip.decompress(raw)
    assert len(data) == meta["source_bytes"]
    rec = json.loads(data)
    assert (rec["pos"], rec["layer"], rec["name"]) == (i, LAYERS[i//7], FAMILIES[i%7])
    assert rec["run"]["capture"] == PINS["shared/tables/capture.json"]
    rows = rec["costs"]["rows"]
    unit = F(2)**rec["costs"]["unit"]*rec["costs"]["gcd"]
    assert str(unit) == report["projections"][i]["unit"]
    groups = [[add(p[j] for p in rows[k:k+64]) for j in range(2)] for k in range(0, len(rows), 64)]
    r = rec["results"]
    t, w = r["tiled"], r["row"]
    assert t["completed"] and t["width"] == 64 and w["width"] == 1
    small = len(groups) <= 16
    n = 2**len(groups) if small else 0
    assert t.get("assignments", 0) == n and t["control_expanded"] == max(0, 2*n-1)
    assert w["start_work"] == 50_000_000-t["expanded"]-t["control_expanded"]
    assert w["start_slots"] == 1_000_000-t["output_points"]-64
    assert r["expanded"] == 50_000_000-w["start_work"]+w["expanded"] <= 50_000_000
    stats["small"].append(small)
    stats["assignments"].append(n)
    stats["control"].append(t["control_expanded"])
    stats["expanded"].append(r["expanded"])
    if not w["completed"]:
        f = w["refusal"]
        assert w["expanded"] == 2*sum(f["sizes"][:-1]) and f["before"] == f["sizes"][-1]
        proposed = r["expanded"]+2*f["before"]
        assert proposed > 50_000_000
        assert 3*f["before"] == f["worst_resident"] <= w["start_slots"]-w["reserve"]
        assert "count" not in w and all(len(p) == 2 for p in w["probes"])
        stats["work_stops"].append([i, r["expanded"], proposed])
    policy(groups, t, i, "tile", unit, stats)
    policy(rows, w, i, "row", unit, stats)
    for key, pol in (("tiled", t), ("row", w)):
        items = {k: pol.get(k, 0.) for k in report["summary"][key]["times"]}
        assert min(items.values()) >= 0 and sum(items.values())-items["total_s"] <= items["total_s"]+1e-6
        stats[key+"_clocks"].append(items)
        if key == "tiled" and small:
            stats["small_clocks"].append(items)
    parts = rec["costs"]["timing"]
    assert min(parts.values()) >= 0 and sum(parts.values()) <= rec["cost_s"]+1e-6
    assert t["total_s"]+w["total_s"] <= r["total_s"]
    assert rec["read_s"]+rec["cost_s"]+r["total_s"] <= rec["before_output_s"]+1e-6
    assert abs(rec["before_output_s"]+meta["save_verify_s"]-meta["wall_s"]) < 1e-4
    stats["times"].append(dict(**parts, read_s=rec["read_s"], cost_s=rec["cost_s"],
        solver_s=r["total_s"], save_verify_s=meta["save_verify_s"], wall_s=meta["wall_s"]))
    stats["setup"].append((rec["run"]["first"], rec["run"]["setup_s"]))
    stats["peak"].append(rec["peak_kib"])


def describe(values):
    return dict(n=len(values), strict_fixed=sum(a > 0 for _, a, *_ in values),
                median_fixed=float(median(a for _, a, *_ in values)),
                strict_best_uniform=sum(b > 0 for _, _, b, *_ in values),
                median_best_uniform=float(median(b for _, _, b, *_ in values)),
                alternate_uniform_better=sum(z[3] for z in values),
                first_floor_excluded=[z[0] for z in values if z[4]])


def check():
    for src, expected in PINS.items():
        assert sha256(Path(src).read_bytes()).hexdigest() == expected, src
    report = json.loads(Path("reports/census.json").read_bytes())
    receipts = [json.loads(line) for j in (1, 2, 3)
                for line in (TABLES/f"quant{j:02}.out").read_text().splitlines()]
    assert [v["pos"] for v in receipts] == list(range(168))
    assert sum(v["compressed_bytes"] for v in receipts) == report["compressed_bytes"]
    stats = defaultdict(list)
    for meta in receipts:
        one(meta, report, stats)
    for group, totals in (("times", report["times"]), ("small_clocks", report["small_times"]),
                          *((p+"_clocks", report["summary"][p]["times"]) for p in ("tiled", "row"))):
        for k, v in totals.items():
            assert isclose(sum(t[k] for t in stats[group]), v, abs_tol=1e-9)
    assert sorted(set(stats["setup"])) == list(zip([0, 14, 91], report["setups"], strict=True))
    assert max(stats["peak"]) == report["peak_kib"]
    assert sum(stats["small"]) == report["eligible_tiled"]["n"] == 120
    assert len(set(stats["unsupported"])) == report["summary"]["tiled"]["all"]["nonconvex"]
    out = {}
    for kind, key in (("tile", "tiled"), ("row", "row")):
        summary = report["summary"][key]["all"]
        count = stats[kind+"_crossings"]
        assert sum(n > 0 for n in count) == summary["conflicts"]
        result = dict(n=len(count), crossed_groups=sum(count), projections_with_conflict=summary["conflicts"])
        for name in ("absmax", "clipped"):
            d = describe(stats[kind+"_"+name])
            assert d["n"] == summary["solved"] and d["strict_fixed"] == summary["strict_"+name]
            assert isclose(d["median_fixed"], summary["gain_"+name]["median"], abs_tol=1e-15)
            result[name] = d
        out[kind] = result
    out["tile"].update(unsupported_points=len(stats["unsupported"]),
                       projections_with_unsupported=len(set(stats["unsupported"])))
    out["row"].update(small_exact=stats["small_rows"], work_stops=stats["work_stops"])
    return dict(**out, checked_queries=stats["queries"], precheck=sum(stats["small"]),
                control_assignments=sum(stats["assignments"]), control_expansions=sum(stats["control"]),
                charged_expansions=sum(stats["expanded"]), projection_wall_s=report["times"]["wall_s"],
                setup_s=sum(report["setups"]), capture_s=report["capture_s"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    print(json.dumps(check(), sort_keys=True, indent=2))

