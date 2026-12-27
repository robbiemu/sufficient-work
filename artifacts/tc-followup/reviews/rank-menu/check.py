"""Audit the fixed menus using the small receipts and earlier review utilities."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import comb, isqrt, lcm
from pathlib import Path
from runpy import run_path
import gzip
import json

REV = Path(__file__).resolve().parents[1]
SPAN = REV.parent / "span"
R = run_path(str(REV / "robust-all/check.py"))
D = run_path(str(REV / "order-directions/check.py"))
dot, fold, quad = R["dot"], R["fold"], R["quadratic"]
I = range(64)
MIX = F(1, 2**20)


def coefficients(mask):
    assert 0 < mask < 2**64 and mask.bit_count() == 16
    return [3 if mask >> i & 1 else -1 for i in I]


def atom(a, b):
    if not b:
        return coefficients(a)
    return [((a >> i) & 1) - ((b >> i) & 1) for i in I]


def classes(ties):
    used = {i for g in ties for i in g}
    groups = ties + [[i] for i in I if i not in used]
    assert sorted(i for g in groups for i in g if i < 64) == list(I)
    return [g for g in groups if max(g) < 64]


def restrict(c, groups):
    return [sum(c[i] for i in g) for g in groups]


def menu(active, groups, saved):
    names = {u for a, b in active for u in ((a, 0), (b, 0), tuple(sorted((a, b))))}
    assert saved["free"] == len(groups)
    assert sorted(names) == list(map(tuple, saved["atoms"]))
    rows = [atom(*p) for p in saved["atoms"]]
    basis = saved["basis"]
    assert sorted(basis+list(map(int, saved["aliases"]))) == list(range(len(rows)))

    # Eliminate off-diagonal products directly over F_3. Each nonzero
    # residue is its own inverse. The common factor of two is a unit.
    pivots = {}
    for r in basis:
        w = restrict(rows[r], groups)
        v = [x*y % 3 for x, y in combinations(w, 2)]
        for j, a in enumerate(v):
            if a == 0:
                continue
            if j not in pivots:
                pivots[j] = [(i, x*a % 3) for i, x in enumerate(v) if x]
                break
            for i, x in pivots[j]:
                v[i] = (v[i]-a*x) % 3
    assert len(pivots) == len(basis)

    # Clear denominators and verify every entry of the full outer products.
    for k, expr in saved["aliases"].items():
        assert all(j in basis for j, _ in expr)
        relation = [(rows[j], F(t)) for j, t in expr] + [(rows[int(k)], F(-1))]
        scale = lcm(*(t.denominator for _, t in relation))
        terms = [(u, int(scale*t)) for u, t in relation]
        for i, j in combinations_with_replacement(I, 2):
            assert sum(t*u[i]*u[j] for u, t in terms) == 0
    return len(rows), len(pivots)


def unscale(point):
    n, d, h = point
    def restore(v):
        return [F(x, D["T"]**2) for x in v]
    return restore(n), list(map(restore, d)), list(map(restore, h))


def prepare(center, point, ties):
    n, d, h = point
    _, fit, roots = R["feasible"](center, point)
    squares = [n[i]-dot(d[i], fit[i]) for i in I]
    for i in I:
        if squares[i] == 0:
            roots[i] = F(0), F(0)
    for g in ties:
        assert len({tuple((d+h)[i]) for i in g}) == 1
        assert len({n[i] if i < 64 else h[i-64][i-64] for i in g}) == 1
        if max(g) >= 64:
            assert all(squares[i] == 0 for i in g if i < 64)
    groups = classes(ties)
    zero = [i for i in I if squares[i] == 0 and any(i in g for g in groups)]
    if zero:
        assert zero == [8] and not ties and point == center
    gain = MIX if zero else F(0)
    lifted = [x*(1+gain) for x in n]
    assert all(abs(x-y)*1024 <= x for x, y in zip(center[0], lifted))
    mass = [MIX*squares[g[0]]+gain*n[g[0]] for g in groups]
    assert min(mass) > 0
    return (d, fit, roots), groups, mass, lifted


def both(point, prepared, a, b, shift, saved, totals, mixture=None):
    data, groups, mass, lifted = prepared
    if mixture is not None:
        n, d, h = point
        assert dot(mixture, fold(mixture, h)) > 0
        order = D["ranking"](n, d, mixture)[0]
        assert D["mask"](order) == b and D["ranking"](lifted, d, mixture)[0] == order
    c, f = coefficients(a), coefficients(b)
    x, y, z = R["projected"](data, c, f)
    assert min(x, y) > 0
    for g in groups:
        assert len({(c[i], f[i]) for i in g}) == 1
    u, v = restrict(c, groups), restrict(f, groups)
    assert all(i*j for i, j in zip(u, v))
    assert len({F(i, j) for i, j in zip(u, v)}) >= 3
    intervals = [data[2][g[0]] for g in groups]
    t = 4*F(shift)
    edges = [(abs(t), abs(t))] + [(abs(i)*l, abs(i)*r)
             for (l, r), i, j in zip(intervals, u, v) if i == j]
    assert 2*max(r for l, r in edges) <= sum(l for l, r in edges)
    dx, dy, dz = [dot(mass, [i*j for i, j in zip(p, q)])
                  for p, q in ((u, u), (v, v), (u, v))]
    totals["lifted"] += lifted != point[0]
    totals["variable"] += 1
    totals[comb(len(groups), 2)] += 1
    totals["unmixed_min"] = min(saved, totals.get("unmixed_min", 10**6))
    for good in (False, True):
        signs = [(1 if max(i, j) > 0 else -1) if good else (i > j)-(i < j)
                 for i, j in zip(u, v)]

        def residual(w):
            terms = [(s*i*l, s*i*r) for s, i, (l, r) in zip(signs, w, intervals)]
            low, high = [(0 if good else t)+sum(map(op, terms)) for op in (min, max)]
            least = 0 if low <= 0 <= high else min(low**2, high**2)
            return (low, high), max(low**2, high**2) if good else least

        left, xx = residual(u)
        right, yy = residual(v)
        zz = (min if good else max)(p*q for p in left for q in right)
        for mix, scale in ((0, 1), (MIX, 1-MIX)):
            X = x+scale*xx+(dx if mix else 0)
            Y = y+scale*yy+(dy if mix else 0)
            Z = z+scale*zz+(dz if mix else 0)
            ratio = max(0, Z)**2/(X*Y)
            floor = isqrt((10**12*ratio)//1)
            if good:
                assert ratio > F(16, 25)
                if mix:
                    totals["mixed_min"] = min(floor, totals.get("mixed_min", 10**6))
                else:
                    assert floor == saved
            else:
                assert ratio < F(16, 25)
                if mix:
                    totals["mixed_max"] = max(floor+1, totals["mixed_max"])


def negative(box, a, b, reported):
    def bounds(w):
        u = fold(w, box.w)
        p, q = list(map(abs, w)), list(map(abs, u))
        mid = 2*dot(u, fold(w, box.d))-quad(box.h, u)
        err = 2*dot(q, fold(p, box.err))+quad(box.rad, q)
        return mid-err, mid+err+dot(p, box.lengths)**2
    c, f = coefficients(a), coefficients(b)
    x, y = bounds(c)[0], bounds(f)[0]
    high = bounds([i+j for i, j in zip(c, f)])[1]
    low = bounds([i-j for i, j in zip(c, f)])[0]
    assert min(x, y, low) > 0
    def cap(z):
        return isqrt((10**12*max(0, z)**2)//(x*y))+1
    assert cap((high-x-y)/2) == reported < 800000
    alternate = cap((high-low)/4)
    assert alternate < 800000
    print("forced no", a, b, "millionths", reported, alternate)


def challenge(z, record, entries, ties, counts):
    i = z["idx"]
    box = D["Box"](z)
    center = unscale((box.n, box.d, box.h))
    n, d, h = center
    if i == 14:
        bounds = R["Bounds"](center)
    else:
        nominal = prepare(center, center, [])
    raw = (SPAN / f"regions/box-{i:02}.json.gz").read_bytes()
    bank = record["archive"]
    assert sha256(raw).hexdigest() == bank["box"]
    receipts = json.loads(gzip.decompress(raw))["rows"]
    pairs = {tuple(pair) for path in z["paths"] for _, _, pair in path}
    assert sorted(pairs) == sorted((a, b) for a, b, _, _ in bank["rows"])
    active = set()
    total = counts["archive"]
    for a, b, label, saved in bank["rows"]:
        proof = receipts[f"{a}-{b}"]
        if proof["status"] == "pass":
            assert label == "constant_yes" and saved is None
        elif i == 14:
            assert proof["kind"] == "lift" and label == "constant_no"
            negative(bounds, a, b, saved)
        else:
            assert label == "variable" and proof["status"] == "adverse"
            if proof["kind"] == "corner":
                # Untrusted proposal only. Check all 330 entries again.
                rp = R["archived"]
                trial = rp.adverse_corner(rp.safe.Gram(d, n, h, R["E"]), rp.ids(a), rp.ids(b))
                point = list(trial.n), list(map(list, trial.d)), list(map(list, trial.g))
                fixed = prepare(center, point, [])
            else:
                assert proof["kind"] == "original"
                point, fixed = center, nominal
            both(point, fixed, a, b, proof["shift"], saved, total)
            active.add((a, b))
        if label != "variable":
            total[label] += 1
    sizes = [menu(active, classes([]), bank["menu"])]
    for service, queries, groups in zip(("linked", "tied"), entries, ([], ties)):
        assert queries["identities"] == groups and len(queries["requests"]) == 5
        total = counts[service]
        active, rows = set(), []
        for k, req in enumerate(queries["requests"]):
            a = D["mask"](req["head"])
            total["multimask"] += len(req["results"]) > 1
            total["ambiguous"] += any(r["proof"] == "adverse" for r in req["results"])
            for row in req["results"]:
                b = row["full"]
                if row["proof"] == "span":
                    box.certifies(a, b)
                    total["constant_yes"] += 1
                    continue
                assert row["proof"] == "adverse"
                p = req["p"]
                point = unscale(box.point(row["source"], p, b))
                fixed = prepare(center, point, groups)
                value = row["companion_millionths"]
                both(point, fixed, a, b, row["shift"], value, total, p)
                rows.append([k, a, b, value])
                active.add((a, b))
        assert rows == record[service]["rows"]
        sizes.append(menu(active, classes(groups), record[service]["menu"]))
    return sizes


def main():
    data = json.loads((REV.parent / "information/linear.json").read_bytes())
    rays, ids, orders = [json.loads((SPAN / name).read_bytes())
                         for name in ("rays.json", "qwen-classes.json", "order-range.json")]
    changed = {row["idx"]: row for row in orders["adjusted"]}
    assert len(rays) == 26 and set(changed) == {11, 14}
    counts = {name: Counter() for name in ("archive", "linked", "tied")}
    sizes = []
    for i, (z, row, rep, base) in enumerate(zip(rays, data["records"], ids,
                                                 orders["unrestricted"], strict=True)):
        assert i == z["idx"] == row["idx"] == rep["idx"] == base["idx"]
        assert z["subject"] == row["subject"] == base["subject"]
        sizes.append(challenge(z, row, (base, changed.get(i, base)), rep["repeated"], counts))
    targets = [(2567, 2558, 230), (111, 104, 23), (111, 104, 23)]
    for (name, totals), panels, expected in zip(counts.items(), zip(*sizes), targets):
        atoms, ranks = zip(*panels)
        assert (sum(atoms), sum(ranks), max(ranks)) == expected
        print(name, "atoms rank maximum", *expected, "per panel", *ranks)
        print(name, "yes no variable", *[totals[k] for k in ("constant_yes", "constant_no", "variable")],
              "needing 2016 or 1891", totals[2016], totals[1891])
        print(name, "lifted", totals["lifted"], "millionths unmixed pass floor",
              totals["unmixed_min"], "mixed pass floor and fail ceiling",
              totals["mixed_min"], totals["mixed_max"])
        if name != "archive":
            print(name, "multiple masks", totals["multimask"], "ambiguous directions", totals["ambiguous"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
