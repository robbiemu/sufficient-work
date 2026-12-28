"""Independent check from the repository root. Uses only Python 3.11 libraries."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from math import fsum, isclose, isfinite, isqrt, sqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertions")

ROOT = Path("artifacts/tc-overnight")
K, RHO, EPS, Q = 16, F(4, 5), F(1, 1024), 2**40
MODES = ("head", "full")
RADII = (F(0),) + tuple(F(1, 4**j) for j in range(6, -1, -1))
METHODS = ("same", "separate", "shared", "either")
count = Counter()
ties, repeated, centered = [], [], []


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load(rel):
    return json.loads((ROOT / rel).read_bytes())


def verify_inputs():
    lines = Path(__file__).with_name("inputs.sha256").read_text().splitlines()
    for row in lines:
        expected, path = row.split("  ", 1)
        assert digest(Path(path)) == expected, path
    print("Verified input files", len(lines))


def order(seq):
    return sorted(range(len(seq)), key=lambda i: (-seq[i], i))


def endpoints(panel, rec, mode, ray):
    # The quadratic along the path has positive endpoint coefficients.
    # Its mixed Bernstein coefficient must exceed minus their geometric mean.
    g = [[F(x) for x in row] for row in rec["query_grams"][mode]["four"]]
    assert len(g) == 4 and all(len(row) == 4 for row in g)
    start, end = sum(map(sum, g)) / 16, g[ray][ray]
    mixed = (sum(g[ray]) + sum(r[ray] for r in g)) / 8
    assert min(start, end) > 0 and (mixed >= 0 or mixed**2 < start * end)
    assert len(panel[mode]["rows"]) == len(rec["dots"][mode]) == 64
    out = []
    for (n, _, _), dots in zip(panel[mode]["rows"], rec["dots"][mode], strict=True):
        assert len(dots) == 5 and n > 0 and isfinite(n)
        q = [F(d / sqrt(n)) for d in dots[1:]]
        out.append((sum(q) / 4, q[ray]))
    return out


def sweep(tables, k=K):
    """Update ranks by simultaneous pair reversals, with ID priority at equality."""
    swaps = defaultdict(list)
    coordinates = {F(0), F(1)}
    ranks = []
    for mode, table in enumerate(tables):
        pos = [0] * len(table)
        for i, j in combinations(range(len(table)), 2):
            d0, d1 = (a - b for a, b in zip(table[i], table[j], strict=True))
            pos[i if d0 < 0 else j] += 1
            if d0 == d1 or d0 * d1 > 0:
                continue
            t = d0 / (d0 - d1)
            coordinates.add(t)
            if d0 < 0:
                swaps[t, False].append((mode, i, j))
            if d1 < 0:
                swaps[t, True].append((mode, j, i))
        ranks.append(pos)
    path = []
    for t, after in sorted({(x, False) for x in coordinates} | set(swaps)):
        for mode, winner, loser in swaps[t, after]:
            ranks[mode][winner] -= 1
            ranks[mode][loser] += 1
        pair = tuple(frozenset(i for i, rank in enumerate(pos) if rank < k) for pos in ranks)
        assert all(len(s) == k for s in pair)
        if not path or path[-1][2] != pair:
            path.append((t, after, pair))
    for pos, table in zip(ranks, tables, strict=True):
        assert order([b for a, b in table]) == sorted(range(len(pos)), key=pos.__getitem__)
    return path, 2 * len(coordinates) - 1


def root(x, high=False):
    # Round sqrt(n*d) / d, checking both defining inequalities.
    n, d = x.numerator, x.denominator
    m = isqrt(n * d * Q**2) // d
    assert m*m*d <= n * Q**2 < (m + 1)**2 * d
    return F(m + int(high and m*m*d < n * Q**2), Q)


def moments(gram, i, j):
    def center(h, l):
        return F(gram[h][l]) + F(gram[0][0]) - F(gram[h][0]) - F(gram[0][l])
    return center(i, i), center(j, j), (center(i, j) + center(j, i)) / 2


def anchor(rec):
    assert rec["order"][0] == "pool" and rec["order"][4:6] == ["four_head", "four_full"]
    x, y, z = moments(rec["gram"], 4, 5)
    xl, yl = x * (1 - EPS), y * (1 - EPS)
    xu, yu = x * (1 + EPS), y * (1 + EPS)
    dz = EPS * (x + y) / 2
    assert min(xl, yl) > 0 and max(abs(z) - dz, 0)**2 <= xu * yu
    a, b = root(xl), root(yl)
    measured = rec["metrics"]["four_head"]["centered"]
    assert a > 0 and b > 0 and measured is not None
    assert isclose(measured, float(z)/sqrt(float(x*y)), abs_tol=1e-10)
    assert (z >= 0 and z*z >= RHO*RHO*x*y) == (F(measured) >= RHO)
    cosine = max(F(0), z - dz) / root(xu * yu, True)
    scales = {}
    for t in {F(1), root(x / y)}:
        if t > 0:
            plus = root(max(F(0), xl + yl*t*t + 2*t*(z-dz)))
            minus = root(xu + yu*t*t - 2*t*(z-dz), True)
            if plus > 3*minus:
                scales[t] = (plus, minus)
    return (a, root(xu, True)), (b, root(yu, True)), cosine, scales


def separate(x, y, cos):
    if cos < RHO or max(x, y) >= 1:
        return False
    a, b = 1-x*x, 1-y*y
    left = cos * (root(a*b) - x*y)
    right = RHO + root(1-cos*cos, True) * (x*root(b, True) + y*root(a, True))
    return left >= right


def shared(edits, scales):
    for t, (plus, minus) in scales.items():
        lower = plus - sum(abs(h + t*f)*r for h, f, r in edits)
        upper = minus + sum(abs(h - t*f)*r for h, f, r in edits)
        if lower > 0 and lower >= 3*upper:
            return True
    return False


@cache
def coefficient(left, sign):
    # Evaluate at the unnormalized integer price weights used by this screen.
    u, v = 256-left, left
    num = u + sign*RHO*v
    h2 = num**2 + (1-RHO**2)*v**2
    return min(F(1), num / root(h2, num < 0))


def price(a, b, cos, p, q, common, opposite):
    if cos < RHO or p+common+opposite >= a[0] or q+common+opposite >= b[0]:
        count["early_rejections"] += 1
        return False, 0
    need = (4*cos + 3*root(1-cos*cos, True))/5

    def upper(index, single, bounds):
        z = single + common*coefficient(index, -1) + opposite*coefficient(index, 1)
        return min(F(1), z / bounds[z < 0])

    def visit(lo, hi):
        x, y = upper(lo, p, a), upper(256-hi, q, b)
        assert -1 <= x <= 1 and -1 <= y <= 1
        if x+y <= 0 or root((1-x*x)*(1-y*y)) >= need + x*y:
            return True, 1
        if hi-lo == 1 or common+opposite == 0:
            return False, 1
        mid = (lo+hi)//2
        ok, work = visit(lo, mid)
        if not ok:
            return False, work+1
        good, extra = visit(mid, hi)
        return good, work+extra+1

    return visit(0, 256)


def check_pair(base, pair, obs, radii):
    a, b, cos, scales = obs
    edits = []
    for i, r in enumerate(radii):
        h, f = ((i in new)-(i in old) for old, new in zip(base, pair, strict=True))
        if h or f:
            edits.append((h, f, r))
    x = sum((abs(h)*r for h, f, r in edits), F(0)) / a[0]
    y = sum((abs(f)*r for h, f, r in edits), F(0)) / b[0]
    sep, both = separate(x, y, cos), shared(edits, scales)
    cert = dict(same=not edits and cos >= RHO, separate=sep, shared=both, either=sep or both)
    count["shared_only"] += both and not sep
    count["separate_only"] += sep and not both
    if not cert["either"]:
        costs = defaultdict(F)
        for h, f, r in edits:
            costs["p" if not f else "q" if not h else "c" if h == f else "d"] += r
        good, work = price(a, b, cos, *(costs[j] for j in "pqcd"))
        cert["angle"] = good
        cert["work"] = work
        if good:
            count["saved_with_common"] += bool(costs["c"])
            count["saved_with_opposite"] += bool(costs["d"])
            count["saved_with_both_changed"] += bool(x and y)
    else:
        cert.update(angle=True, work=0)
    return cert


def endpoint(panel, rec, pair, base, cert):
    assert rec["order"][1:3] == ["one_head", "one_full"]
    for j, mode in enumerate(MODES):
        n = rec["query_grams"][mode]["one"][0][0]
        values = [v[0]/sqrt(row[0]*n) for row, v in
                  zip(panel[mode]["rows"], rec["dots"][mode], strict=True)]
        ids = order(values)
        assert ids == panel[mode]["order"] == rec["choices"]["order"]["one_"+mode]
        assert pair[j] == frozenset(ids[:K]) == frozenset(rec["choices"]["sets"]["one_"+mode])
    value = rec["metrics"]["one_head"]["centered"]
    assert value is not None and isclose(value, panel["direction"]["centered"], abs_tol=1e-10)
    for g in [panel["direction"]["gram"], rec["gram"]]:
        x, y, z = moments(g, 1, 2)
        assert min(x, y) > 0 and isclose(value, float(z) / sqrt(float(x*y)), abs_tol=1e-10)
        assert (z >= 0 and z*z >= RHO*RHO*x*y) == (F(value) >= RHO)
    old, final = cert["either"], cert["angle"]
    bad = F(value) < RHO
    count["measured_abstentions_above_gate"] += not final and not bad
    return (dict(approved=old, changed=pair != base, comparable=True, measured=value, wrong=old and bad),
            dict(old=old, final=final, changed=pair != base, measured=value, wrong=final and bad))


def trial(i, name, cost):
    p = ROOT / f"t/panels/final-{i:02}.json"
    f = ROOT / f"t/four/four-{i:02}.json"
    panel, rec = (json.loads(path.read_bytes()) for path in (p, f))
    assert i == panel["idx"] == rec["idx"] == cost["idx"]
    assert panel["stage"] == "final" and name == panel["subject"] == rec["subject"] == cost["name"]
    assert digest(p) == rec["canonical"] == cost["canonical"] and digest(f) == cost["digest"]
    assert cost["primary_dependency"] == panel["wall_s"] + panel["chunks"]["carried_s"]
    assert cost["seconds"]["combined"] == rec["wall_s"] + rec["journal"]["carried_s"]
    assert cost["seconds"]["reread_factors"] == 2*rec["candidate_factor_bytes"]
    assert cost["setup_key"] == [rec["run"][key] for key in ("first", "through", "setup_s")]
    assert [q["gradient"]["count"] for q in rec["queries"]] == [1, 4]
    obs = anchor(rec)
    radii = [root((1+EPS)*F(r[0]), True) / K for r in panel["full"]["rows"]]
    probes, cells = 0, []
    end = []
    for ray in range(4):
        tables = [endpoints(panel, rec, m, ray) for m in MODES]
        path, n = sweep(tables)
        probes += n
        for mode, table in zip(MODES, tables, strict=True):
            ids = order([x for x, y in table])
            assert ids == rec["choices"]["order"]["four_"+mode]
            assert sorted(ids[:K]) == rec["choices"]["sets"]["four_"+mode]
        assert path[0][0:2] == (0, False)
        cells.extend((t, after, ray, pair) for t, after, pair in path)
        end.append(path[-1][2])
        for (t, side, pair), (u, right, following) in zip(path, path[1:]):
            if t != u or not 0 < t < 1:
                continue
            assert not side and right
            for idx, table in enumerate(tables):
                values = [(1-t)*x + t*y for x, y in table]
                ids = order(values)
                assert pair[idx] == frozenset(ids[:K])
                if pair[idx] != following[idx]:
                    ties.append((i, ray, MODES[idx], values.count(values[ids[K-1]])))
    cells.sort()
    base = cells[0][3]
    assert all(row[3] == base for row in cells[:4])
    answers = {pair: check_pair(base, pair, obs, radii) for pair in dict.fromkeys(z[3] for z in cells)}
    repeated.extend((i, j) for j in range(1, 4) if end[j] == end[0])
    if end[0] == base:
        centered.append(i)
    assert answers[base]["same"] == (F(rec["metrics"]["four_head"]["centered"]) >= RHO)
    count["approved_moved"] += sum(pair != base and a["angle"] for pair, a in answers.items())
    count["unmeasured_moved_approvals"] += sum(
        answer["angle"] and pair not in (base, end[0]) for pair, answer in answers.items())

    def failure(key):
        return next(([j, str(t), side] for t, side, j, pair in cells if not answers[pair][key]), None)

    first = {method: failure(method) for method in METHODS}
    later = failure("angle")
    if first["either"] != later:
        print("First failure changed", i, first["either"], "to", later)
    grid, extended = {}, {}
    for r in RADII:
        seen = {pair for t, after, j, pair in cells if (t, after) <= (r, False)}
        verdict = {key: all(answers[pair][key] for pair in seen) for key in (*METHODS, "angle")}
        extended[str(r)] = [verdict["either"], verdict.pop("angle")]
        grid[str(r)] = dict(n=len(seen), **verdict)
    ep, ep2 = endpoint(panel, rec, end[0], base, answers[end[0]])
    original = dict(pos=i, subject=name, distinct=len(answers), ranked=probes, intervals=len(cells),
                    first=first, grid=grid, source=digest(f), valid=True, endpoint=ep,
                    moving_approved=sum(pair != base and a["either"] for pair, a in answers.items()))
    extra = dict(pos=i, subject=name, first=later, grid=extended, endpoint=ep2,
                 additional=sum(not x["either"] for x in answers.values()),
                 price_checks=sum(x["work"] for x in answers.values()),
                 saved=sum(x["angle"] and not x["either"] for x in answers.values()))
    return original, extra


def fixtures():
    # Both sides choose a different ID from the actual three-way equality.
    t = F(1, 2)
    lines = [(F(0), F(0)), (F(1), F(-1)), (F(-1), F(1))]
    path, n = sweep([lines], 1)
    assert path == [(0, False, ({1},)), (t, False, ({0},)), (t, True, ({2},))] and n == 5
    assert sweep([[(F(0), F(0)), (F(0), F(1))]], 1)[0][1][:2] == (0, True)
    assert sweep([[(F(0), F(0)), (F(1), F(0))]], 1)[0][1][:2] == (1, False)
    for r in [F(1, 3), F(17, 50)]:
        assert ((1-r*r)/(1+r*r) >= RHO) == (r == F(1, 3))
    print("Synthetic cutoff tie, both endpoint ties and exact opposite-edit threshold checked")


def compare_sources(d, e):
    """Optional cross-check with the implementations supplied by the caller."""
    paths = pairs = 0
    for i in range(26):
        p = d.read(d.file("final", i))
        r = d.read(d.HERE4 / f"four-{i:02}.json")
        keys = {m: d.inspect_rows(p, r, d.ALL, m) for m in d.MODES}
        seen = set()
        data, lengths = d.features(p, r)
        a = e.bounds(data, r)
        obs = anchor(r)
        radii = [root((1+EPS)*F(row[0]), True)/K for row in p["full"]["rows"]]
        assert lengths == radii and a == (*obs[0], *obs[1], obs[2])
        for j in range(4):
            path, n = sweep([endpoints(p, r, m, j) for m in MODES])
            assert (path, n) == d.cells(keys, j)
            paths += 1
            base = path[0][2]
            for _, _, pair in path:
                if pair in seen:
                    continue
                seen.add(pair)
                got = check_pair(base, pair, obs, radii)
                old = d.certify(data, base, pair, lengths)
                assert old == {k: got[k] for k in METHODS}
                detail = (True, 0) if old["either"] else e.passes(a, *e.edits(base, pair, lengths))
                assert detail == (got["angle"], got["work"])
        pairs += len(seen)
    assert (paths, pairs) == (104, 2040)
    # Triple equality at the last admitted row, plus a zero-output boundary.
    keys = {0: (0,)*4, 1: (-1, 1, 2, 2), 2: (1, -1, -2, -2)}
    keys.update({i: (10,)*4 for i in range(3, 18)})
    path, n = d.cells({mode: keys for mode in d.MODES}, 0)
    assert [(t, side, min(pair[0])) for t, side, pair in path] == [
        (0, False, 1), (F(1, 2), False, 0), (F(1, 2), True, 2)]
    assert n == 5 and d.ok_at([0, "1/2", True], F(1, 2))
    assert not d.ok_at([0, "1/2", False], F(1, 2))
    for args in [(1, 1, 2), (1, 1, -2), (0, 1, 0)]:
        assert d.centers(*map(F, args)) is None
    assert not any(d.certify(None, (), (), ()).values())
    assert d.centers(F(1), F(1), F(0))[2] == 0
    data = d.centers(F(1), F(1), F(1), F(0))
    assert not d.shared(data, 0, 0, 1, 0)
    assert d.shared(data, 0, 0, F(9, 10), 0)
    assert d.shared(data, 0, 0, 0, F(1, 3))
    assert not d.shared(data, 0, 0, 0, F(17, 50))
    assert e.ratio_up(F(-1, 2), 1, 2) == F(-1, 4)
    assert e.passes((F(1),)*5, F(0), F(0), F(0), F(1, 3)) == (False, 34)
    print("Compared paths", paths, "distinct pairs", pairs, "and synthetic boundaries")


def main():
    verify_inputs()
    fixtures()
    names = load("plans/draws.json")["final"]
    original, extended, cost = [load(f"reports/{s}.json") for s in ("direction-transfer", "edit-angles", "four")]
    assert len(names) == len(set(names)) == len(cost["rows"]) == 26
    assert original["plan"] == digest(ROOT/"plans/direction-transfer.md")
    assert extended["plan"] == digest(ROOT/"plans/edit-angles.md")
    assert extended["initial"] == digest(ROOT/"reports/direction-transfer.json")
    rows, extra = [], []
    for i, name in enumerate(names):
        a, b = trial(i, name, cost["rows"][i])
        assert a == original["rows"][i], ("initial", i, a)
        assert b == extended["rows"][i], ("extended", i, b)
        rows.append(a)
        extra.append(b)
    assert len(original["rows"]) == len(extended["rows"]) == 26
    assert set(original["grid"]) == set(extended["grid"]) == set(map(str, RADII))
    for report, data in ((original, rows), (extended, extra)):
        totals = {k: sum(a[k] for a in data) for k in report["totals"]}
        assert totals == report["totals"]
        print("Reconstructed totals", totals)
    print("Radius  same  separate  shared  either  extended")
    for r in map(str, RADII):
        counts = {k: sum(a["grid"][r][k] for a in rows) for k in METHODS}
        gain = [i for i, a in enumerate(rows) if a["grid"][r]["either"] and not a["grid"][r]["same"]]
        later = [sum(b["grid"][r][j] for b in extra) for j in (0, 1)]
        assert original["grid"][r] == dict(counts, gain=gain) and extended["grid"][r] == later
        print(r, *counts.values(), later[1])
    ep = [a["endpoint"] for a in rows]
    approved = [e for e in ep if e["approved"]]
    expected = dict(comparable=26, changed=sum(e["changed"] for e in ep), approved=len(approved),
                    verified=len(approved), changed_verified=sum(e["changed"] for e in approved),
                    wrong=sum(e["wrong"] for e in approved))
    assert original["endpoints"] == expected
    final = [a["endpoint"] for a in extra if a["endpoint"]["final"]]
    expected2 = dict(approved=len(final), verified=len(final), wrong=sum(e["wrong"] for e in final),
                     changed=sum(e["changed"] for e in final))
    assert extended["endpoints"] == expected2
    print("First endpoints, initial", expected)
    print("First endpoints, extended", expected2)
    print("Smallest measured first-endpoint cosine", min(e["measured"] for e in ep))
    print("Isolated ties (subject, ray, binding mode, multiplicity)", ties)
    print("First endpoint repeated on other rays", repeated, "and at center", centered)
    print("Diagnostics", dict(sorted(count.items())))
    primary = fsum(x["primary_dependency"] for x in cost["rows"])
    four = fsum(x["seconds"]["combined"] for x in cost["rows"])
    setup = fsum(z[-1] for z in {tuple(x["setup_key"]) for x in cost["rows"]})
    reread = sum(x["seconds"]["reread_factors"] for x in cost["rows"])
    assert primary == cost["primary_dependency"] and four == cost["seconds"]["combined"]
    assert setup == cost["setup_s"] and reread == cost["seconds"]["reread_factors"]
    print(f"Existing receipts (s) primary dependency {primary:.3f}, supplementary {four:.3f}, supplementary setup {setup:.3f}")
    print("Existing supplementary factor rereads (bytes)", reread)
    print("Both reports agree on every reconstructed subject and aggregate")


if __name__ == "__main__":
    main()
