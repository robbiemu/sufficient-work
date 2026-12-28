"""Check archived switch cutoffs and paired witnesses from their numerical inputs."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement
from math import isqrt, lcm
from pathlib import Path
import gzip
import json


X = Path(__file__).resolve().parents[2]
INFO = X/"information"
I, J = range(64), range(4)
E, RHO = F(1, 1024), F(4, 5)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def combine(c, rows):
    return [dot(c, col) for col in zip(*rows, strict=True)]


def enclose(x, k=1 << 96):
    assert x >= 0
    a = F(isqrt(int(x*k*k)), k)
    b = a if a*a == x else a+F(1, k)
    assert a*a <= x <= b*b
    return a, b


def radius(a, b, upper=True):
    # The observation grids have variable absolute spacing.
    x = a*b
    bits = max(0, (x.denominator.bit_length()-x.numerator.bit_length()+1)//2)
    return E*enclose(x, 1 << (40+bits))[upper]


def contains(box, point):
    n, d, h = box
    u, v, w = point
    for i in I:
        assert abs(u[i]-n[i]) <= E*n[i]
        for j in J:
            assert (v[i][j]-d[i][j])**2 <= E*E*n[i]*h[j][j]
    for i in J:
        for j in J:
            assert (w[i][j]-h[i][j])**2 <= E*E*h[i][i]*h[j][j]


def numerical(panel, box):
    wire = (X/f"selection/qwen/final-{panel['idx']:02}.json.gz").read_bytes()
    assert sha256(wire).hexdigest() == panel["sha256"]
    data = json.loads(gzip.decompress(wire))
    assert data["idx"] == panel["idx"] and data["subject"] == panel["subject"]
    assert len(data["grams"]) == 52
    # Reconstruct each binary64 left fold, then work with integers.
    vals = []
    for components in zip(*data["grams"], strict=True):
        a = 0.
        for b in components:
            a += b
        vals.append(F(a))
    scale = max(x.denominator for x in vals)
    g = [[0]*68 for _ in range(68)]
    for (i, j), v in zip(combinations_with_replacement(range(68), 2), vals, strict=True):
        assert scale % v.denominator == 0
        g[i][j] = g[j][i] = int(v*scale)
    contains(box, ([F(g[i][i], scale) for i in I],
                   [[F(x, scale) for x in r[64:]] for r in g[:64]],
                   [[F(x, scale) for x in r[64:]] for r in g[64:]]))
    # Positive principal minors after merging exactly equal rows.
    ix = [i for i, row in enumerate(g) if g.index(row) == i]
    a = [[g[i][j] for j in ix] for i in ix]
    prev = 1
    for i, row in enumerate(a):
        assert row[i] > 0
        for j in range(i+1, len(ix)):
            for k in range(j, len(ix)):
                a[j][k], rem = divmod(a[j][k]*row[i]-row[j]*row[k], prev)
                assert rem == 0
        prev = row[i]
    return [r[:64] for r in g[:64]], scale


def project(point):
    n, d, h = point
    assert h == list(map(list, zip(*h, strict=True)))
    a = [h[j]+[r[j] for r in d] for j in J]
    for i in J:
        assert a[i][i] > 0
        a[i] = [v/a[i][i] for v in a[i]]
        for j in J:
            if j != i:
                a[j] = [x-a[j][i]*y for x, y in zip(a[j], a[i], strict=True)]
    fits = list(zip(*(r[4:] for r in a), strict=True))
    assert all(combine(fits[i], h) == d[i] for i in I)
    return fits, [enclose(n[i]-dot(d[i], fits[i])) for i in I]


def trials(c, f, w, h):
    p, q = combine(c, w), combine(f, w)
    x, y, z = dot(p, combine(p, h)), dot(q, combine(q, h)), dot(p, combine(q, h))
    yield F(1)
    if not (x or y or z):
        return
    unit = lcm(x.denominator, y.denominator, z.denominator)
    x, y, z = (int(t*unit) for t in (x, y, z))
    n = 1 << 30
    def slope(m):
        # Sign of <a p + b q, q/t^2 - p> for t = m/n.
        a, b = (5*n-4*m)*m, (5*m-4*n)*n
        return (a*z+b*y)*n*n-(a*x+b*z)*m*m
    step = n//32
    for lo in range(n//2, 2*n, step):
        hi = lo+step
        if n//2 < lo != n and slope(lo) == 0:
            yield F(lo, n)
        if slope(lo) > 0 > slope(hi):
            while hi-lo > 2:
                mid = (lo+hi)//2
                if slope(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            yield F(lo+1, n)


def support(box, fits):
    n, d, h = box
    k = 1 << (32+max([0]+[x.denominator.bit_length()-abs(x.numerator).bit_length()
                          for row in fits for x in row if x]))
    w = [[round(k*x) for x in row] for row in fits]
    err = [[radius(a, h[j][j]) for j in J] for a in n+[h[i][i] for i in J]]

    def cutoff(t, c, f):
        assert F(1, 2) < t < 2
        s = [((1-RHO*t)*c[i]+(1-RHO/t)*f[i])/4 for i in I]
        u = combine(s, w)
        v = list(map(abs, u))
        lo = abs(dot(u, combine(s, d)))-dot(v, combine(list(map(abs, s)), err[:64]))
        hi = dot(u, combine(u, h))+dot(v, combine(v, err[64:]))
        return F(0) if lo <= 0 or hi <= 0 else lo**2/(hi*(1-RHO**2))

    return lambda c, f: [(t, cutoff(t, c, f)) for t in trials(c, f, w, h)]


def shifted(box, fits, c, f, t):
    n, d, h = box
    s = [(1-RHO*t)*c[i]+(1-RHO/t)*f[i] for i in I]
    def sign(x):
        return int(x > 0)-int(x < 0)
    u = list(map(sign, combine(s, fits)))
    p = ([x*(1+E) for x in n],
         [[d[i][j]-sign(s[i])*u[j]*radius(n[i], h[j][j], False) for j in J] for i in I],
         [[h[i][j]+u[i]*u[j]*radius(h[i][i], h[j][j], False) for j in J] for i in J])
    contains(box, p)
    return p


def polygon(edges, target):
    # Add a closing edge. Each longest possible edge fits against all other minima.
    whole = edges+[enclose(target)]
    assert max(a+b for a, b in whole) <= sum(a for a, b in whole)


def verify_pair(box, projected, c, f, value, w):
    d = box[1]
    fits, radii = projected
    if w["corner"]:
        point = shifted(box, fits, c, f, F(w["corner"]))
        d = point[1]
        fits, radii = project(point)
    p, q = combine(c, fits), combine(f, fits)
    m, n = combine(c, d), combine(f, d)
    x, y, z = dot(p, m)/16, dot(q, n)/16, dot(p, n)/16
    assert 16*z == dot(q, m)
    r = value-x-y+2*z
    assert min(r, x, y) > 0
    left = [radii[i] for i in I if c[i] > f[i]]
    right = [radii[i] for i in I if c[i] < f[i]]
    same = [(abs(c[i])*a/4, abs(c[i])*b/4)
            for i, (a, b) in enumerate(radii) if c[i] == f[i]]
    polygon(same, 0)
    polygon(left+right, r)
    if w["mode"] == "line":
        t = F(w["alpha"])
        polygon(left, t*t*r)
        polygon(right, (t-1)**2*r)
    else:
        assert w["mode"] == "any"
    for key in ("center", "other"):
        h = F(w[key])
        if w["mode"] == "line":
            polygon(same, (h-(2*t-1)/4)**2*r)
        else:
            cost = abs(h)*enclose(r)[1]+sum(b for a, b in left+right)/4
            assert cost <= sum(a for a, b in same)
        xx, yy = x+(h+F(1, 2))**2*r, y+(h-F(1, 2))**2*r
        zz = (xx+yy-value)/2
        assert zz == z+(h*h-F(1, 4))*r and zz**2 <= xx*yy
        if key == "center":
            ceiling = F(w["bad_upper_millionths"], 10**6)
            assert 0 < ceiling < RHO and (zz < 0 or zz**2 < ceiling**2*xx*yy)
            adverse = zz
        else:
            floor = F(w["good_lower_millionths"], 10**6)
            assert zz > 0 and floor > RHO and zz**2 >= floor**2*xx*yy
    return adverse < 0


def check():
    menu = json.loads((INFO/"linear.json").read_bytes())["records"]
    archived = json.loads((X/"span/rays.json").read_bytes())
    screen = json.loads((INFO/"switch.json").read_bytes())
    proofs = json.loads((INFO/"switch-witness.json").read_bytes())["rows"]
    pairs = {(w["idx"], w["a"], w["b"]): w for w in proofs}
    assert len(proofs) == len(pairs) == 649
    assert screen["columns"] == ["one", "trial"] and screen["radii"] == ["0", str(E)]
    totals, modes = Counter(), Counter()
    stats = {(e, k): Counter() for e in (0, E) for k in (0, 1)}
    smallest = 1
    for idx, (p, bank, panel) in enumerate(zip(archived, menu, screen["panels"], strict=True)):
        assert idx == p["idx"] == bank["idx"] == panel["idx"]
        assert p["subject"] == bank["subject"] == panel["subject"]
        archive = {tuple(r) for path in p["paths"] for _, _, r in path}
        labels = {(a, b): label for a, b, label, _ in bank["archive"]["rows"]}
        assert archive == set(labels) == {(r["a"], r["b"]) for r in panel["rows"]}
        assert len(archive) == len(panel["rows"]) == len(bank["archive"]["rows"])
        h = [list(map(F, row)) for row in p["H"]["full"]]
        box = (list(map(F, p["n"]["full"])), [list(map(F, r)) for r in p["d"]["full"]],
               [[(h[i][j]+h[j][i])/2 for j in J] for i in J])
        gram, scale = numerical(panel, box)
        if "variable" in labels.values():
            projected = project(box)
            proposals = support(box, projected[0])
        for r in panel["rows"]:
            a, b, status = r["a"], r["b"], r["status"]
            assert all(0 < m < 2**64 and m.bit_count() == 16 for m in (a, b))
            assert status == labels[a, b]
            c, f = [[3 if m >> i & 1 else -1 for i in I] for m in (a, b)]
            u, v = combine(c, gram), combine(f, gram)
            xx, yy, zz = dot(c, u), dot(f, v), dot(c, v)
            assert min(xx, yy) > 0 and zz*zz <= xx*yy
            passed = zz >= 0 and 25*zz*zz >= 16*xx*yy
            assert passed == r["truth"]
            totals[status] += 1
            totals["pass"] += passed
            if status != "variable":
                assert status == ("constant_yes" if passed else "constant_no")
                continue
            changed = {i: (c[i]-f[i])//4 for i in I if c[i] != f[i]}
            count = len(changed)
            assert count == r["count"]
            value = F(sum(x*y*gram[i][j] for i, x in changed.items()
                          for j, y in changed.items()), scale)
            assert value == F(r["switch"]) == F(xx+yy-2*zz, 16*scale) > 0
            totals["switch_rows"] += count
            totals["precomputed"] += len(r["points"])
            points = [(F(t), F(bound)) for t, bound in r["points"]]
            assert points == proposals(c, f)
            assert len(r["admissions"]) == 2 and all(len(v) == 2 for v in r["admissions"])
            for (e, k), result in stats.items():
                options = points if k else points[:1]
                hits = [(j, t) for j, (t, bound) in enumerate(options, 1)
                        if value*(1+e) < bound]
                used, trial = hits[0] if hits else (len(options), None)
                assert r["admissions"][int(e > 0)][k] == dict(
                    answer=bool(hits), trial=str(trial) if hits else None, tests=used)
                result["tests"] += used
                if hits:
                    assert passed and 25*zz*zz > 16*xx*yy
                    smallest = min(smallest, F(zz*zz, xx*yy))
                    result["yes"] += 1
                    result["rows"] += count
                else:
                    result["unknown"] += 1
                    result["passed_unknown"] += passed
                    result["rows"] += 64
            if not r["admissions"][1][1]["answer"]:
                w = pairs.pop((idx, a, b))
                radius = r["admissions"][0][1]["answer"]
                assert w["extra"] == ("radius" if radius else "exact")
                modes[w["extra"], w["mode"]] += 1
                totals["negative_bad"] += verify_pair(box, projected, c, f, value*(1+E*radius), w)
                if w["corner"]:
                    print("corner", idx, a, b, w["extra"], "switch rows", count)
                if radius:
                    assert idx == 8 and count == 14
                    ratios = [bound/value for _, bound in points]
                    assert ratios[0] < 1 < ratios[1] < 1+E
                    print("cutoff ratios", [round(float(x), 10) for x in ratios])
    assert not pairs
    assert (F("0.85983863485")**2 <= smallest < F("0.85983863495")**2)
    print(dict(sorted(totals.items())))
    print("baseline direct", 64*sum(len(t["rows"]) for t in screen["panels"]),
          "after prior tests", 64*totals["variable"])
    for (e, k), result in stats.items():
        print(e, screen["columns"][k], dict(sorted(result.items())),
              "fallback rows", result["rows"]-totals["switch_rows"])
    print(dict(sorted(modes.items())))
    print("millionths", max(w["bad_upper_millionths"] for w in proofs),
          min(w["good_lower_millionths"] for w in proofs))


def boundary():
    # Test the submitted implementation separately from the independent replay.
    import sys
    sys.path.insert(0, str(INFO))
    import switch

    for e in (0, E):
        assert not switch.decide([(1, 1+e)], F(1), e)["answer"]
        assert switch.decide([(1, 1+e)], 1-F(1, 2**100), e)["answer"]
    a = (1 << 16)-1
    b = a ^ (3 << 15)
    for tiny in (0, F(1, 2**20)):
        d = [[tiny*int(i == j == 0) for j in J] for i in I]
        h = [[int(i == j) for j in J] for i in J]
        summary = switch.r.span.prepare(d, [1]*64, h, E)
        assert summary.feasible
        points = switch.thresholds(summary, a, b)
        assert points and all(cut == 0 for _, cut in points)
        assert not switch.decide(points, F(0), E)["answer"]
    print("boundary checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    check()
    boundary()
