"""Check the archived pair labels with exact scalar and 4 by 4 calculations."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, floor, isqrt, sqrt
from pathlib import Path
import gzip
import json
import sys

SPAN = Path(__file__).resolve().parents[2] / "span"
sys.path.insert(0, str(SPAN))
import robust_pairs as archived  # Replay and signed corner proposals only.

R, J = range(64), range(4)
E, RHO, K = F(1, 1024), F(4, 5), F(9, 25)


def pairs(panel):
    tables = panel["tables"]
    assert len(tables) == 2 and len(panel["paths"]) == 4
    for mode, table in zip(("head", "full"), tables, strict=True):
        values = [[F(x / sqrt(n)) for x in d] for d, n in
                  zip(panel["d"][mode], panel["n"][mode], strict=True)]
        scale = max(x.denominator for row in values for x in row)
        assert table == [[scale * x for x in row] for row in values]
        assert len(table) == 64 and all(len(row) == 4 for row in table)
    found = set()
    for j, path in enumerate(panel["paths"]):
        runs = [(F(t), after, tuple(m)) for t, after, m in path]
        assert runs[0][:2] == (0, False)
        for k, (t, after, pair) in enumerate(runs):
            u, right = runs[k+1][:2] if k+1 < len(runs) else (F(1), True)
            assert (t, after) < (u, right) <= (1, True)
            assert k == 0 or pair != runs[k-1][2]
            for mask, table in zip(pair, tables, strict=True):
                assert 0 <= mask < 2**64 and mask.bit_count() == 16
                for x, side in ((t, int(after)), (u, 0 if right else -1)):
                    # Evaluate the exact endpoint, or the indicated one-sided limit.
                    def score(i):
                        start = sum(table[i])
                        slope = 4*table[i][j] - start
                        return start*x.denominator + slope*x.numerator, side*slope, -i
                    winners = sorted(R, key=score, reverse=True)[:16]
                    assert sum(1 << i for i in winners) == mask
            found.add(pair)
    return found


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def mul(a, x):
    return [dot(r, x) for r in a]


def fold(c, d):
    return [dot(c, col) for col in zip(*d, strict=True)]


def minor(a, i, j):
    return [row[:j]+row[j+1:] for row in a[:i]+a[i+1:]]


def det(a):
    return sum((-1)**j * x * det(minor(a, 0, j)) for j, x in enumerate(a[0])) if a else 1


def inverse(h):
    assert h == [list(r) for r in zip(*h, strict=True)]
    # Keep the first copy of a duplicated query on panel 14.
    ix = [i for i in J if h.index(h[i]) == i]
    a = [[h[i][j] for j in ix] for i in ix]
    for k in range(1, len(a)+1):
        assert det([row[:k] for row in a[:k]]) > 0
    den = det(a)
    inv = [[F(0)]*4 for _ in J]
    for p, i in enumerate(ix):
        for q, j in enumerate(ix):
            inv[i][j] = (-1)**(p+q)*det(minor(a, q, p))/den
    assert [mul(h, mul(inv, r)) for r in h] == h
    return inv


def roots(x):
    assert x >= 0
    k = 1 << 96
    lo = F(isqrt(floor(x*k*k)), k)
    hi = lo + F(1, k)
    assert lo*lo <= x < hi*hi
    return lo, hi


def projection(point):
    n, d, h = point
    inv = inverse(h)
    fit = [mul(inv, row) for row in d]
    assert [mul(h, w) for w in fit] == d
    return fit, [n[i] - dot(fit[i], d[i]) for i in R]


def feasible(center, point):
    n, d, h = center
    nn, dd, hh = point
    for i in R:
        assert abs(nn[i] - n[i]) <= E*n[i]
        for j in J:
            assert (dd[i][j] - d[i][j])**2 <= E**2*n[i]*h[j][j]
    for j in J:
        for k in J:
            assert (hh[j][k] - h[j][k])**2 <= E**2*h[j][j]*h[k][k]
    w, residual = projection(point)
    return dd, w, [roots(x) for x in residual]


def projected(data, c, f):
    d, w, _ = data
    x, y = fold(c, d), fold(f, d)
    p, q = fold(c, w), fold(f, w)
    assert dot(x, q) == dot(y, p)
    return dot(x, p), dot(y, q), dot(x, q)


def failure(data, c, f, shift):
    x, y, z = projected(data, c, f)
    assert min(x, y) > 0
    lengths = data[2]
    common = [i for i in R if c[i] == f[i]]
    changed = [i for i in R if c[i] != f[i]]
    # Close a polygon with one additional segment of length |shift|.
    lower = [abs(c[i])*lengths[i][0] for i in common] + [abs(shift)]
    upper = [abs(c[i])*lengths[i][1] for i in common] + [abs(shift)]
    assert 2*max(upper) <= sum(lower)
    a, b = [[shift + sign*sum(abs(v[i])*lengths[i][j] for i in changed)
             for j in (0, 1)] for sign, v in ((1, c), (-1, f))]
    def square(v):
        return min(s*s for s in v) if v[0]*v[1] > 0 else F(0)
    top = max(z+i*j for i in a for j in b)
    assert top != 0
    numerator = max(F(0), top)
    ratio = numerator**2 / ((x+square(a))*(y+square(b)))
    assert ratio < RHO**2
    return ratio


def nominal_corner(data, c, f):
    # A lower bound using the projected sum and the exact orthogonal split.
    x, y, z = projected(data, c, f)
    cost = K * sum(abs(c[i]-f[i])*data[2][i][1] for i in R)**2
    lo, hi = F(1, 2), F(2)
    for _ in range(64):
        t = (lo+hi)/2
        a = 2-RHO*(t+1/t)
        if 2*z - RHO*(t*x+y/t) > cost/a:
            return
        if y/t**2 - x + cost*(1/t**2 - 1)/a**2 > 0:
            lo = t
        else:
            hi = t
    raise AssertionError("no independent nominal certificate for corner")


def quadratic(h, x):
    return dot(x, mul(h, x))


def absolute(x):
    return list(map(abs, x))


class Bounds:
    """Use separate dyadic grids for fits, roots and reciprocal weights."""
    def __init__(self, center):
        n, d, h = center
        self.n, self.d, self.h = center
        fit, self.residual = projection(center)
        self.w = [[F(round(v*2**48), 2**48) for v in row] for row in fit]
        self.err = [[E*roots(ni*h[j][j])[1] for j in J] for ni in n]
        self.rad = [[E*roots(h[i][i]*h[j][j])[1] for j in J] for i in J]
        self.raw = [roots((1+E)*ni)[1] for ni in n]
        self.sq = [n[i]-2*dot(d[i], v)+quadratic(h, v) for i, v in enumerate(self.w)]
        self.lengths = [roots(self.sq[i]+E*n[i]+2*dot(absolute(v), self.err[i])
                              +quadratic(self.rad, absolute(v)))[1] for i, v in enumerate(self.w)]

    def span(self, c, f):
        b = [c[i]+f[i] for i in R]
        z = [c[i]-f[i] for i in R]
        v, u = fold(b, self.d), fold(absolute(b), self.err)
        directions = [[int(i == j) for i in J] for j in J] + [fold(b, self.w)]
        def lower(a):
            den = quadratic(self.h, a)+quadratic(self.rad, absolute(a))
            num = max(0, abs(dot(v, a))-dot(u, absolute(a)))
            return num**2/den if den > 0 else 0
        t = fold(z, self.w)
        adjust = (2*dot(t, fold(z, self.d))+2*dot(absolute(t), fold(absolute(z), self.err))
                  -quadratic(self.h, t)+quadratic(self.rad, absolute(t)))
        upper = min(dot(absolute(z), self.raw)**2, dot(absolute(z), self.lengths)**2+adjust)
        assert upper >= 0
        return max(map(lower, directions)) > 9*upper

    def support(self, c, f, lam):
        assert F(1, 2) < lam < 2
        s = [(1-RHO*lam)*c[i]+(1-RHO/lam)*f[i] for i in R]
        z = [c[i]-f[i] for i in R]
        u, t = fold(s, self.w), fold(z, self.w)
        switch = [i for i in R if z[i]]
        length = {i: max(roots(self.residual[i])[1], F(1, 2**48)) for i in switch}
        total = sum(abs(z[i])*length[i] for i in switch)
        mu = [F(0)]*64
        for i in switch:
            mu[i] = F(ceil(2**48*total*abs(z[i])/length[i]), 2**48)
        assert sum(z[i]**2/mu[i] for i in switch) <= 1
        # First evaluate the affine functional at the center.
        base = (2*dot(u, fold(s, self.d))-quadratic(self.h, u)
                -K*(dot(mu, self.sq)+2*dot(t, fold(z, self.d))-quadratic(self.h, t)))
        # Then price the 330 symmetric observations once each.
        cost = K*E*dot(mu, self.n)
        for i in R:
            for j in J:
                v = s[i]*u[j]+K*(mu[i]*self.w[i][j]-z[i]*t[j])
                cost += 2*abs(v)*self.err[i][j]
        for j in J:
            for k in range(j+1):
                v = -u[j]*u[k]+K*(t[j]*t[k]-sum(
                    mu[i]*self.w[i][j]*self.w[i][k] for i in switch))
                cost += (1 if j == k else 2)*abs(v)*self.rad[j][k]
        assert base > cost >= 0
        return (base-cost)/base


def check():
    counts, nominal = Counter(), Counter()
    worst, weakest = {}, {}
    digest = sha256()
    seconds = 0
    panels = json.loads((SPAN/"rays.json").read_bytes())
    assert len(panels) == 26
    for j, rec in enumerate(panels):
        receipt = json.loads(gzip.decompress((SPAN/f"regions/box-{j:02}.json.gz").read_bytes()))
        assert j == rec["idx"] == receipt["idx"] and rec["subject"] == receipt["subject"]
        seconds += receipt["seconds"]
        rows = receipt["rows"]
        domain = pairs(rec)
        assert set(rows) == {f"{a}-{b}" for a, b in domain}
        counts["runs"] += sum(map(len, rec["paths"]))
        # The production replay only receives the masks, paths and full observations.
        request = dict(paths=rec["paths"], **{k: {"full": rec[k]["full"]} for k in ("n", "d", "H")})
        assert rows == json.loads(json.dumps(archived.solve(request), allow_nan=False))
        n = list(map(F, rec["n"]["full"]))
        d = [list(map(F, row)) for row in rec["d"]["full"]]
        g = [list(map(F, row)) for row in rec["H"]["full"]]
        h = [[(g[p][q]+g[q][p])/2 for q in J] for p in J]
        center = n, d, h
        bounds = Bounds(center)
        if j == 14:
            assert n[2] == h[2][2] == d[2][2]
            assert d[2][0] - h[2][0] == F(1, 2**40)
            assert min(bounds.residual) < 0 and h[0] == h[1]
            lift = ([ni*(1+E) for ni in n], [[x*(1-E) for x in row] for row in d],
                    [[h[p][q]*(1+E*(p == q)) for q in J] for p in J])
            data = feasible(center, lift)
        else:
            data = feasible(center, center)
        for a, b in sorted(domain):
            item = rows[f"{a}-{b}"]
            assert item["masks"] == [a, b]
            c, f = [[4*((mask >> i) & 1) - 1 for i in R] for mask in (a, b)]
            span = bounds.span(c, f)
            assert span is item["span"]
            trial = item["trial"]
            label = item.get("kind", item["status"])
            key = (j, a, b)
            digest.update(f"{j} {a} {b} {label}\n".encode())
            counts[label] += 1
            if label == "pass":
                assert span or trial
                counts["span"] += span
                counts["both"] += bool(trial) and span
                counts["equal"] += a == b
                if trial:
                    gap = bounds.support(c, f, F(trial))
                    group = "both" if span else "support only"
                    weakest[group] = min(weakest.get(group, (2,)), (gap, *key))
                    counts["support"] += 1
            else:
                assert not span and trial is None and item["status"] == "adverse"
                assert label in ("original", "lift", "corner") and a != b
                assert (label == "lift") == (j == 14)
                point = data
                if label == "corner":
                    nominal_corner(data, c, f)
                    # The receipt omits the signed point. Recover it as an untrusted proposal.
                    m = archived.safe.Gram(d, n, h, E)
                    candidate = archived.adverse_corner(m, [i for i in R if c[i] > 0],
                                                         [i for i in R if f[i] > 0])
                    change = list(candidate.n), list(map(list, candidate.d)), list(map(list, candidate.g))
                    point = feasible(center, change)
                    assert all(candidate.n[i] == (1+E)*n[i] for i in R)
                    assert any(0 < (candidate.d[i][k]-d[i][k])**2 < E**2*n[i]*h[k][k]
                               for i in R for k in J)
                ratio = failure(point, c, f, 4*F(item["shift"]))
                counts["clipped"] += ratio == 0
                assert (ratio == 0) == (item["display"] == 0)
                assert abs(sqrt(float(ratio)) - item["display"]) < 1e-12
                worst[label] = max(worst.get(label, (-1,)), (ratio, *key))
            expected = "unsupported" if j == 14 else "adverse" if label == "original" else "guaranteed"
            assert item["nominal"] == expected
            nominal[expected] += 1
    assert counts["pass"] == 793 and counts["span"] == 789 and counts["support"] == 781
    assert (counts["original"], counts["lift"], counts["corner"]) == (1232, 5, 10)
    assert sum(nominal.values()) == 2040
    print("matching rows", sum(nominal.values()), "panels", len(panels), "rays", 4*len(panels),
          "archived seconds", round(seconds, 6))
    for group in (counts, nominal):
        print(" ".join(f"{k} {group[k]}" for k in sorted(group)))
    for k, (v, j, a, b) in sorted(weakest.items()):
        print(k, "minimum fractional slack rounded down", float(int(10**9*v)/10**9), j, a, b)
    for k, (v, j, a, b) in sorted(worst.items()):
        upper = isqrt(floor(10**18*v))+1
        assert v < F(upper, 10**9)**2 < RHO**2
        print(k, "all cosines below", f"{upper/10**9:.9f}", "largest bound", j, a, b)
    print("labels", digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
