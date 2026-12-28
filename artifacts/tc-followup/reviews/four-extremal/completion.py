"""Independent rational bounds for archived choices and completions."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

E = F(1, 1024)
GRID = 1 << 72


def floor_root(q):
    assert q >= 0
    return F(isqrt(q.numerator*GRID*GRID//q.denominator), GRID)


def upper(q):
    return floor_root(q)+F(1, GRID)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def apply(m, x):
    return [dot(row, x) for row in m]


def norm(m, x):
    return dot(x, apply(m, x))


def inverse(h):
    """Build the inverse by bordering consecutive principal blocks."""
    m = []
    for j in range(4):
        v = h[j][:j]
        r = apply(m, v)
        pivot = h[j][j]-dot(v, r)
        assert pivot > 0
        r.append(F(-1))
        m = [row+[0] for row in m]+[[0]*(j+1)]
        for u, row in zip(r, m):
            for i, w in enumerate(r):
                row[i] += u*w/pivot
    return m


def moments(rec):
    n = [F(x) for x in rec["n"]["full"]]
    d = [[F(x) for x in row] for row in rec["d"]["full"]]
    g = rec["H"]["full"]
    h = [[(F(x)+F(g[j][i]))/2 for j, x in enumerate(row)] for i, row in enumerate(g)]
    assert len(n) == len(d) == 64 and len(h) == 4
    return n, d, h


def box(n, d, h, nn, dd, hh, e=E):
    diag = n+[row[j] for j, row in enumerate(h)]
    assert min(diag) > 0
    gaps = [(v/u-1)**2 for u, v in zip(n, nn, strict=True)]
    for i, (x, y) in enumerate(zip(d+h, dd+hh, strict=True)):
        for j in range(max(0, i-64), 4):
            gaps.append((x[j]-y[j])**2/(diag[i]*diag[64+j]))
    assert len(gaps) == 330 and max(gaps) <= e*e
    return max(gaps)


def lift(h, e):
    return [[x*(1+e*(i == j)) for j, x in enumerate(row)] for i, row in enumerate(h)]


def coeff(mask):
    return [3 if mask >> i & 1 else -1 for i in range(64)]


def aggregate(c, d):
    return [dot(c, v) for v in zip(*d)]


def adversary(rec, e):
    n, d, h = moments(rec)
    nn = [(1+e)*x for x in n]
    dd = [[(1-e)*x for x in row] for row in d]
    hh = lift(h, e)
    box(n, d, h, nn, dd, hh, e)
    m = inverse(hh)
    r = [floor_root(x-norm(m, v)) for x, v in zip(nn, dd)]

    @lru_cache(maxsize=None)
    def check(pair, shift=0):
        # Coefficients and shift are scaled by four relative to the saved script.
        c, f = map(coeff, pair)
        common = [abs(a)*u for a, b, u in zip(c, f, r) if a == b]
        assert 2*max(common)+F(3, GRID) <= sum(common)
        assert 4*abs(shift) <= sum(common)
        offsets = [4*shift+sum((1 if a > b else -1)*w*u
                              for a, b, w, u in zip(c, f, v, r) if a != b)
                   for v in (c, f)]
        err = [F(sum(abs(w) for a, b, w in zip(c, f, v) if a != b), GRID) for v in (c, f)]
        lengths = [aggregate(v, dd) for v in (c, f)]
        x, y = [norm(m, s)+u*u-t*(2*abs(u)+t)
                for s, u, t in zip(lengths, offsets, err)]
        u, v = offsets
        a, b = err
        z = dot(lengths[0], apply(m, lengths[1]))+u*v+abs(u)*b+abs(v)*a+a*b
        assert min(x, y) > 0
        ratio = max(0, z)**2/(x*y)
        assert 25*ratio < 16
        return upper(ratio)
    return check


def independent_lower(rec, e):
    """Try free rational query directions and a box bound on the difference."""
    n, d, h = moments(rec)
    m = inverse(lift(h, e if rec["idx"] == 14 else 0))
    diag = [v[j] for j, v in enumerate(h)]
    errors = [[e*upper(x*y) for y in diag] for x in n+diag]
    ed, eh = errors[:64], errors[64:]
    fits = [[F(round(v*GRID), GRID) for v in apply(m, row)] for row in d]
    raw = [upper(u*(1+e)) for u in n]
    residual = []
    for u, v, w, err in zip(n, d, fits, ed):
        a = list(map(abs, w))
        residual.append(upper((1+e)*u-2*dot(w, v)+2*dot(a, err)+norm(h, w)+norm(eh, a)))

    @lru_cache(maxsize=None)
    def check(pair):
        c, f = map(coeff, pair)
        delta = [a-b for a, b in zip(c, f)]
        absd = list(map(abs, delta))
        t = aggregate(delta, fits)
        at = list(map(abs, t))
        diff = dot(absd, residual)**2+2*dot(t, aggregate(delta, d))-norm(h, t)
        diff += 2*dot(at, aggregate(absd, ed))+norm(eh, at)
        diff = min(diff, dot(absd, raw)**2)
        assert diff >= 0
        for lam in (F(1), F(21, 20)):
            a, b = 5-4*lam, 5-4/lam
            s = [a*x+b*y for x, y in zip(c, f)]
            u = aggregate(s, fits)
            au = list(map(abs, u))
            den = norm(h, u)+norm(eh, au)
            num = abs(dot(u, aggregate(s, d)))-dot(au, aggregate(list(map(abs, s)), ed))
            if den > 0 and num > 0 and num*num > 9*den*diff:
                return lam
        return None
    return check
