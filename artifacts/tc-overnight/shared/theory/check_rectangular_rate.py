"""Rational checks of the positive, freely allocated rectangular example."""
from fractions import Fraction as Q
from itertools import product


def matrix(*rows):
    return tuple(tuple(map(Q, row)) for row in rows)


def tr(m):
    return tuple(zip(*m))


def mul(a, b):
    assert len(a[0]) == len(b)
    return matrix(*([sum(x*y for x, y in zip(r, c)) for c in tr(b)] for r in a))


def scale(k, a):
    return matrix(*([k*x for x in r] for r in a))


def values(a):
    return [x for row in a for x in row]


def diff(a, b):
    assert len(a) == len(b) and len(a[0]) == len(b[0])
    return matrix(*([x-y for x, y in zip(r, s)] for r, s in zip(a, b)))


def norm2(a):
    return sum(x*x for x in values(a))


def peak(a):
    return max(map(abs, values(a)))


def inv(a):
    n = len(a)
    m = [list(row)+[Q(i == j) for j in range(n)] for i, row in enumerate(a)]
    for i in range(n):
        j = next(j for j in range(i, n) if m[j][i])
        m[i], m[j] = m[j], m[i]
        m[i] = [x/m[i][i] for x in m[i]]
        for j in range(n):
            if j != i:
                m[j] = [v-m[j][i]*u for u, v in zip(m[i], m[j])]
    s = matrix(*(row[n:] for row in m))
    assert mul(a, s) == tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
    return s


def col(v, j):
    return tuple((r[j],) for r in v)


def change(u, v, w, r):
    return (mul(u, r), mul(inv(r), v), mul(inv(r), w))


def check_row(triple, f, s, cap=None, positive=False):
    u, v, w = triple
    if positive:
        assert min(x for t in triple for x in values(t)) > 0
    if cap:
        assert max(map(peak, triple)) <= cap
    return norm2(diff(mul(u, v), f)), norm2(diff(mul(u, w), s))


def sym(x):
    return matrix((1, x), (x, 1))


def trials(p):
    delta = Q(1, 100)
    t = (3, 3, 20)
    c = (-1, 0, 1)
    n = matrix((1, 0, 1), (0, 1, 1))
    a = (1, 2)
    ab = matrix(a, (1, 3))
    g = matrix((Q(1, 8), Q(-1, 8)), (Q(7, 16), Q(9, 16)))
    assert inv(g) == matrix((Q(9, 2), 1), (Q(-7, 2), 1))
    firsts, seconds = set(), set()
    checks = 0
    for i, j in product(range(p), range(2)):
        lo = i == 0
        x = matrix((1, 1), (1, 2), (1, 3) if lo else (2+Q(i, p), 1))
        src = matrix(a, (0, 0)) if lo else ab
        w = matrix((3, 3, 20-2*delta), (0, 0, delta)) if lo else n
        f, s = mul(x, col(src, j)), mul(x, w)
        if lo:
            assert s == matrix(*[(3, 3, 20+delta*y) for y in c])
        assert check_row(change(x, src, w, inv(sym(Q(1, 10)))), mul(x, src), s,
                         positive=True) == (0, 0)
        firsts.add(f)
        seconds.add(s)
        upgraded = (x, src, w) if lo else (mul(x, ab), sym(0), mul(inv(ab), w))
        assert check_row(upgraded, mul(x, src), s) == (0, 0)
        for eps in (Q(1), Q(1, 20), Q(1, 10**8)):
            u = matrix(*[(1, eps*h) for h in (1, 2, 3)]) if lo else x
            w0 = matrix(w[0], (0, 0, delta/eps)) if lo else n
            step = change(u, col(ab, j), w0, inv(sym(eps/10)))
            assert check_row(step, f, s, positive=True) == (
                14*eps**2*(1+2*j)**2 if lo else 0, 0)
        u = matrix(*[(1, 0)]*3) if lo else x
        w0 = matrix(t, (0, 0, 0)) if lo else n
        assert check_row((u, col(ab, j), w0), f, s) == (0, 2*delta**2 if lo else 0)
        for cap, rho in product((16, 61, 10**5), (delta, delta/2, Q(1, 10**17))):
            lam, sig = rho/(cap**2-200), Q(7, 5)
            u = matrix(*[(1-lam*sig*y, lam*y) for y in c]) if lo else x
            w0 = matrix(t, (3*sig, 3*sig, 20*sig+rho/lam)) if lo else n
            err = check_row(change(u, col(ab, j), w0, scale(cap, g)), f, s, cap)
            assert err == ((2*lam**2*((1, 3)[j]-sig*a[j])**2, 2*(delta-rho)**2)
                           if lo else (0, 0))
            checks += 1
    assert len(firsts) == 2*p and len(seconds) == p
    splits = [(r, h, q) for r in range(1, 4*p+1) for h in range(1, 4*p//r+1)
              for q in range(1, 4*p//(r*h)+1)
              if r*h >= 2*p and q >= 2 and 2 <= h <= 2]
    assert splits == [(p, 2, 2)]
    # Exact products need r >= p. At h=1 both high types need different W.
    sizes = [(r*h*q, r, h, q) for r in range(p, 6*p+1) for h in range(1, 6*p//r+1)
             for q in range(2, 6*p//(r*h)+1) if r*h >= 2*p
             and not (h == 1 and q < 3) and not (h == 2 and q == 2)]
    assert min(sizes)[0] == 6*p and (6*p, p, 3, 2) in sizes
    print("p", p, "packed", 4*p, 6*p, "B*", 2*delta**2/p, "capped cases", checks)


if __name__ == "__main__":
    mats = [matrix((1, 1, 2), (1, 2, 3), (3, 3, 20)),
            matrix((2, 1, 1), (3, 1, 2), (5, 1, 1))]
    mats += [matrix((1, 1, 1), (1, 2, 1), (u, 1, 1)) for u in (2, 3)]
    bounds = [max(sum(map(abs, row)) for row in inv(m)) for m in mats]
    assert max(bounds)*3 < 40
    print("inverse norms", *bounds)
    for b in range(3, 9):
        trials(2**(b-2))
