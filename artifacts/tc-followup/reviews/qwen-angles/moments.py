"""Exact dyadic moments, independent projection and algebraic threshold tests."""
from decimal import Decimal, localcontext
from itertools import combinations
from math import copysign, fsum, isclose, sqrt


def near(x, y):
    assert isclose(x, y, rel_tol=2e-9, abs_tol=2e-11), (x, y)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def certify(g):
    """Return an integer Gram, denominator and equal-row partition."""
    scale = max(x.as_integer_ratio()[1] for row in g for x in row)
    m = [tuple(int(x*scale) for x in row) for row in g]
    assert list(zip(*m)) == m
    buckets = {}
    for i, row in enumerate(m):
        buckets.setdefault(row, []).append(i)
    ix = [c[0] for c in buckets.values()]
    a = [[m[i][j] << 48 for j in ix] for i in ix]
    # At each step take a lower bound for the next Schur complement.
    # Entrywise floor errs by <1, so subtracting r*I in size r suffices.
    for k in range(len(ix)):
        d = a[k][k]
        assert d > 0
        for i in range(k+1, len(ix)):
            for j in range(i, len(ix)):
                a[i][j] += (-a[k][i]*a[k][j])//d
            a[i][i] -= len(ix)-1-k
    return m, scale, list(buckets.values())


def angle(x, y, z):
    assert x > 0 and y > 0 and z*z <= x*y
    return copysign(sqrt((z*z)/(x*y)), z), z >= 0 and 25*z*z >= 16*x*y


def vector(mask):
    assert 0 < mask < 2**64 and mask.bit_count() == 16
    return [4*((mask >> i) & 1)-1 for i in range(64)]


def moments(g):
    cache = {}

    def get(mask, centered):
        if (mask, centered) not in cache:
            c = vector(mask)
            if not centered:
                c = [x+1 for x in c]
            v = [dot(row[:64], c) for row in g[:64]]
            cache[mask, centered] = c, v, dot(c, v)
        return cache[mask, centered]

    def evaluate(a, b, centered=True):
        c, _, x = get(a, centered)
        _, v, y = get(b, centered)
        return x, y, dot(c, v)
    return evaluate


def determinant(h):
    if not h:
        return 1
    return sum((-1)**j*x*determinant([r[:j]+r[j+1:] for r in h[1:]])
               for j, x in enumerate(h[0]))


def adjugate(h):
    return [[(-1)**(i+j)*determinant([r[:i]+r[i+1:] for r in h[:j]+h[j+1:]])
             for j in range(len(h))] for i in range(len(h))]


def project(m, scale, groups, test):
    q = [next(i for i in c if i >= 64) for c in groups if max(c) >= 64]
    classes = [c for c in groups if max(c) < 64]
    h = [[m[i][j] for j in q] for i in q]
    d, adj = determinant(h), adjugate(h)
    assert d > 0
    dots = [[m[i][j] for j in q] for i in range(64)]
    coords = [[dot(row, v) for row in adj] for v in dots]
    p = [[dot(u, v) for u in coords] for v in dots]
    w = [[d*m[i][j]-p[i][j] for j in range(64)] for i in range(64)]
    r = [w[i][i] for i in range(64)]
    active = [i for i in range(64) if r[i] > 0]
    assert sorted(i for c in classes for i in c) == active
    assert all(not any(w[i]) for i in range(64) if i not in active)

    def stats(indices):
        products = [copysign(sqrt(w[i][j]**2/(r[i]*r[j])), w[i][j])
                    for i, j in combinations(indices, 2)]
        return fsum(x*x for x in products)/len(products), fsum(products)/len(products)

    a, b = stats(active)
    near(test["squared"], a)
    near(test["signed"], b)
    near(test["hidden_share"], sum(r)/(d*sum(m[i][i] for i in range(64))))
    if len(groups) < 68:
        assert (test["n_query"], test["n_hidden"], test["n_active"]) == (
            len(q), len(classes), len(active))
        if len(classes) > 1:
            aa, bb = stats([c[0] for c in classes])
            near(test["distinct_squared"], aa)
            near(test["distinct_signed"], bb)
    return moments(p), r, scale*d, classes, (a, b)


def nonnegative(a, b, r):
    """Sign of a + b sqrt(r) without taking any square roots."""
    if a >= 0:
        return b >= 0 or a*a >= b*b*r
    return b > 0 and b*b*r >= a*a


def predict(a, b, projected, classes, saved):
    """Residual model using class sums and a rank-two Frobenius expansion."""
    visible, r2, scale, _, _ = projected
    c, f = vector(a), vector(b)
    terms = [(sum(c[i] for i in g), sum(f[i] for i in g), r2[g[0]]) for g in classes]
    s = [u*u*r for u, v, r in terms]
    t = [v*v*r for u, v, r in terms]
    w = [u*v*r for u, v, r in terms]
    A, B, C = sum(s), sum(t), sum(w)
    x, y, z = visible(a, b)
    X, Y, Z = x+A, y+B, z+C
    approx, positive = angle(X, Y, Z)
    near(approx, saved["approx"])
    assert positive == (saved["approx"] >= .8)
    assert saved["overlap"] == (a & b).bit_count()
    R = X*Y
    # Multiply V and mu^2 by 25XY. Each is then an integer plus an
    # integer times sqrt(R). Remove self-pairs from the squared norm.
    AA, BB = A*A-dot(s, s), B*B-dot(t, t)
    AC, BC = A*C-dot(s, w), B*C-dot(t, w)
    D = dot(w, w)
    va = 2*(25*R*(2*A*B+2*C*C-4*D)
            +16*(Y*Y*AA+X*X*BB+2*R*(C*C-D)))
    vb = -160*(Y*AC+X*BC)
    ma, mb = 100*R*Z*Z+64*R*R, -160*R*Z
    assert nonnegative(va, vb, R)
    strict = Z > 0 and 25*Z*Z > 16*R
    with localcontext() as ctx:
        ctx.prec = 60
        root = Decimal(R).sqrt()
        unit = 16*scale
        mu = (2*Z-8*root/5)/unit
        var = (va+vb*root)/(25*R*unit*unit)
        near(sqrt(Y/X), saved["lambda0"])
        near(float(mu), saved["margin"])
        near(float(var), saved["variance1"])
        risks = {}
        for d in (64, 1024):
            bound = float(var/(var+d*mu*mu)) if strict else 1.
            release = strict and nonnegative(d*ma-19*va, d*mb-19*vb, R)
            near(bound, saved["risks"][str(d)])
            assert release == (saved["risks"][str(d)] <= .05)
            risks[d] = (release, bound)
    return approx, positive, risks
