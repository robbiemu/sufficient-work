"""Small exact transcript checks and independent direct decimal softmax comparisons."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from pathlib import Path
import sys

import numpy as np
import audit_tc_t2_adaptive as aa

if not __debug__:
    raise RuntimeError("enable assertions")
getcontext().prec = 130
lib = aa.dense.load_kernel(Path(sys.argv[1]))
table = aa.shifts(lib)


def rational(x):
    return tuple(F(float(z)) for z in x)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def add(a, b, k):
    return tuple(x + k*y for x, y in zip(a, b, strict=True))


def residual(x, columns):
    basis = []
    for a in [*columns, x]:
        for v in basis:
            a = add(a, v, -dot(a, v)/dot(v, v))
        if any(a):
            basis.append(a)
    return a


def decimal(x):
    return D(x.numerator)/D(x.denominator)


def exact_products(w, x):
    return tuple(dot(row, x) for row in w)


def transcript(w, v, e):
    # One later probe depends on the first reply. Last probe is redundant.
    directions = [*v, add(e[4], e[5], F(1, 3))]
    reply = exact_products(w, directions[-1])
    directions.append(add(e[6], e[7], reply[2] + F(2, 5)))
    directions.append(add(directions[-2], directions[-1], F(-3, 7)))
    return [(z, exact_products(w, z)) for z in directions]


def small_separation():
    e = np.eye(16, dtype=np.float32)
    w = np.zeros((3, 16), dtype=np.float32)
    w[2, 15] = 7/8
    v = e[:4]
    x = np.stack([e[0] + 2*e[4] + a*e[5] for a in (0., 1/8, -1/8)])
    y, t = np.zeros(3, int), np.zeros(4, int)
    cuts = np.full((4, 1), 5/8)
    step, _ = aa.movement(w, x, [0, 2])
    assert list(step) == [0, 10, 0]
    mv = aa.dense.masses(lib, "fp64", w, v, t, 7/8)
    rr, _, _, _ = aa.radii(lib, (w, x, y, v, t, cuts), step, 7/8, mv)
    assert rr[:, :, 0].tolist() == [[2, 0, 0, 0]]*3
    V, X, W = [list(map(rational, a)) for a in (v, x, w)]
    z = rational(e[4])
    assert not any(exact_products(W, z))
    for i, xx in enumerate(X):
        d = residual(xx, V)
        assert dot(d, d) == 4 + (F(1, 64) if i else 0)
        for a in (-F(5, 8), F(5, 8)):
            row = add(W[1], d, a/dot(d, d))
            assert dot(row, row) <= F(10, 32)**2
            assert all(dot(row, u) == 0 for u in V) and dot(row, xx) == a
            assert all(abs(dot(row, xj)) < 128 for xj in X)
            # exp(-5/8) <= 1/(1+5/8), exp(5/8) >= 1+5/8.
            assert 1/(1+abs(a)) < F(2, 3) < 1+abs(a)
        tail = residual(xx, [*V, z])
        assert dot(tail, tail) <= F(1, 64)
    assert any(residual(X[-1], [*V, X[1]]))
    assert 1 - F(7, 8)*F(1, 8) > F(2, 3)
    print("R=2 attained at equality. Paired example requires one product on this head, unrestricted rank two.")


def check():
    rng = np.random.default_rng(4187)
    e = np.eye(16, dtype=np.float32)
    w = np.zeros((14, 16), np.float32)
    w[13, 15] = 7/8
    w[2:13, 14] = (51 - 2*np.arange(11))/64
    w[:13, :8] = rng.integers(-1, 2, (13, 8))/64
    x = rng.integers(-4, 5, (4, 16)).astype(np.float32)
    x[:, 8] = [0, 32, 64, 256]
    x[0] = 0
    x[1:, :2] = [[4, -3], [-2, 2], [4, 0]]
    x[1:, 15] = [36, -36, 0]
    v = np.stack([e[0], e[1], e[2]+e[3], e[0]+e[1]])
    y, t = np.array([1, 0, 1, 1]), np.array([0, 1, 0, 0])
    cuts = np.tile([-.25, 0., .125], (len(v), 1))
    aa.dense.validate(w, x, y)
    aa.dense.validate(w, v, t)
    fixed = [0, 1, 13]
    step, _ = aa.movement(w, x, fixed)
    assert list(step[2:13]) == list(range(11))
    W, X, V, E = [list(map(rational, a)) for a in (w, x, v, e)]
    base = transcript(W, V, E)
    columns = [c for c, _ in base]
    for i, row in enumerate(W):
        s = F(int(step[i]), 32)
        if s:
            assert dot(row, row) <= (F(4, 5)-s)**2
            assert all(s**2 * dot(xx, xx) <= 96**2 for xx in X)
    assert all(abs(dot(row, xx)) <= 32 for row in W for xx in X+V)
    mv = aa.dense.masses(lib, "fp64", w, v, t, 7/8)
    raw = aa.raw(lib, 7/8, w, x, y)
    h, dh = aa.dense.features(x, v)
    radii, _, _, _ = aa.radii(lib, (w, x, y, v, t, cuts), step, 7/8, mv)
    # Direct signed alignment. Use an independent exponential for every
    # distinct scalar shift, compared to the two factorized mass kernels.
    exp = {i: (D(i)/32).exp() for i in range(-5120, 2561)}
    for r, mult in enumerate(table, 1):
        for s, entry in enumerate(mult, -10):
            assert abs(D(float(entry))/exp[(s-10)*r] - 1) < D(2)**-38
    comparisons = heads = found = 0
    for j, vv in enumerate(V):
        b = [decimal(a).exp() for a in exact_products(W, vv)]
        q = [a/sum(b) - int(k == t[j]) for k, a in enumerate(b)]
        for c, tau in enumerate(cuts[j]):
            boxes, bins = aa.shifted_boxes(table, step, *raw[:3], y, mv, j, t[j], h[:, j], dh[:, j], tau)
            for i, xx in enumerate(X):
                z = exact_products(W, xx)
                p = [decimal(a).exp() for a in z]
                coeff = [decimal(dot(xx, vv))*(a-q[y[i]]) for a in q]
                signs = [int(b)-10 for b in bins[i]]
                assert [abs(s) for s in signs] == step.tolist()
                d = residual(xx, columns)
                d2 = dot(d, d)
                first = 0
                for r in range(1, 257):
                    flags = set()
                    for orientation, (left, right) in zip((1, -1), boxes, strict=True):
                        a = [p0*exp[orientation*s*r] for p0, s in zip(p, signs, strict=True)]
                        val = dot(a, coeff)/sum(a)
                        l, u = float(left[i, r-1]), float(right[i, r-1])
                        assert D(l) <= val <= D(u)
                        comparisons += 1
                        if u < tau or l > tau:
                            flags.add(l > tau)
                        if d2 >= r*r and r in (1, 16, 32, 64, 128, 256):
                            shifts = [F(orientation*s*r, 32) for s in signs]
                            replacement = [add(row, d, delta/d2) for row, delta in zip(W, shifts, strict=True)]
                            assert all(W[k] == replacement[k] for k in fixed)
                            assert transcript(replacement, V, E) == base
                            assert max(dot(row, row) for row in replacement) == F(7, 8)**2
                            assert all(abs(dot(row, u)) <= 128 for row in replacement for u in X+V)
                            assert all(dot(row, xx) == p0+delta for row, p0, delta in
                                       zip(replacement, z, shifts, strict=True))
                            heads += 1
                    if not first and len(flags) == 2:
                        first = r
                assert first == radii[i, j, c]
                found += bool(first)
    assert found > 0
    print("seed 4187, 130 decimal digits, steps 0..10. Shift multipliers", table.size,
          "score intervals", comparisons, "hits", found, "exact transcript checks", heads)


small_separation()
check()
