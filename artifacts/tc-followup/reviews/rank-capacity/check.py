"""Finite checks for the rank capacity review. All arithmetic is exact."""

from fractions import Fraction as F
from itertools import product
from math import ceil, floor, isqrt


def bounds(m, n, ranks, r, gamma):
    q, rs = max(ranks), r * sum(ranks)
    R = min(m, 2*q + rs + isqrt(4*q*rs))
    H = (3 + isqrt(R*q)) // 2
    Q = ceil((2 + isqrt(R*q)) / gamma)
    while (Q*gamma - 2)**2 < R*q:
        Q += 1
    assert (Q-1)*gamma < 2 or ((Q-1)*gamma - 2)**2 < R*q
    U = tuple(min(H*m*j, i*(1+R) + isqrt(4*R*i*i)) for i, j in zip(ranks, n))
    return R, H, Q, U


def rank_cases():
    count = 0
    for ranks in product(range(6), repeat=2):
        for r in range(max(ranks), sum(ranks)+1):
            rs = r * sum(ranks)
            for m in range(max(1, r), 150):
                R, H, _, U = bounds(m, (6, 6), ranks, r, F(1))
                for i, j in (ranks, ranks[::-1]):
                    assert min(m*i, rs) <= R*i
                    assert min(m, j + max(ranks) + rs + isqrt(4*max(ranks)*rs)) <= R
                assert H <= (3 + isqrt(6*m)) // 2
                assert all((u == 0) == (i == 0) for u, i in zip(U, ranks))
                count += 1
    assert bounds(2, (1, 1), (0, 0), 0, F(1)) == (0, 1, 2, (0, 0))
    print("Rank cases including zero ranks", count)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def scale(c, x):
    return tuple(c*a for a in x)


def outer(x, y):
    return tuple(a*b for a in x for b in y)


def sum_vectors(xs):
    return tuple(map(sum, zip(*xs, strict=True)))


def frozen_rows():
    # A deliberately nonoptimal pair, with a rank-one dual on each task.
    h, l = (F(3, 16),)*16, (F(7, 16),)*16
    v = (F(3, 4),) + (F(-1, 4),)*15

    def reflect(x):
        return sum_vectors((x, scale(-2*dot(x, v)/dot(v, v), v)))

    # The first coordinate of each dual, 1 and 1/4, stays fixed.
    assert reflect(h) == (F(3, 4),) + (0,)*15
    assert dot(h, h) == dot(reflect(h), reflect(h)) == F(9, 16)
    after = sum_vectors((reflect(l), (-2,) + (0,)*15))
    old, new = F(1, 16) + dot(l, l), F(1, 16) + dot(after, after)
    R = bounds(17, (1, 1), (1, 1), 2, F(1))[0]
    assert new < F(R, 4) < old
    print("Frozen heavy squared residual 9/16, light", old, "to", new)


def realized(rows):
    return sum_vectors(outer(t[:2], t[2:]) for t in rows)


def check_group(centers, law, target):
    means = [(0,)*6] * len(centers)
    total = 0
    for mass, rows in law:
        assert mass > 0 and realized(rows) == target
        total += mass
        for k, (row, center) in enumerate(zip(rows, centers, strict=True)):
            for u, t in zip(row, center, strict=True):
                assert u in (-1, 0, 1) and -1 <= t <= 1 and floor(t) <= u <= ceil(t)
            means[k] = sum_vectors((means[k], scale(mass, row)))
    assert total == 1 and centers == means


def thresholds(x):
    cuts = sorted({0, 1, *map(abs, x)})
    for l, h in zip(cuts, cuts[1:]):
        yield h-l, tuple((t >= h) - (t <= -h) for t in x)


def signed_unit(f, d, j, sign, Q):
    x = scale(1/(Q*f[0]), f)
    y = scale(sign/(Q*d[j]), d)
    centers = [x + y]*Q + [x + scale(-1, y)]*Q
    law = []
    for p, t in thresholds(x+y):
        for J in range(Q):
            rows = []
            for shift, s in enumerate((1, -1)):
                for k in range(Q):
                    row = [int(k == J), t[1], *scale(s, t[2:])]
                    row[2+j] = s*sign*int(k == (J+shift) % Q)
                    rows.append(tuple(row))
            law.append((p/Q, rows))
    target = tuple(sign*int(i == j) for i in range(8))
    check_group(centers, law, target)
    assert realized(centers) == (0,)*8
    return centers


def shared_lift():
    a, b = F(3, 5), F(4, 5)
    f = (a, -b)
    d = scale(a*a, f) + scale(-a*b, (b, -a))
    R, H, Q, U = bounds(6, (2, 2), (1, 1), 1, a)
    assert (R, H, Q, U) == (6, 2, 8, (11, 11))
    assert min(d[0]**2, d[2]**2) >= dot(d, d)/Q**2
    centers = [scale(F(1, 2), f+d)]*4
    law = []
    for p, t in thresholds(f+d):
        law.append((p/2, [t[:2] + (0,)*4]*4))
        law.append((p/2, [(0, 0) + t[2:]]*4))
    check_group(centers, law, (0,)*8)
    centers += signed_unit(f, d, 0, 1, Q)
    centers += signed_unit(f, d, 2, -1, Q)
    assert realized(centers) == outer(f, d)
    lam, mu = zip(*((t[0]/f[0], t[2]/d[0]) for t in centers))
    assert mu[0] != 0 and dot(lam, mu) == 1
    assert all(t == scale(l, f) + scale(u, d) for t, l, u in zip(centers, lam, mu))
    print("Shared rank-one lift, slots", len(centers), "of", 4 + 2*Q*sum(U))

    for c, s, sign in ((a, b, 1), (b, a, -1)):
        def restore(i, j):
            return scale(sign, outer((a, i*b), (c, j*s)))

        outputs = [restore(i, j) for i, j in product((-1, 1), repeat=2)]
        target = (sign*a*c, 0, 0, 0)
        assert scale(F(1, 4), sum_vectors(outputs)) == target
        assert all(dot(t, t) == 1 for t in outputs)
        assert scale(F(1, 2), sum_vectors(outputs[::3])) != target
        print("Four lifts, mean entry", target[0], "loss", 1-dot(target, target))

    def moments(masses):
        z = [(0, 0), (0, 1), (1, 1), (2, 1), (2, 2)]
        return sum_vectors(scale(F(w, 5), (1, i, j, j*j, i*i))
                           for w, (i, j) in zip(masses, z))

    old, new = moments([1]*5), moments([1, 0, 3, 0, 1])
    assert old[:4] == new[:4] == (1, 1, 1, F(7, 5)) and old[4] > new[4]
    print("Five projected terms to three, task-one second moment", old[4], "to", new[4])


def endpoint():
    R, H, Q, U = bounds(36, (36, 36), (1, 1), 2, F(1))
    assert (R, H, Q, U) == (10, 3, 6, (17, 17))
    a, b = F(3, 5), F(4, 5)
    mean = []
    for i, j in product((0, 1), repeat=2):
        p = (a if i else 1-a) * (b if j else 1-b)
        x, y = i*a+j*b, i*b-j*a
        mean.append(scale(p, (1, x, y, (x-1)**2 + y*y)))
    assert sum_vectors(mean) == (1, 1, 0, a+b-1)
    print("Zero second budget, first loss", a+b-1, "width bound", 8 + 2*Q*sum(U))


rank_cases()
frozen_rows()
shared_lift()
endpoint()
