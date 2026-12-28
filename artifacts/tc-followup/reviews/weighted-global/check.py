"""Exact checks of the scalar gap, tied prices and a rank-deficient lift."""
from fractions import Fraction as F
from itertools import combinations, product


def scalar():
    # Choose three points on the quarter circle so the RMS is rational.
    grid = [F(0), F(1, 10**8), *(F(j, 10) for j in range(1, 10)),
            F(1) - F(1, 10**8), F(1)]
    points = [(2*t/(1+t*t), (1-t*t)/(1+t*t)) for t in grid]
    count = 0
    for lo, mid, hi in combinations(points, 3):
        p, r = mid[0]**2, mid[1]
        t = (hi[0]**2-p)/(hi[0]**2-lo[0]**2)
        assert 0 < t < 1 and t*lo[0]**2 + (1-t)*hi[0]**2 == p
        gap = correction = variance = 0
        for mass, (y, s) in [(t, lo), (1-t, hi)]:
            j = 1 + y*(s/(1+s)-r/(1+r))
            gap += mass*(1-j*j)
            correction += mass*(2*y*(r-s)+(2*y+s-1)*(s-r)**2/(1+s))
            variance += mass*(y*y-p)**2
        assert (1+r)**2*gap == correction
        assert gap >= variance/8 > 0
        count += 1
    print("strict scalar variance checks", count)


def diag(*values):
    return [[F(v) if i == j else F(0) for j in range(len(values))]
            for i, v in enumerate(values)]


def tr(a):
    return list(zip(*a, strict=True))


def mul(a, b):
    return [[sum(u*v for u, v in zip(x, y, strict=True)) for y in tr(b)]
            for x in a]


def excess(m, nuclear):
    assert all(isinstance(x, F) for row in m for x in row)
    return sum(abs(x) for row in m for x in row) - nuclear


def planes(q, axes, angles, scales):
    # Row i of q mixes the three planes, then we rotate the resulting pair.
    assert mul(q, tr(q)) == diag(1, 1, 1)
    assert all(x*x+y*y == 1 for x, y in axes+angles)
    first, second = [], []
    for row, (h, k) in zip(q, axes, strict=True):
        for x, y in [(h, k), (-k, h)]:
            first.append([u*a*x for u, a in zip(row, scales, strict=True)])
            second.append([u*a*(c*x+s*y)/2 for u, a, (c, s)
                           in zip(row, scales, angles, strict=True)])
    return (excess(mul(second, tr(q)), sum(scales)/2),
            excess(mul(first, tr(q)), sum(scales)))


def ties():
    q = [[F(1 if i == j else -2, 3) for j in range(3)] for i in range(3)]
    u, v = (1, 0), (F(5, 13), F(12, 13))
    a = [F(4, 5)]*3
    b = a[:2]+[F(3, 5)]
    masses = [x*x+y*y for x, y in tr(q[:2])]
    assert masses == [F(5, 9), F(5, 9), F(8, 9)]
    costs = planes(q, [u, u, v], [v]*3, a)
    assert costs == (F(16, 65), F(16, 65))
    print("mixed contact", *masses, "costs", *costs)

    gaps = []
    for angles, scales, expected in [([v]*3, a, 0),
                                     ([v, v, v[::-1]], a, F(896, 585)),
                                     ([v]*3, b, F(32, 39))]:
        x, y = planes(q, [u]*3, angles, scales)
        gaps.append(y+2*x-sum(scales)*F(4, 13))
        assert gaps[-1] == expected
    print("aligned gaps", *gaps)

    angles = [v, v, (F(3, 5), F(4, 5))]
    contacts = set()
    for axes in product(*[(u, t) for t in angles]):
        x, y = planes(diag(1, 1, 1), list(axes), angles, b)
        assert y+2*x == F(32, 65)+F(6, 25)
        contacts.add(x)
    assert contacts == {j*F(8, 65)+k*F(3, 25) for j in range(3) for k in range(2)}
    print("second costs at a single switch", *sorted(contacts))


def lift():
    a, b, c, s = F(1, 2), F(1, 4), F(3, 5), F(4, 5)
    eye = diag(1, 1)
    rot = [[c, s], [-s, c]]
    turn = [[c, s, 0, 0], [-s, c, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    mix = [[c, 0, s, 0], [0, 1, 0, 0], [-s, 0, c, 0], [0, 0, 0, 1]]
    weight = diag(2, 3, 5, 0)
    scale = diag(2, 3, 5, F(1, 100))
    inv = diag(F(1, 2), F(1, 3), F(1, 5), 100)
    first = [[a/2, 0], [0, 0], [0, a/5], [57, -21]]
    gaps = []
    for r in (F(0), b*c):
        second = [[b*c/2, 0], [b*s/3, 0], [0, r/5], [-8, 62]]
        for left, r1, r2, costs in [
            (diag(1, 1, 1, 1), eye, eye, (0, F(1, 10))),
            (turn, eye, eye, (F(1, 5), 0)),
            (mix, rot, rot if r else eye, (0, F(9 if r else 8, 50))),
        ]:
            g, gi = mul(inv, tr(left)), mul(left, scale)
            assert mul(g, gi) == diag(1, 1, 1, 1)
            x = mul(mul(left, weight), g)
            assert x == diag(1, 1, 1, 0)
            values = []
            for mat, right, nuclear in [(first, r1, 2*a), (second, r2, b+r)]:
                assert mul(right, tr(right)) == eye
                y = mul(mul(gi, mat), tr(right))
                assert all(abs(v) <= 1 for row in y for v in row)
                assert mul(x, y) == mul(mul(left, mul(weight, mat)), tr(right))
                values.append(excess(mul(x, y), nuclear))
            assert tuple(values) == costs
            gap = values[0]+2*values[1]-a*(c+s-1)
            if left == mix:
                gaps.append(gap)
            else:
                assert gap == 0
    assert gaps == [F(3, 25), F(4, 25)]
    print("rank-three lifts passed, common-line gaps", *gaps)


if __name__ == "__main__":
    scalar()
    ties()
    lift()
