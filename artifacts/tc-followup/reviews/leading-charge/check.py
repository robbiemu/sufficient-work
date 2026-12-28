"""Exact checks of the clipping audit. Python 3.11, standard library only."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


def endpoint():
    # After d(1+d)=1-d, both sides are separately affine in d,h and cubic in x.
    for d, h, x in product((0, 1), (1, 2), (F(i, 3) for i in range(4))):
        j = (1+x)*(h-x)
        psi = (1+x)*(1+d)*(h-1) + (1-x)*((1+d)*(1+x)-(1-d)) + d*(1+x)**2/4
        assert (1+x)*j-psi == (x-d)*j + (1-d)*(1-x) - d*(1+x)**2/4
    assert (1+F(1, 4))**2 < 2 < (1+F(1, 2))**2
    print("factored endpoint identity verified")


def upper_root(x):
    scale = 10**20
    k = isqrt(x.numerator * scale**2 // x.denominator)
    assert k*k <= x*scale**2 < (k+1)**2
    return F(k+1, scale)


def frames(n):
    basis = [tuple(F(i == j) for j in range(n)) for i in range(n)]
    yield basis[:4]
    for j, q in ((1, 3), (2, 3), (4, 3), (2, 10000)):
        c, s = F(q*q-1, q*q+1), F(2*q, q*q+1)
        frame = basis.copy()
        frame[0] = tuple(c*x+s*y for x, y in zip(basis[0], basis[j]))
        frame[j] = tuple(c*y-s*x for x, y in zip(basis[0], basis[j]))
        yield frame[:4]
    yield [tuple(F((-1)**((i & j).bit_count()), 2) if j < 4 else F(0)
                 for j in range(n)) for i in range(4)]


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def clipping():
    left, right = list(frames(6)), list(frames(5))
    for frame in left + right:
        for i, u in enumerate(frame):
            for j, v in enumerate(frame):
                assert dot(u, v) == (i == j)
    tails = ((0, 0, 0), (1, 1, 1), (1, F(3, 4), F(1, 7)))
    tops = (1, 1+F(1, 10**6), 2, 1000)
    strict = contacts = 0
    for U, R, tail, b in product(left, right, tails, tops):
        def rows(top):
            for u in zip(*U):
                scaled = tuple(x*y for x, y in zip((top, *tail), u))
                yield tuple(dot(scaled, r) for r in zip(*R))

        matrix, clipped = list(rows(b)), list(rows(1))
        cost = sum(abs(x) for row in matrix for x in row)
        sparse = all(sum(x != 0 for x in row) <= 1 for row in matrix)
        axis = max(map(abs, R[0])) == 1
        small = sum(x != 0 for x in U[0]) <= 2
        if sparse and (b == 1 or (axis and small)):
            assert all(sum(x != 0 for x in row) <= 1 for row in clipped)
            base = sum(abs(x) for row in clipped for x in row)
            assert cost == base + (b-1)*sum(map(abs, U[0]))
            contacts += 1
        else:
            base = sum(upper_root(dot(row, row)) for row in clipped)
            m = max(map(abs, U[0]))
            cap = upper_root(F(2)) if 2*m*m <= 1 else m+upper_root(1-m*m)
            assert cost > base + (b-1)*cap
            strict += 1
    print("rectangular matrices", strict, "strict", contacts, "equal")


def boundary():
    u, v = (F(4, 5), F(3, 5)), (F(-3, 5), F(4, 5))
    matrix = [(F(191, 200), F(12, 200)), (F(12, 200), F(184, 200))]
    for scale, w in ((1, u), (F(7, 8), v)):
        assert all(dot(row, w) == scale*x for row, x in zip(matrix, w))
    base = F(1, 2) + F(7, 8)  # trace of the clipped matrix
    cost = sum(abs(x) for row in matrix for x in row)
    gap = base + F(1, 2)*sum(u) - cost
    assert gap == F(2, 25)
    print("clipping below the second scale overcharges by at least", gap)


def prices():
    a = (1, F(1, 2), F(1, 2), F(1, 2))
    axis, tilt = (1, 0), (F(3, 5), F(4, 5))
    for peak in (0, 1):
        b = tuple(F(3, 4) if i == peak else F(1, 2) for i in range(4))
        points = set()
        for choice in product((0, 1), repeat=4):
            loss = [0, 0]
            for x, y, pay in zip(a, b, choice):
                pair = (axis, tilt) if pay else (tilt, axis)
                assert dot(*pair) == F(3, 5)
                for t, scale in enumerate((x, y)):
                    for z in pair[t]:
                        p = z*scale
                        assert 0 <= p <= 1
                        loss[t] += p*(1-p)**2 + (1-p)*p**2
                    loss[t] -= scale-scale**2
            points.add(tuple(reversed(loss)))
        support = min(x+y for x, y in points)
        assert support == F(2, 5)*sum(map(min, a, b)) == F(9-peak, 10)
        budgets = sorted(x for x, y in points if x+y == support)
        assert budgets == [F(3-peak+2*i, 10) for i in range(4-peak)]
        print("peak", peak+1, "unit support", support, "contacts", *budgets)


if __name__ == "__main__":
    endpoint()
    clipping()
    boundary()
    prices()
