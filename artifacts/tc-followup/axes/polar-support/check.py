"""Exact checks of the scalar comparison, clipping and the three-plane prices."""

import sys
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tc-overnight/shared/theory"))
from check_weighted_planes import circle, f, integrate


def scalar():
    # Reduce (1+d)(1-d) to 2d before using the rational enclosure for d.
    lo, hi = F(2, 5), F(5, 12)
    assert (1 + lo) ** 2 < 2 < (1 + hi) ** 2
    # Separate affine dependence on d and sigma permits testing all corners.
    coefficients = []
    for d, sigma in product((lo, hi), (lo, F(1, 2))):
        p = (1 - 9*d/4, d/2, d*(F(3, 4)-sigma), (1-d)*sigma-1, sigma)
        # Degree at most four in x, so five evaluations check the identity.
        for j in range(5):
            x = F(j, 4)
            root = 1 + sigma*x*x
            lhs = (1+x)**2 * (root-x)
            rhs = (1+d)*(1+x)*(root-1) + (1-x)*(2*d+(1+d)*x) + d*(1+x)**2/4
            assert lhs-rhs == sum(c * x**i for i, c in enumerate(p))
        q = [sum(p[i]*comb(4-i, j-i) for i in range(j+1)) for j in range(5)]
        assert q[3:] == [3-6*d+(1-3*d)*sigma, 2*(1-d)*sigma-d]
        coefficients.extend(q)
    assert min(coefficients) > 0
    print("scalar identity checked, transformed coefficients at least", min(coefficients))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def clipping():
    # The third private direction contributes to both rows on the leading support.
    c, s = circle(4, 3, 5)
    left = [(c, 0, -s), (0, 1, 0), (s, 0, c)]
    right = [(c, s*s, s*c), (s, -c*s, -c*c), (0, c, -s)]
    for frame in (left, right):
        for i, u in enumerate(frame):
            for j, v in enumerate(frame):
                assert dot(u, v) == (i == j)

    def matrix(top):
        scales = (top, F(3, 4), 1)
        return [[sum(a*u[i]*r[j] for a, u, r in zip(scales, left, right))
                 for j in range(3)] for i in range(3)]

    rows = matrix(2)
    clipped_lengths = (1, F(3, 4), 1)
    assert all(dot(row, row) == p*p for row, p in zip(matrix(1), clipped_lengths))
    q = right[1]
    assert dot(right[0], q) == 0
    assert sum(dot(row, q)**2 for row in rows) == F(9, 16)
    entry_sum = sum(abs(x) for row in rows for x in row)
    lower = sum(clipped_lengths) + c+s
    assert entry_sum > lower
    print("three private columns, rho", F(9, 16), "entry sum", entry_sum, "bound", lower)

    # Repeated-row obstruction to using the uncapped leading l1 norm.
    u = [s/4]*16 + [c]
    v = [-c/4]*16 + [s]
    assert (dot(u, u), dot(u, v), dot(v, v)) == (1, 0, 1)
    low = F(9, 16)
    total = sum(abs(c*x-low*s*y)+abs(s*x+low*c*y) for x, y in zip(u, v))
    clipped = [low/4]*16 + [low]
    assert all(p*p == low**2*(x*x+y*y) for x, y, p in zip(u, v, clipped))
    uncapped = sum(clipped) + (1-low)*sum(map(abs, u))
    assert uncapped-total == F(1, 40)
    assert total >= sum(clipped) + (1-low)*(c+s)
    print("uncapped leading norm overcharge", uncapped-total)


def prices():
    angle = circle(4, 3, 5)
    weight = f(angle)
    axis = circle(1, 0, 1)
    a = (F(1), F(1, 2), F(1, 2))
    b = (F(3, 4), F(1, 2), F(1, 2))
    floors = [sum(x-x*x for x in scales) for scales in (a, b)]
    points = {}
    for paid_by_second in product((0, 1), repeat=3):
        first, second = [], []
        for i, k in enumerate(paid_by_second):
            u, v = (axis, angle) if k else (angle, axis)
            assert dot(u, v) == angle[0]
            first.extend(a[i]*x for x in u)
            second.extend(b[i]*x for x in v)
        losses = integrate([first, second])
        e1, e2 = [loss-floor for loss, floor in zip(losses, floors)]
        assert e1 == weight*sum(x for x, k in zip(a, paid_by_second) if not k)
        assert e2 == weight*sum(x for x, k in zip(b, paid_by_second) if k)
        points[paid_by_second] = e2, e1
    polygon = [points[k] for k in ((0, 0, 0), (1, 0, 0), (1, 1, 1))]
    assert polygon == [(0, F(4, 5)), (F(3, 10), F(2, 5)), (F(7, 10), 0)]
    for i, price in enumerate((F(4, 3), F(1))):
        support = weight*sum(min(x, price*y) for x, y in zip(a, b))
        assert support == min(y+price*x for x, y in points.values())
        assert all(y+price*x == support for x, y in polygon[i:i+2])
        print("price", price, "support", support)
    midpoint = tuple((x+y)/2 for x, y in zip(*polygon[:2]))
    assert midpoint == (F(3, 20), F(3, 5)) and midpoint not in points.values()
    print("fair mixture", *midpoint)


if __name__ == "__main__":
    scalar()
    clipping()
    prices()
