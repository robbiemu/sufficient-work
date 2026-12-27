"""Exact constants, whole-plane prices and an obstruction to a tangent test."""

import sys
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "tc-overnight/shared/theory"))
from check_weighted_planes import circle, f, integrate


def constants(c, s, t):
    w = c + s - 1
    k = 1 + c - s
    z = s + t*k
    low = (1/s + (2*abs(1-c/s)+w/c)*(z+s)/(2*(1-c))) / ((1-t)*k)
    high = 2*(1/c + 2*s/c*max(c-s, 0) + 2*w*(1+2*s/c**2)) / (t*k*(1-c))
    cost = (1+c+s)*max(low, high)
    assert (low, high, cost) == (F(485, 12), F(77, 2), 97)
    print("low", low, "high", high, "constant", cost)
    return 1 + 1/cost


def polygon():
    angle = circle(4, 3, 5)
    cap = constants(*angle, F(5, 6))
    axis = circle(1, 0, 1)
    a = [F(x, 400) for x in (400, 398, 396)]
    b = [F(x, 400) for x in (399, 397, 396)]
    assert max(max(z)/min(z) for z in (a, b)) <= cap
    floors = [sum(x-x*x for x in z) for z in (a, b)]
    points = {}
    for mode in product((0, 1), repeat=3):
        first, second = [], []
        for i, k in enumerate(mode):
            u, v = (axis, angle) if k else (angle, axis)
            assert sum(x*y for x, y in zip(u, v)) == angle[0]
            first.extend(a[i]*x for x in u)
            second.extend(b[i]*x for x in v)
        losses = integrate([first, second])
        e1, e2 = [x-y for x, y in zip(losses, floors)]
        assert e1 == f(angle)*sum(x for x, k in zip(a, mode) if not k)
        assert e2 == f(angle)*sum(x for x, k in zip(b, mode) if k)
        points[mode] = e2, e1
    order = sorted(range(3), key=lambda i: a[i]/b[i], reverse=True)
    assert order == [1, 0, 2]
    vertices = [points[tuple(int(j in order[:i]) for j in range(3))] for i in range(4)]
    expected = [(0, 1194), (397, 796), (796, 396), (1192, 0)]
    assert [(1000*x, 1000*y) for x, y in vertices] == expected
    print("ratio cap", cap, "vertices scaled by 1000", expected)
    for i, j in enumerate(order):
        price = a[j]/b[j]
        m = [min(x, price*y) for x, y in zip(a, b)]
        assert max(m)/min(m) <= cap
        support = f(angle)*sum(m)
        assert min(y+price*x for x, y in points.values()) == support
        assert all(y+price*x == support for x, y in vertices[i:i+2])
        print("price", price, "support", support)
    opposite = f(angle)*sum(min(x, y) for x, y in zip(a, reversed(b)))
    assert opposite == F(1189, 1000) < f(angle)*sum(b)


def root_interval(x):
    scale = 10**6
    n = isqrt(scale**2*x)
    lo, hi = F(n, scale), F(n+1, scale)
    assert lo**2 <= x < hi**2
    return lo, hi


def boundary():
    lo10, hi10 = root_interval(10)
    _, hi2 = root_interval(2)
    lo5, _ = root_interval(5)
    top = 6/lo10 + hi2/5
    bottom = 2/lo10 + 9*hi2/5
    tangent = 4*top + bottom
    row = 2*(13/hi10+lo5)
    assert top < F(12, 5)
    assert tangent < F(119, 10) < 12 < F(1269, 100) < row
    print("tangent below 11.9, row sum above 12.69, target 12")


if __name__ == "__main__":
    polygon()
    boundary()
