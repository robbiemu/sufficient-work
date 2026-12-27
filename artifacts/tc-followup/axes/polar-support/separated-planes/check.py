"""Exact checks for between-plane separation and a failed rowwise shortcut."""

import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "tc-overnight/shared/theory"))
from check_weighted_planes import circle, integrate


def separated():
    angles = circle(4, 3, 5), circle(5, 12, 13), circle(7, 24, 25)
    weights = tuple(c+s-1 for c, s in angles)
    assert len(set(weights)) == 3
    a = (F(1), F(1, 64), F(1, 4096))
    b = (F(1, 2), F(3, 256), F(1, 4096))
    prices = [x/y for x, y in zip(a, b)]
    assert prices == [2, F(4, 3), 1]
    K = F(12)
    q = 2*K/(K*K+1)
    beta2 = (1-q)**2/(4*(1+q))
    upper = max((1+c)/(2*(1+c+s)) for c, s in angles)
    assert upper == F(3, 8) and upper**2 < beta2
    print("K", K, "kappa at most", upper, "beta squared", beta2)

    points = {}
    axis = circle(1, 0, 1)
    floors = [sum(x-x*x for x in z) for z in (a, b)]
    for mode in product((0, 1), repeat=3):
        first, second = [], []
        for i, paid in enumerate(mode):
            u, v = (axis, angles[i]) if paid else (angles[i], axis)
            assert sum(x*y for x, y in zip(u, v)) == angles[i][0]
            first.extend(a[i]*x for x in u)
            second.extend(b[i]*x for x in v)
        losses = integrate([first, second])
        e1, e2 = [loss-floor for loss, floor in zip(losses, floors)]
        assert e1 == sum(a[i]*weights[i] for i, k in enumerate(mode) if not k)
        assert e2 == sum(b[i]*weights[i] for i, k in enumerate(mode) if k)
        points[mode] = e2, e1
    vertices = [points[m] for m in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1))]
    assert vertices[1][0] == F(1, 5) and vertices[0][1]-vertices[1][1] == F(2, 5)
    for i, price in enumerate(prices):
        priced = [price*y for y in b]
        m = [min(x, y) for x, y in zip(a, priced)]
        lower = [mi*s for mi, (_, s) in zip(m, angles)]
        upper2 = [x*x+y*y+2*c*x*y for x, y, (c, _) in zip(a, priced, angles)]
        ratios2 = [lower[j]**2 / upper2[k] for k in range(3) for j in range(k)]
        assert min(ratios2) >= K*K
        assert a[i] == priced[i]
        support = sum(mi*w for mi, w in zip(m, weights))
        assert min(y+price*x for x, y in points.values()) == support
        assert all(y+price*x == support for x, y in vertices[i:i+2])
        print("price", price, "smallest squared separation", min(ratios2), "support", support)
    for point in vertices:
        print("vertex", *point)


def boundary():
    c, s = circle(4, 3, 5)
    p = F(1, 2)
    bisector2 = (1+c)/2
    q = (p*(2*bisector2+s*(1+c)) + 2*min(c, p*bisector2))/(1+c+s)
    actual2 = 4*bisector2
    assert 2*q == F(39, 20) and (2*q)**2 > actual2 == F(18, 5)
    print("separate capped charges", 2*q, "squared excess over squared row sum", (2*q)**2-actual2)


if __name__ == "__main__":
    separated()
    boundary()
