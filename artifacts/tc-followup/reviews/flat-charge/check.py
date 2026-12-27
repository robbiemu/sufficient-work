"""Rational checks for the near-flat row estimate and its boundaries."""

from fractions import Fraction as F
from itertools import product


def projection_mass():
    c, s, x = F(15, 113), F(112, 113), F(2, 5)
    assert c*c + s*s == 1 and x*x > c
    p = 2*x*x/(1+c)  # u = v = x on a row in a one-plane frame

    def slack(mass):
        return 2*x*(1+c+s-2*x) - s*(1+c)*mass + 2*(x*x-c)

    assert slack(1) == F(-2902, 319225) < 0 < slack(p)
    print("projection", p, "unit slack", slack(1), "corrected slack", slack(p))


def dot(u, v):
    return sum(i*j for i, j in zip(u, v, strict=True))


def overlap(c, s):
    a, b = F(24, 25), F(7, 25)
    u = [(a, b*s), (0, 0), (0, c), (-b, a*s), (0, 0), (0, 0)]
    v = [(a*c, 0), (s*c, 0), (0, 1), (-b*c, 0), (s*s, 0), (0, 0)]
    for left, right, scale in ((u, u, 1), (v, v, 1), (u, v, c)):
        for i, col in enumerate(zip(*left)):
            for j, other in enumerate(zip(*right)):
                assert dot(col, other) == scale * (i == j)

    # Check both row partitions by squaring the sum of lengths.
    squares = [(dot(x, x), dot(y, y)) for x, y in zip(u, v)]
    for threshold in (F(8, 5), F(7, 5)):
        high = {}
        for j, (x, y) in enumerate(squares):
            if x+y > threshold**2 or 4*x*y > (threshold**2-x-y)**2:
                high[j] = "U" if x >= y else "V"
        assert high == {0: "U", 2: "V"}

    p = abs(dot(v[2], u[0]))
    deficit = 2 - squares[0][0] - squares[2][1]
    products = [x*y for j, (x, y) in enumerate(squares) if j not in high and x*y]
    assert len(products) == 1
    assert p > (1+2*s/c**2)*deficit > deficit/(1-s)
    assert c**2*(p-deficit/(1-s))**2 <= products[0]
    print("overlap", p, "deficit", deficit, "low product squared", products[0])


def constants(c, s):
    # The two original coefficients here already include A.
    def low(t):
        return (31+21*t)/(3*(1-t))

    def poly(z):
        return 3*z*z - 262*z - 1617

    assert low(F(5, 6)) == 97 and 77/F(5, 6) == F(462, 5)
    assert poly(93) < 0 < poly(94)
    print("original C", low(F(5, 6)), "optimized between 93 and 94")

    # Separate proposed refinement. At xy = c compare a*sqrt(c) with b.
    z0 = F(7, 5)
    k = s*(c-s)/c + (c+s-1)/(1-s)
    lam = F(305, 12)
    assert k == F(23, 20) < 2*c
    assert lam*(z0-s)*(1+c-z0) > k
    assert lam*s*(1-c) > (1-c)/c
    a, b = lam*(2+s)-k, lam*(2*c+s)+1+k
    assert (a, b) == (F(974, 15), F(871, 15))
    assert c*a*a-b*b == F(1499, 1125) > 0
    assert low(F(2, 3)) == 45 < (1+c+s)*lam == 61
    print("proposed C", (1+c+s)*lam, "squared margin", c*a*a-b*b)


def tangent():
    lo, hi, top = F(6, 19), F(19, 60), F(17, 12)
    assert lo**2 < F(1, 10) < hi**2 and 2 < top**2 and 2**2 < 5
    assert 6*hi + top/5 < F(12, 5)
    assert 26*hi + 13*top/5 < 12 < 26*lo + 4
    print("tangent upper", 26*hi + 13*top/5, "row lower", 26*lo + 4)


def polygon(a, b, scale, expected):
    # Units of w/scale with w = 2/5. Compute the lower hull from all modes.
    points = sorted((sum(y*k for y, k in zip(b, bits)),
                     sum(x*(1-k) for x, k in zip(a, bits)))
                    for bits in product((0, 1), repeat=len(a)))
    hull = []
    for x, y in points:
        while len(hull) >= 2:
            (p, q), (r, t) = hull[-2:]
            if (r-p)*(y-t) > (x-r)*(t-q):
                break
            hull.pop()
        hull.append((x, y))
    assert hull == expected
    print("excess vertices times", F(5*scale, 2), hull)


if __name__ == "__main__":
    projection_mass()
    overlap(F(4, 5), F(3, 5))
    constants(F(4, 5), F(3, 5))
    tangent()
    polygon((400, 398, 396), (399, 397, 396), 400,
            [(0, 1194), (397, 796), (796, 396), (1192, 0)])
    assert F(248, 244) == F(62, 61) > F(247, 244) > F(98, 97)
    polygon((248, 246, 244), (247, 245, 244), 248,
            [(0, 738), (245, 492), (492, 244), (736, 0)])
