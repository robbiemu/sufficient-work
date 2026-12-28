"""Exact finite accounting and bounds used in the quantitative argument."""
from fractions import Fraction as Q
from math import isqrt, lcm
from itertools import combinations, product


def upper_root(x):
    scale = 10**12
    return Q(isqrt(x*scale*scale)+1, scale)


def geometry():
    b, a = Q(1, 128), Q(1, 2)
    cap = Q(1, 64)
    assert b*cap/(a-5*b) < Q(1, 1000)
    assert 1+Q(8, 1000) < 4*(a-5*b)
    dmin = Q(169, 100)
    assert (dmin-Q(4, 5))**2 < Q(4, 5)
    assert cap < Q(1, 20) and cap < Q(1, 2)-Q(121, 800)
    assert 1-Q(110, 169) >= Q(1, 3)
    assert Q(5, 2)*Q(32, 15)/(dmin*dmin)+upper_root(20)*Q(5, 4) <= 8
    assert Q(24)**2 <= 8**2*12
    assert 1/(1-8*cap) == Q(8, 7)
    assert (3*Q(8, 7))**2 <= 12
    assert 4/dmin+upper_root(2) <= 4 and 4*upper_root(2) < 6
    assert Q(4, 3)*cap*upper_root(5) <= Q(1, 5)
    assert (1-Q(1, 5))*5 >= 4
    print("rotation and normal bounds pass")


def triangles():
    edges = {e: j for j, e in enumerate(combinations(range(1, 6), 2), 1)}
    for i, h, third, M in [(1, 4, (2, 3), 3), (4, 1, (2, 3), 3),
                            (2, 1, (3, 4), 15), (3, 1, (2, 4), 15),
                            (5, 1, (2, 3), 63)]:
        others = set(range(1, 6))-{i}
        assert all(set(third)-{u} for u in others)
        assert all(others-{h, u, v} for u, v in product(others, repeat=2))
        m = lcm(*(Q(8, edges[tuple(sorted(e))]).denominator
                  for l in third for e in combinations([i, h, l], 2)))
        assert m == M and 2*M < 128
        print("vertex", i, "opposite", h, "denominator", m)
    # The factor is 5/(1-w) below 1/5, then 1/(w(1-w)) up to 1/2.
    w = Q(1, 5)
    assert 5/(1-w) == 1/(w*(1-w)) == Q(25, 4) < 8


def prices():
    b = Q(1, 128)
    coef = (14-4)*2+4*8
    loss = (14*4+(coef+1)*16*b, 2+coef*Q(8, 7), coef)
    assert coef == 52 and max(loss) < 64
    print("A B C coefficients", *loss)
    upper = b*(sum(Q(9-j, j+1)*upper_root(j*(j+1)) for j in range(1, 5))-20)
    assert upper < Q(813, 100000)
    assert b/64 == Q(1, 8192)
    print("gap lower", b/64, "upper bracket", upper)


if __name__ == '__main__':
    assert __debug__
    geometry()
    triangles()
    prices()
