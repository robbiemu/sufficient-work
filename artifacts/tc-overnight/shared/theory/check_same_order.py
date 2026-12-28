"""Small exact policies and numerical cross-checks for same-order.md."""

from fractions import Fraction as F
from math import acos, cos, hypot, pi, sin, sqrt
from random import Random

from check_weighted_planes import circle, replay

ELL = pi / 4
TOL = 5e-7


def f(x):
    return cos(x) + sin(x) - 1


def ap(x, p):
    return f(min(p, x)) + f(max(0.0, x - p))


def angle(x):
    return acos(max(-1.0, min(1.0, x)))


def eta(u):
    return min(ELL, angle(max(map(abs, u))))


def frame(rng, n):
    cols = []
    for _ in range(4):
        v = [rng.gauss(0, 1) for _ in range(n)]
        for w in cols:
            dot = sum(x * y for x, y in zip(v, w))
            v = [x - dot * y for x, y in zip(v, w)]
        size = hypot(*v)
        cols.append([x / size for x in v])
    return cols


def projections(u, v, rows):
    a = sum(u[j] ** 2 for j in rows)
    b = sum(v[j] ** 2 for j in rows)
    c = sum(u[j] * v[j] for j in rows)
    return tuple(angle(sqrt(max(0.0, (a+b+sign*hypot(a-b, 2*c))/2)))
                 for sign in (-1, 1))


def row_cost(u, v):
    return sum(map(hypot, u, v)) - 2


def rank_two(u, v, a, r):
    c, s = cos(r), sin(r)
    x = [a * c * m + s * n for m, n in zip(u, v)]
    y = [a * s * m - c * n for m, n in zip(u, v)]
    X, Y = hypot(*x), hypot(*y)
    h = (a*a - 1) * c * s
    z = (X*Y + h) / a
    l1x, l1y = sum(map(abs, x)), sum(map(abs, y))
    D = row_cost(u, v)
    slack = (Y*l1x + X*l1y)/a - 2 - D
    R = sqrt(2)/a * (((a-1)*c-a+Y)*X + ((a-1)*s-a+X)*Y)
    assert slack + TOL >= (z*z-1)/(1+sqrt(1+z*z)) >= R - TOL
    excess = l1x + l1y - a - 1
    assert excess + TOL >= D + (a-1)*f(eta(u))
    return excess


def check_case(cols, alpha, a, rotations):
    u, v, w, z = cols
    p = min(alpha, pi/2 - alpha)
    c, s = cos(alpha), sin(alpha)
    U = [c*x + s*y for x, y in zip(u, w)]
    V = [c*x + s*y for x, y in zip(v, z)]
    rows = [j for j in range(len(u)) if u[j]**2 + v[j]**2 > .5]
    theta = projections(u, v, rows)
    beta = projections(U, V, rows)
    paid = sum(min(p, b, pi/2 - b) for b in beta)
    assert row_cost(u, v) + TOL >= ap(2*p-paid, p)
    assert row_cost(U, V) + TOL >= ap(paid, p)
    assert eta(u) + eta(U) >= p - TOL
    e1 = rank_two(u, v, a, rotations[0])
    e2 = rank_two(U, V, a, rotations[1])
    assert e1 + e2 + TOL >= (a+1)*f(p)
    if len(rows) == 2:
        assert abs(beta[0]-alpha) + abs(beta[1]-alpha) <= sum(theta) + TOL
        return 2 if theta[0] <= ELL else 3
    return 4 if len(rows) == 3 else len(rows)


def main():
    zero = circle(1, 0, 1)
    p = circle(4, 3, 5)
    y = circle(84, 13, 85)
    a = (F(1), F(1, 2))
    for j, shares in enumerate(((zero, zero), (zero, y), (zero, p),
                                (p, zero), (p, y), (p, p))):
        pair = replay(f"same-{j}", (p, p), a, a, shares)
        if j == 2:
            assert pair == (F(2, 5), F(1, 5))
    pair = replay("opposite", (p, p), a, a[::-1], (p, zero))
    assert pair == (F(1, 5), F(1, 5))

    rng = Random(734921)
    counts = [0] * 5
    for j in range(1200):
        cols = frame(rng, 4 + j % 6)
        alpha = (j % 31 + 1) * pi / 64
        a = (1, 1.01, 1.25, 1.5, 2, 3, 8, 32)[j % 8]
        rotations = (rng.random()*ELL, rng.random()*ELL)
        counts[check_case(cols, alpha, a, rotations)] += 1
    assert min(counts) > 0
    print("frame counts for k=0,1,2-small,2-large,3", *counts)
    print("seed=734921 tolerance=5e-7")


if __name__ == "__main__":
    main()
