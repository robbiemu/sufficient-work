"""Two exact boundary cases and a finite geometric stress test."""

from fractions import Fraction as F
from itertools import product
from math import acos, cos, pi, sin, sqrt


def boundaries():
    # The common coordinate tilts between the two ordinary bisectors.
    a, b = F(35, 37), F(24, 25)
    x, y = (1 + a) * F(8, 17), (1 + b) / 34
    assert x > max(a * a, F(3, 4)) and a < b
    assert x + y - (1 + a) / 2 == F(13, 31450)
    assert (a*x + b*y) / (x + y) > a
    print("Reversed folds give cos^2(theta) - cos^2(q/2) = 13/31450")

    # X is a normalized target. X/A uses unit weight and adjacent inputs.
    A, p, c, s = F(17, 8), F(15, 8), F(24, 25), F(7, 25)
    u = (p/A, c/A, s/A, 0)
    k = (-1/A, p*c/A, p*s/A, 0)
    v = (0, -s, c, 0)
    j = (0, 0, 0, 1)
    frame = u, k, v, j
    for r, t in product(frame, repeat=2):
        assert sum(a*b for a, b in zip(r, t)) == int(r == t)
    w = tuple(F(4, 5)*a - F(3, 5)*b for a, b in zip(u, k))
    z = tuple(F(21, 29)*a + F(20, 29)*b for a, b in zip(v, j))
    assert min(u[0], w[0]) > F(105, 137)

    def charge(columns):
        entries = [a/A for col in columns for a in col]
        assert all(isinstance(a, F) for a in entries)
        assert max(map(abs, entries)) <= 1
        return A * sum(abs(a) - a*a for a in entries) - (1 - 1/A)

    X = ((p*c, 1, 0, 0), (p*s, 0, 1, 0))
    aligned = tuple(A*a for a in u), v
    for (a, b), (g, h) in zip(zip(*X), zip(*aligned)):
        assert (a*c + b*s, -a*s + b*c) == (g, h)
    cap = A * F(2, 5) + F(12, 29)
    assert charge(X) == F(6, 5) < cap
    assert charge((tuple(A*a for a in w), z)) == F(14001, 14500) < cap
    assert charge(aligned) - charge(X) == F(3, 100)
    print("Row alignment raises the first excess by 3/100 below the cap")


def stress():
    # Orthonormal coordinates e_1 and e_2 have disjoint supports in R^5.
    # The first two basis vectors span the leading plane, the next two the other.
    L, ratios = .7, (2048, 3072)

    def f(x):
        return cos(x) + sin(x) - 1

    def fold(x):
        return min(x, pi/2 - x)

    def angle(x):
        return acos(min(1, abs(x)))

    tilts = ((0, 0, 0), (.32, 0, .11), (.31, .25, 0), (.28, -.24, .15))
    cases = product((.2, .35, .55), (False, True), (.15, .45, .72, pi/4, 1.15, 1.4),
                    (0, .5, 1), (0, .5, 1.2, 2.3), tilts)
    count, acute, losses = 0, 0, set()
    for q, distinct, beta, share, phi, (t, r, j) in cases:
        alpha, P = (pi/2-q if distinct else q), fold(beta)
        assert ratios[0] * (f(L) - f(q)) >= f(P) + f(L)
        assert ratios[0] * (cos(L) - sin(L)) * sin(alpha) >= 24
        start = q * share * (1 if distinct else -1)
        xi = theta = T = 0
        G = N = 1
        for i, A in enumerate(ratios):
            x, y = start + i*alpha, phi + i*beta
            if distinct and i:
                a, b, h2 = cos(r)*sin(x), sin(r)*sin(y), sin(r)**2
            else:
                a, b = cos(t)*cos(j)*cos(x), sin(t)*cos(j)*cos(y)
                h2 = (sin(t)*cos(j))**2 + sin(j)**2
            assert a > cos(L)
            if h2:
                T += h2 / sqrt(1 - a*a)
            xi += angle((a*a + b*b/A**2) / sqrt(a*a + b*b/A**4))
            norm = sqrt(a*a + b*b)
            theta += angle(norm)
            G *= a/norm
            N *= b/norm
        lam = angle(G*cos(alpha) + N*cos(beta))
        gamma = angle(N*cos(alpha) + G*cos(beta))
        if not distinct and q <= min(P, .35):
            assert theta + 1e-12 >= lam >= q + abs(gamma-beta) - 1e-12
            acute += 1
        assert xi - q >= sin(alpha)*T/8 - 1e-12
        assert P - fold(gamma) <= 3*T + 1e-12
        if P - fold(gamma) > 1e-8:
            losses.add((distinct, gamma < P))
        count += 1
    # With the complementary leading angle, both ordinary angles are at least P.
    assert losses == {(False, True), (False, False), (True, False)}
    print(f"Angle checks passed on {count} frames including {acute} small-angle cases")


if __name__ == "__main__":
    boundaries()
    stress()
