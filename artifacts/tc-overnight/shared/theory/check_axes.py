"""Finite checks of the plane compression and private-axis derivative.

Use only the standard library. The angle search proposes a rotation using
floating point. The final certificates on every plane are rational.
"""
from fractions import Fraction as Q
from math import asin, atan2, pi, sqrt, tan
from random import Random


def frame(v):
    # First two columns of a Householder reflection.
    norm2 = sum(x*x for x in v)
    rows = [(Q(int(i == 0)) - Q(2*x*v[0], norm2),
             Q(int(i == 1)) - Q(2*x*v[1], norm2)) for i, x in enumerate(v)]
    assert sum(a*a for a, b in rows) == 1
    assert sum(b*b for a, b in rows) == 1
    assert sum(a*b for a, b in rows) == 0
    return rows


def ray_bounds(rows):
    # Adjacent kernels of the row forms bound cones on which the RHS
    # norm is linear. The LHS norm is subadditive and homogeneous.
    for a, b in rows:
        if a or b:
            x, y = -b, a
            yield x, y, sum(abs(u*x + v*y) for u, v in rows)


def rotation(bounds):
    arcs = [(-pi/4, pi/4)]
    for x, y, norm in bounds:
        norm2 = x*x + y*y
        if norm*norm >= 2*norm2:
            continue
        direction = (atan2(float(y), float(x)) + pi/4) % (pi/2) - pi/4
        half = asin(sqrt(float(norm*norm / (2*norm2)))) - pi/4
        candidates = []
        for lo, hi in arcs:
            for shift in (-pi/2, 0, pi/2):
                a = max(lo, direction + shift - half)
                b = min(hi, direction + shift + half)
                if a <= b + 1e-13:
                    candidates.append((a, b))
        arcs = candidates
    a, b = max(arcs, key=lambda t: t[1] - t[0])
    t = Q(tan((a+b)/4)).limit_denominator(10**7)
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def exact_checks():
    rng = Random(99227)
    examples = [[-1, -2, 1], [1, 1, 3], [4, 8, 1, 1], [3, 2, 4, 1, 2]]
    for n in (3, 4, 5, 8, 12):
        for _ in range(16):
            examples.append([rng.randrange(1, 20) for _ in range(n)])
    triples = 0
    nontrivial = 0
    for v in examples:
        rows = frame(v)
        triples += sum(a*a + b*b > Q(1, 2) for a, b in rows) == 3
        bounds = list(ray_bounds(rows))
        c, s = rotation(bounds)
        assert c*c + s*s == 1
        nontrivial += any(abs(x) + abs(y) > f for x, y, f in bounds)
        for x, y, f in bounds:
            assert abs(c*x + s*y) + abs(-s*x + c*y) <= f, (v, x, y, c, s)
    assert triples > 0 and nontrivial > 0
    print(f"Rational certificates for all directions on {len(examples)} planes, "
          + f"{triples} with three heavy rows, {nontrivial} where identity fails")


def derivative_checks():
    count = 0
    for i in range(20):
        r = Q(i, 20)
        for j in range(21):
            t = Q(j, 20)
            d = 1 - r*r
            c2 = (1+r*r*t*t)/(1+t*t)
            offdiag = d*t/(1+t*t)
            offdiag_prime = d*(1-t*t)/(1+t*t)
            # Original derivative, multiplied by c^3 for a=1.
            direct = (offdiag_prime - offdiag)*c2 + offdiag*(r+offdiag)
            q = 1 - (1-r)*t + r*(1-r)*t**3 - r*r*t**4
            derivative = -(1-r) + 3*r*(1-r)*t*t - 4*r*r*t**3
            assert direct == d*q/(1+t*t)**2
            assert q >= 0 and derivative < 0
            count += 1
    print(f"Rational derivative identities and signs, {count} parameter pairs")


if __name__ == "__main__":
    exact_checks()
    derivative_checks()
