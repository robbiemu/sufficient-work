"""Exact checks of policy thresholds and the joint regret construction."""

from fractions import Fraction as F

from calibration import M, ell, integral, length, poly_moment, q


def no_queries():
    x0 = 1 - 2*q
    threshold = ell + length*x0
    z = integral(x0, 1, 1)
    z2 = integral(x0, 1, 2)
    spend = 2*(z2 - threshold*z)
    worst = 2*(z - 2*q*threshold) + 4*threshold*q
    assert spend <= 8*q*q*length and spend/ell < M
    assert worst == M == 2*z
    print(f"no-query rule u={threshold} cost={spend} worst excess bound={worst}")


def regularity():
    for slope in [F(2), F(2001, 1000), F(4), F(32)]:
        a = 2*q - 1/(4*slope)
        assert 0 <= a < 2*q and a + 1/(2*slope) <= 1
        assert a/2 + 1/(8*slope) == q
        assert (a == 0) == (slope == 2)
        print(f"K={slope} plateau={a} mass={q}")


W = [F(), F(-3, 2), F(), F(5, 2)]


def weighted_integral(poly, powers, start, stop):
    return sum(a * poly_moment(poly, j, start, stop) for j, a in enumerate(powers))


def joint(n):
    assert [poly_moment(W, j, -1, 0) for j in range(3)] == [F(1, 8), 0, F(-1, 24)]
    assert all(poly_moment(W, j, -1, 1) == 0 for j in range(3))
    A = 8*q/length
    gaps = []
    for i in range(n):
        h, u = length/(2*n), ell + length*F(2*i+1, 2*n)
        z1, z2 = [u, h], [u*u, 2*u*h, h*h]
        rate = 1/u
        # Only the varying cell changes the average of the dual objectives.
        # Its local base budget equals the left half's second mass.
        coeff = 4*q/(2*n)
        budget = coeff * weighted_integral([1], z2, -1, 0)
        d = coeff * weighted_integral(W, z2, -1, 0)
        assert d == 2*q*(u*u/8 - h*h/24)/n and d >= q/(6*n)

        def dual(sign, lam):
            poly = [1] + [sign*a for a in W[1:]]
            t = (1/lam-u)/h
            assert -1 < t < 1
            left = lam*weighted_integral(poly, z2, -1, t)
            right = weighted_integral(poly, z1, t, 1)
            return coeff*(left+right) - lam*budget

        changed = []
        for sign in (-1, 1):
            best_of_two = dual(sign, rate + sign*d/A)
            assert best_of_two >= dual(sign, rate) + d*d/(2*A)
            changed.append(best_of_two)
        gap = sum(changed)/2 - dual(0, rate)
        assert gap >= d*d/(2*A) >= q*length/(576*n*n)
        gaps.append(gap)
    print(f"cells={n} all midpoint tests passed, joint regret lower bound={q*length/(576*n*n)}")


if __name__ == "__main__":
    no_queries()
    regularity()
    for count in [1, 2, 3, 8, 32]:
        joint(count)
