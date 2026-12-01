#!/usr/bin/env python3
"""Check the arbitrary-dimensional negative-diagonal family by exact arithmetic."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, factorial


HALF = F(1, 2)
QUARTER = F(1, 4)


def matrix(n, entry):
    return [[entry(i, j) for j in range(n)] for i in range(n)]


def multiply(x, y):
    n = len(x)
    return matrix(n, lambda i, j: sum(x[i][k] * y[k][j] for k in range(n)))


def rounded(x):
    return [[int(a > HALF) - int(a < -HALF) for a in row] for row in x]


def matrix_error(x, y):
    return sum((xij-yij)**2 for xr, yr in zip(x, y) for xij, yij in zip(xr, yr))


def check_dimension(n):
    delta = F(n, 4) + F(1, 6)
    epsilon = F(1, 100*n*n)
    off = n - epsilon
    target = matrix(n, lambda i, j: off - delta*(i == j))
    assert 0 < delta < F(n, 3) and 0 < off-delta < off < n

    # Feasibility at a one-quarter channel floor would imply a nonnegative
    # discriminant from the inverse-factor inequality. Even the unshifted
    # target gives a negative value, and the downward shift tightens it.
    assert (F(3*n, 4)-delta)**2 - (n-1)*delta == F(7-3*n, 36) < 0
    assert (off-F(n, 4)-delta)**2 - (n-1)*delta < 0

    u0 = F(1, 2*n)
    increment = F(1, 8*n*n)
    u = [u0-(n-1)*increment] + [u0+increment]*(n-1)
    assert sum(u) == HALF
    a = matrix(n, lambda i, j: HALF*(i == j) + u[j])
    inverse_a = matrix(n, lambda i, j: 2*(i == j) - 2*u[j])
    assert multiply(a, inverse_a) == matrix(n, lambda i, j: int(i == j))
    g = [v*(n-2*delta+2*delta*v) for v in u]
    assert F(0) < g[0] < QUARTER
    assert all(v-QUARTER > F(1, 48*n) for v in g[1:])
    floor = [F(3, 5)] + [QUARTER+v for v in g[1:]]
    x = matrix(n, lambda i, j: a[i][j] * floor[j] / u[j])
    y = matrix(n, lambda i, j: (off-delta*inverse_a[i][j])*u[i]/floor[i])
    assert multiply(x, y) == target
    assert all(z > HALF for row in x for z in row)
    assert 0 < y[0][0] < HALF
    assert all(y[i][j] > HALF for i in range(n) for j in range(n) if (i, j) != (0, 0))
    all_max = matrix(n, lambda i, j: n)
    winner = matrix(n, lambda i, j: n-int(j == 0))
    assert multiply(rounded(x), rounded(y)) == winner
    algebraic = matrix_error(target, all_max)
    gap = n-2*delta-2*n*epsilon
    assert algebraic == n*delta**2 + 2*n*delta*epsilon + n*n*epsilon**2
    assert matrix_error(target, winner) == algebraic + gap

    # A pair (u_i,v_i) belongs to one of nine types. Permuting external
    # coordinates simultaneously preserves the norm, trace, and sum of D.
    # Counting multinomial multiplicities audits the complete orbit reduction.
    labels = list(product((-1, 0, 1), repeat=2))
    classes = represented = runner_pairs = 0
    for coords in combinations_with_replacement(labels, n):
        multiplicity = factorial(n)
        for count in Counter(coords).values():
            multiplicity //= factorial(count)
        represented += multiplicity
        classes += 1
        left, right = zip(*coords)
        lu, rv = sum(left), sum(right)
        lp = sum(a*a for a in left)
        rq = sum(a*a for a in right)
        uv = sum(a*b for a, b in coords)
        trace = n-uv
        deficit_sum = n*n-lu*rv
        squared_norm = n*n-2*lu*rv+lp*rq
        assert 4*squared_norm >= 3*n*trace
        if squared_norm == 0:
            continue
        assert squared_norm >= n
        unshifted_cost = squared_norm-2*delta*trace
        shifted_cost = unshifted_cost-2*epsilon*deficit_sum
        assert shifted_cost >= gap
        if shifted_cost != gap:
            assert unshifted_cost >= n-2*delta+F(1, 6)
            continue
        d = matrix(n, lambda i, j: 1-left[i]*right[j])
        row_drop = any(all(d[i][j] == int(i == k) for i in range(n) for j in range(n))
                       for k in range(n))
        col_drop = any(all(d[i][j] == int(j == k) for i in range(n) for j in range(n))
                       for k in range(n))
        assert row_drop or col_drop
        runner_pairs += multiplicity
    assert classes == comb(n+8, 8) and represented == 9**n
    assert runner_pairs == 4*n
    print(f"n={n}, delta={delta}, epsilon={epsilon}, D_alg={algebraic}, "
          f"D_gauge={algebraic+gap}, gap={gap}, "
          f"{classes} classes cover {represented} rank-one substitutions.")


def check_matched_three():
    n = 3
    d = F(2, 3)
    lam = F(999, 1000)
    q, delta = lam*F(107, 36), lam*F(8, 9)
    entries = (F(992, 993), F(32, 993), F(-31, 993))
    o = matrix(n, lambda i, j: entries[(j-i) % n])
    transpose_o = matrix(n, lambda i, j: o[j][i])
    assert multiply(transpose_o, o) == matrix(n, lambda i, j: int(i == j))
    k = matrix(n, lambda i, j: q-delta*(i == j))
    l = multiply(o, k)
    assert l == matrix(n, lambda i, j: q-delta*o[i][j])
    assert multiply(matrix(n, lambda i, j: k[j][i]), k) == multiply(
        matrix(n, lambda i, j: l[j][i]), l)
    assert sum(map(sum, k)) == sum(map(sum, l))
    assert all(0 < x < n for mat in (k, l) for row in mat for x in row)

    # The unrotated pair is exactly on the one-quarter boundary before scaling.
    assert F(107, 36) == F(n, 4) + (n-1)*(d+d*d)
    assert F(8, 9) == (n-1)*d*d and lam*QUARTER < QUARTER
    # The explicit rotation gives a strict margin after taking lam < 1.
    scalar = F(10001, 10000)
    x = matrix(n, lambda i, j: scalar*(HALF+(n-1)*d*(i == j)))
    y = matrix(n, lambda i, j: lam/scalar*(HALF+d-d*o[i][j]))
    assert multiply(x, y) == l and min(map(min, x)) > HALF and min(map(min, y)) > HALF
    all_max = matrix(n, lambda i, j: n)
    assert multiply(rounded(x), rounded(y)) == all_max

    total = F(9, 17)
    u = (F(14, 85), F(31, 170), F(31, 170))
    assert sum(u) == total
    a = matrix(n, lambda i, j: (1-total)*(i == j)+u[j])
    inverse_a = matrix(n, lambda i, j: (int(i == j)-u[j])/(1-total))
    floor = [v*(q-delta*(1-v)/(1-total)) for v in u]
    x_min = [F(3, 5), QUARTER+floor[1], QUARTER+floor[2]]
    x = matrix(n, lambda i, j: a[i][j]*x_min[j]/u[j])
    y = matrix(n, lambda i, j: u[i]*(q-delta*inverse_a[i][j])/x_min[i])
    assert multiply(x, y) == k and min(map(min, x)) > HALF
    assert 0 < y[0][0] < HALF
    assert all(y[i][j] > HALF for i in range(n) for j in range(n) if (i, j) != (0, 0))
    assert multiply(rounded(x), rounded(y)) == matrix(n, lambda i, j: n-int(j == 0))

    codes = list(product((-1, 0, 1), repeat=n))
    runner = F(2079, 2000)
    for mat in (k, l):
        assert matrix_error(mat, all_max) == F(40607649, 16000000)
        best_other = None
        for left, right in product(codes, repeat=2):
            dz = matrix(n, lambda i, j: 1-left[i]*right[j])
            if not any(any(row) for row in dz):
                continue
            excess = sum(dz[i][j]**2 - 2*dz[i][j]*(n-mat[i][j])
                         for i in range(n) for j in range(n))
            best_other = excess if best_other is None else min(best_other, excess)
        assert best_other == runner
    assert matrix_error(k, multiply(rounded(x), rounded(y))) == F(57239649, 16000000)
    print(f"n=3 matched right Gram and alphabet loss 40607649/16000000; "
          f"unrotated optimum 57239649/16000000, gap {runner}.")


if __name__ == "__main__":
    for dimension in range(3, 7):
        check_dimension(dimension)
    check_matched_three()
