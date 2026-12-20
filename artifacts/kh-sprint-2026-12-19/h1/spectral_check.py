"""Exact skew example for spectral.md using fixed, hand-certified weights.

Run with python3 -B spectral_check.py. No packages required. This verifies
the two weighted matrix bounds and decoding on both inputs, without running
the general high-degree polynomial-time sampler.
"""

from fractions import Fraction as F


def skew(size):
    if size == 1:
        return [[1]]
    a = skew(size // 2)
    lower = [[-x for x in col] + list(col) for col in zip(*a)]
    return [row + row for row in a] + lower


def encode(row):
    return sum((sign == 1) << j for j, sign in enumerate(row))


def verify_hadamard(matrix):
    n = len(matrix)
    encoded = [encode(row) for row in matrix]
    for i, row in enumerate(encoded):
        for other in encoded[:i]:
            assert (row ^ other).bit_count() == n // 2


def clip(x):
    return max(F(-1), min(F(1), x))


def check(d):
    B = skew(d)
    assert d >= 100
    assert all(B[i][j] + B[j][i] == 2 * (i == j) for i in range(d) for j in range(d))
    A = [[sign if i != j else 0 for j, sign in enumerate(row)] for i, row in enumerate(B)]
    # Phi_ij for diagonal erasures is -A_ij A_ji/d.
    assert all(-A[i][j] * A[j][i] == (i != j) for i in range(d) for j in range(d))

    # Probe the first half of the diagonal with weights 2. W-I swaps
    # all-ones and the half-contrast vector and is an isometry on their
    # orthogonal complement, where Phi is scalar q.
    p, q = F(d - 1, d), -F(1, d)
    err = max(abs(p * q), q * q)
    eps = F(1, 100)
    assert err <= eps
    t = (2 * d - 1).bit_length()
    delta, ell = F(3, 100), F(3, d)
    j, h = delta / (1 - delta), delta ** (t + 1)
    J, R = sum(ell**i for i in range(1, t + 1)), ell ** (t + 1)
    # Each F_alpha = 2j J phi_alpha^T phi_alpha + 2h R e_alpha e_alpha^T.
    assert 2 * j * J * err + 2 * h * R <= eps
    assert 2 * j * J * p * p + 2 * h * R <= eps

    for sign in (-1, 1):
        C = [[x if i != k else sign for k, x in enumerate(row)] for i, row in enumerate(A)]
        verify_hadamard(C)
        answers = [C[i][i] for i in range(d // 2)]
        sigma = F(answers[0])
        assert answers == [sigma] * len(answers)
        x = F(0)
        for _ in range(t):
            u = x
            for _ in range(t):
                u = clip(p * x + u**3 / d)
            a = u**3 / d
            # Least squares in the mean and half-contrast coordinates.
            # Minimize ((1-p)v-a)^2+((1-q)w)^2+(pv+qw-(sigma-a))^2.
            m00, m01, m11 = (1 - p) ** 2 + p * p, p * q, (1 - q) ** 2 + q * q
            det = m00 * m11 - m01 * m01
            assert det > 0
            b0 = (1 - p) * a + p * (sigma - a)
            b1 = q * (sigma - a)
            v, w = (b0 * m11 - b1 * m01) / det, (m00 * b1 - m01 * b0) / det
            assert (v - sign) ** 2 + w * w <= (x - sign) ** 2 / 4
            assert clip(v + w) == clip(v - w) == sign
            x = clip(v + w)
        assert x == sign
    print(
        f"d={d} probes={d // 2} completions=2 linear_error={err} "
        f"nonlinear_error_bound<=1/100 outer_steps={t} ok"
    )


if __name__ == "__main__":
    check(128)
    check(256)
