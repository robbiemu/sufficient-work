"""Exact rational checks of the numeric inequalities in growing.md."""
from fractions import Fraction as F
from math import factorial

def check():
    k, b, L = 2**20, 38, 12
    assert sum((F(12**i, factorial(i)) for i in range(16)), F()) > 64400
    # sqrt(2L(k+b)) <= .005 k; the ratio decreases for larger k.
    assert 2 * L * (k + b) <= (F(5, 1000) * k)**2
    assert 2 * b + 2 * L <= F(k, 1000)
    # Lower(k,1) >= .99k; square the isolated nonnegative RHS.
    assert F(k, 100) - F(L, 3) > 0
    assert 2 * L * F(99, 100) * k <= (F(k, 100) - F(L, 3))**2
    # Upper(k+b,1) <= 1.01k by a similar quadratic.
    assert F(k, 100) - b - F(L, 3) > 0
    assert 2 * L * F(101, 100) * k <= (F(k, 100) - b - F(L, 3))**2
    assert 2 * L * F(101, 100) * k <= (F(6, 1000) * k - F(2 * L, 3))**2
    assert b <= F(4, 100000) * k
    radius = (F(12, 1000) + F(4, 100000)) / F(995, 1000)
    assert radius < F(13, 1000)
    assert F(1, 400) * F(99, 100) / F(1006, 1000) > F(49, 1000)**2
    assert F(b, k + b) < F(1, 40)
    # One finite keyword representation at M=2^65536. Use integers
    # throughout. No M-row tape or enormous printed integer is needed.
    m = 65536
    M = 1 << m
    d = m.bit_length()  # ceil(log2(m+1))
    s = m - d - 6
    mu0 = M >> s
    mu1 = mu0 // 2
    assert mu1 >= 2*k and 32*(m+1) <= mu1 <= mu0 < 256*(m+1)
    assert M <= (1 << (2*s))
    assert mu1 // 8 >= 2 * m  # e^-x <= 2^-x
    print(dict(m=m, smallest_accepted_count=k, head_means=(mu0, mu1),
               recall_cap=b, dense_output_radius_lt=float(radius),
               tolerance_times_RMS_floor_gt=.049))

if __name__ == "__main__":
    check()
