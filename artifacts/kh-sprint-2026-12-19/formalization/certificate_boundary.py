"""A feasible mask can fail the rounded H1 certificate. Standard library only."""

from fractions import Fraction
from itertools import product
from math import isqrt


def log_bounds():
    # lambda^2 = 2 log(32) = 20 atanh(1/3). Terms after degree 13
    # start at 1/(15 * 3^15) and successive ratios are below 1/9.
    lo = 20 * sum(Fraction(1, k * 3**k) for k in range(1, 14, 2))
    return lo, lo + 20 * Fraction(1, 15 * 3**15) * Fraction(9, 8)


def peak(rows, x, mask):
    return max(abs(sum(a * v * b for a, v, b in zip(row, x, mask, strict=True)))
               for row in rows)


def check():
    d = 8
    rows = [tuple((-1)**(i & j).bit_count() for j in range(d)) for i in range(d)]
    x = (5,) * 7 + (12,)
    energy = sum(v * v for v in x)
    lo, hi = log_bounds()

    # Prove the ceiling in Certificate.Grid by squaring positive sides.
    q = 930
    assert 0 < (Fraction(q - 1, 32*d) - 1)**2 < lo < hi < (Fraction(q, 32*d) - 1)**2
    cells = tuple(isqrt((q*v)**2 // energy) for v in x)
    assert cells == (260,) * 7 + (624,)

    rejected = set()
    for mask in product((-1, 1), repeat=d):
        assert Fraction(peak(rows, x, mask)**2, energy) < lo
        threshold_test = Fraction(peak(rows, cells, mask) + d, q)**2
        assert threshold_test < lo or hi < threshold_test
        if hi < threshold_test:
            rejected.add(mask)
    signed_rows = set(rows) | {tuple(-v for v in row) for row in rows}
    assert rejected == signed_rows and len(rejected) == 16
    print("All 256 masks meet the peak bound. Exactly the 16 signed rows fail the certificate.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()
