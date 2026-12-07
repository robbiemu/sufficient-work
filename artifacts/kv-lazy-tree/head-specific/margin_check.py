"""Exact integer-power checks for positions in all mantissa cells and both drift endpoints."""

from fractions import Fraction as F
from math import ceil, floor
import json


def entry(t, j):
    target = t**t << (j + 1)
    lo, hi = t, 2*t
    while lo < hi:
        mid = (lo + hi) // 2
        if mid**t < target:
            lo = mid + 1
        else:
            hi = mid
    assert (lo-1)**t < target <= lo**t
    return lo


def two_exp_le(z, rational_bound):
    return F(2)**z.numerator <= rational_bound**z.denominator


def rational_le_two_exp(rational_bound, z):
    return rational_bound**z.denominator <= F(2)**z.numerator


def main():
    coverage = 0
    specs = []
    for epsilon in (F(1), F(3, 4), F(1, 2), F(1, 3), F(1, 8)):
        t = ceil(8 / epsilon)
        bins = tuple(entry(t, j) for j in range(t))
        L = -5
        factor = F(2)**L * (1 + F(1, 2*t)) / t
        for exponent in (-5, -1, 0, 2, 5):
            for j in range(t):
                for within in range(4):
                    anchor_score = exponent + F(4*j + within, 4*t)
                    lower = floor(anchor_score)
                    cell = floor(t*(anchor_score-lower))
                    assert (lower, cell) == (exponent, j)
                    rate = bins[cell] << (lower-L)
                    upper = rate * factor
                    for drift in (-F(1, 2*t), F(0), F(1, 2*t)):
                        truth = anchor_score + drift
                        assert two_exp_le(truth, upper)
                        assert rational_le_two_exp(upper / (1+epsilon), truth)
                        coverage += 1
        specs.append({'epsilon': str(epsilon), 'table_entries': t})
    print(json.dumps({'exact_rowwise_inequalities_tested': coverage,
                      'precisions': specs}, indent=2))


if __name__ == '__main__':
    main()
