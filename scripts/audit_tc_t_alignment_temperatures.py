#!/usr/bin/env python3
"""Exact temperature-moment fixtures using signed polynomial multiplicities."""

import itertools
import json
from fractions import Fraction


def coefficient_list(roots):
    coefficients = [1]
    for root in roots:
        expanded = [0] * (len(coefficients) + 1)
        for i, coefficient in enumerate(coefficients):
            expanded[i] -= root.numerator * coefficient
            expanded[i + 1] += root.denominator * coefficient
        coefficients = expanded
    return coefficients


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def fixture(base):
    temperatures = [-1, 2, 3]
    roots = [Fraction(1), Fraction(1)] + [base ** t for t in temperatures]
    coefficients = coefficient_list(roots)
    # Pad the two fixed validation groups at both endpoint levels.
    high = [max(0, c) for c in coefficients]
    low = [max(0, -c) for c in coefficients]
    for data in [high, low]:
        data[0] += 1
        data[-1] += 1
    nlevels = len(coefficients)
    levels = list(range(nlevels))
    assert sum(high) == sum(low)
    assert dot(levels, high) == dot(levels, low)
    for temperature in temperatures:
        mass = [base ** (temperature * j) for j in levels]
        assert dot(mass, high) == dot(mass, low)
    # Every row quantity below is independently computed from the two histograms.
    masses = [base ** j for j in levels]
    a_high, a_low = dot(masses, high), dot(masses, low)
    A, K, width = a_high + a_low, a_high - a_low, sum(high) + sum(low)
    assert K == dot(masses, coefficients) > 0
    assert width % 2 == 0
    tau = Fraction(1, 2) - width / A
    gap = K / (6 * A)
    cases = 0
    for n in [4, 8]:
        S = n + 2
        C = width * S
        for word in itertools.product([-1, 1], repeat=n):
            joint_mass = 0
            for sign in (1, -1) + word:
                h, l = (a_high, a_low) if sign == 1 else (a_low, a_high)
                joint_mass += 3 * h + l
            zc = A * S
            zv = 2 * width * S
            # Anchor labels are distinct, A[y_v] = B[y] = 1.
            s = C * (joint_mass / (zc * zv) - 1 / zc - Fraction(1, zv))
            assert s == tau + K * sum(word) / (2 * A * S)
            if abs(sum(word)) == n // 2:
                assert abs(s - tau) >= gap
            cases += 1
    return {"base": str(base), "signed_multiplicities": coefficients,
            "matched_temperatures": temperatures, "rows_per_block": width,
            "maximum_candidate_mass": str(masses[-1]), "A": str(A), "K": str(K),
            "cutoff": str(tau), "uniform_raw_margin": str(gap), "words": cases}


if __name__ == "__main__":
    result = [fixture(Fraction(2)), fixture(Fraction(6, 5))]
    assert result[0]["uniform_raw_margin"] == "1/461"
    # e > 1 + 1 + 1/2. This exact bound suffices to place the second
    # fixture inside [0,1] in natural-log units.
    assert Fraction(result[1]["maximum_candidate_mass"]) < Fraction(5, 2)
    print(json.dumps(result, indent=2))
