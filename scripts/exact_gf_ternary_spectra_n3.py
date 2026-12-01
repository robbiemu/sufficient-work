#!/usr/bin/env python3
"""Enumerate the exact squared-singular-value profiles of 3×3 ternary products.

Run: python3 scripts/exact_gf_ternary_spectra_n3.py > spectra.json
"""

import json
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
from math import isqrt


ALPHABET = (-1, 0, 1)
COORDINATES = range(3)
SINGULAR_GRID = 10**6


def normalize_sign(vector):
    for value in vector:
        if value:
            return vector if value > 0 else tuple(-entry for entry in vector)
    return vector


def transform(vector, permutation, signs):
    return tuple(signs[i] * vector[permutation[i]] for i in COORDINATES)


def first_factor_representatives(projective_vectors, unordered_triples):
    # U → L U Q, V → Qᵀ V R preserves the spectrum. L and R act
    # independently on the rows of U and columns of V. After sorting
    # sign-normalized U rows, only the common column action Q remains.
    transformations = [
        {
            vector: normalize_sign(transform(vector, permutation, signs))
            for vector in projective_vectors
        }
        for permutation in permutations(COORDINATES)
        for signs in product((-1, 1), repeat=3)
    ]
    return [
        rows
        for rows in unordered_triples
        if all(
            rows <= tuple(sorted(action[row] for row in rows))
            for action in transformations
        )
    ]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def cross(x, y):
    return (
        x[1] * y[2] - x[2] * y[1],
        x[2] * y[0] - x[0] * y[2],
        x[0] * y[1] - x[1] * y[0],
    )


def profile(columns):
    x, y, z = columns
    xy, xz, yz = cross(x, y), cross(x, z), cross(y, z)
    return (
        dot(x, x) + dot(y, y) + dot(z, z),
        dot(xy, xy) + dot(xz, xz) + dot(yz, yz),
        dot(xy, z) ** 2,
    )


def singular_count_above(profile_key, bound):
    """Count singular values strictly above bound / SINGULAR_GRID."""
    # The shifted characteristic polynomial of ZᵀZ has only real roots.
    # Consequently its sign variations equal its positive-root count.
    a, b, c = profile_key
    numerator, denominator = bound**2, SINGULAR_GRID**2
    coefficients = (
        1,
        3*numerator - a*denominator,
        3*numerator**2 - 2*a*numerator*denominator + b*denominator**2,
        numerator**3 - a*numerator**2*denominator
        + b*numerator*denominator**2 - c*denominator**3,
    )
    signs = [coefficient > 0 for coefficient in coefficients if coefficient]
    return sum(left != right for left, right in zip(signs, signs[1:]))


def singular_upper(profile_key, index):
    if singular_count_above(profile_key, 0) < index:
        return 0
    lower, upper = 0, 9*SINGULAR_GRID
    while upper - lower > 1:
        middle = (upper + lower) // 2
        if singular_count_above(profile_key, middle) < index:
            upper = middle
        else:
            lower = middle
    return F(upper, SINGULAR_GRID)


def certify_saturated_ray(representatives):
    maximum, first, second = (81, 0, 0), (66, 0, 0), (49, 256, 0)
    assert {maximum, first, second} <= representatives.keys()
    tail = F(81, 16)
    alternatives = {}
    for key in representatives.keys() - {maximum, first, second}:
        leading, middle, smallest = [singular_upper(key, i) for i in (1, 2, 3)]
        alternatives[key] = key[0] + 81 - 18*leading + 2*tail*(9 - leading - middle - smallest)
    weakest_profile, weakest_bound = min(alternatives.items(), key=lambda item: item[1])
    assert weakest_bound == F(102169231, 8000000)
    assert weakest_bound > F(1277, 100) and F(37, 9)**2 < 17
    # Every excess is nondecreasing in the tail parameter by the nuclear
    # norm bound. The constant second branch has excess 49 - 9√17 < 12.
    return {
        "saturated_tail_start": str(tail),
        "retained_competitors": len(alternatives),
        "weakest_profile": weakest_profile,
        "certified_endpoint_excess_lower": str(weakest_bound),
        "two_retained_branches": [first, second],
    }


def reciprocal_root_bounds(square):
    scaled_square = square * SINGULAR_GRID**2
    lower = isqrt(scaled_square)
    upper = lower + (lower**2 != scaled_square)
    return F(SINGULAR_GRID, upper), F(SINGULAR_GRID, lower)


def certify_first_chart():
    x = tuple(tuple(F(v, 100) for v in row)
              for row in ((226, 51, 100), (51, 326, 51), (-49, 51, 234)))
    a, b = (3, 3, 2), (1, 1, 1)
    h, w, v = (1, -1, 0), (1, 1, -3), (1, 1, -2)
    for basis in ((a, h, w), (b, h, v)):
        assert all(dot(left, right) == 0
                   for i, left in enumerate(basis) for right in basis[i + 1:])
    cofactors = (cross(x[1], x[2]), cross(x[2], x[0]), cross(x[0], x[1]))
    determinant = dot(x[0], cofactors[0])
    assert determinant
    inverse = tuple(tuple(value/determinant for value in row) for row in zip(*cofactors))
    parameter = F(17, 200)
    cosine = (1 - parameter**2)/(1 + parameter**2)
    sine = 2*parameter/(1 + parameter**2)
    assert cosine**2 + sine**2 == 1
    lower_endpoints = {}
    for tail in (F(81, 16), F(41, 8)):
        components = (
            ((9 + tail), a, b), (tail*cosine, h, h), (-tail*sine, h, v),
            (tail*sine, w, h), (tail*cosine, w, v),
        )
        lower = [[F(0) for _ in COORDINATES] for _ in COORDINATES]
        for scalar, left, right in components:
            lo, hi = reciprocal_root_bounds(dot(left, left) * dot(right, right))
            for i, row in enumerate(inverse):
                for j, coordinate in enumerate(right):
                    coefficient = scalar * dot(row, left) * coordinate
                    lower[i][j] += min(coefficient * lo, coefficient * hi)
        least_entry = min(min(row) for row in lower)
        assert least_entry > F(1, 2)
        lower_endpoints[str(tail)] = str(least_entry)
    assert tuple(sum(value > F(1, 2) for value in row) for row in x) == a
    assert all(value >= F(-1, 2) for row in x for value in row)
    return lower_endpoints


def main():
    projective_vectors = sorted(
        {normalize_sign(vector) for vector in product(ALPHABET, repeat=3)}
    )
    unordered_triples = list(combinations_with_replacement(projective_vectors, 3))
    u_representatives = first_factor_representatives(projective_vectors, unordered_triples)

    representatives = {}
    for u in u_representatives:
        products = {
            vector: tuple(dot(row, vector) for row in u)
            for vector in projective_vectors
        }
        for v_columns in unordered_triples:
            spectrum = profile(tuple(products[column] for column in v_columns))
            if spectrum not in representatives:
                representatives[spectrum] = (u, tuple(zip(*v_columns)))

    assert len(u_representatives) == 58 and len(unordered_triples) == 560
    assert len(representatives) == 1007
    report = {
        "dimension": 3,
        "alphabet": ALPHABET,
        "profile_order": ["frobenius_squared", "minor_squares_sum", "determinant_squared"],
        "u_orbits": len(u_representatives),
        "v_column_orbits": len(unordered_triples),
        "candidate_pairs": len(u_representatives) * len(unordered_triples),
        "profile_count": len(representatives),
        "saturated_ray_certificate": certify_saturated_ray(representatives),
        "first_aligned_chart_minimum_entry_lower_bounds": certify_first_chart(),
        "profiles": [
            {"profile": spectrum, "u": u, "v": v}
            for spectrum, (u, v) in sorted(representatives.items())
        ],
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
