#!/usr/bin/env python3
"""Replay the extended rank-one chart, the delta=16 competitor, and reuse loss."""

import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

from exact_gf_ternary_spectra_n3 import cross, dot, reciprocal_root_bounds, singular_upper


def one_drop_chart():
    x = tuple(tuple(F(value, 10000) for value in row)
              for row in ((22799, 5001, 10008), (5001, 33382, 5001), (-4999, 5001, 23760)))
    a, b = (3, 3, 2), (1, 1, 1)
    h, w, v = (1, -1, 0), (1, 1, -3), (1, 1, -2)
    assert tuple(sum(value > F(1, 2) for value in row) for row in x) == a
    assert all(value > F(-1, 2) for row in x for value in row)
    cofactors = (cross(x[1], x[2]), cross(x[2], x[0]), cross(x[0], x[1]))
    determinant = dot(x[0], cofactors[0])
    assert determinant
    inverse = tuple(tuple(value / determinant for value in row) for row in zip(*cofactors))
    r = F(4221, 50000)
    cosine, sine = (1 - r*r)/(1 + r*r), 2*r/(1 + r*r)
    minima = {}
    for tail in (F(81, 16), F(267, 50)):
        terms = ((9+tail, a, b), (tail*cosine, h, h), (-tail*sine, h, v),
                 (tail*sine, w, h), (tail*cosine, w, v))
        lower = [[F(0) for _ in range(3)] for _ in range(3)]
        for scalar, left, right in terms:
            lo, hi = reciprocal_root_bounds(dot(left, left)*dot(right, right))
            for i, row in enumerate(inverse):
                for j, coefficient in enumerate(right):
                    weight = scalar*dot(row, left)*coefficient
                    lower[i][j] += min(weight*lo, weight*hi)
        minimum = min(map(min, lower))
        assert minimum > F(1251, 2500)
        minima[str(tail)] = str(minimum)
    return minima


def sign_cell(constant, radical_coefficient):
    # A coefficient is constant + radical_coefficient / sqrt(73).
    values = [constant + radical_coefficient / bound for bound in (F(17, 2), F(43, 5))]
    if min(values) > F(1, 2):
        return 1
    if max(values) < F(-1, 2):
        return -1
    raise ValueError("This coefficient is not certified in a nonzero cell")


def third_profile_chart():
    z = ((1, 1, 3), (1, 1, 3), (3, 3, 1))
    x = ((3, 1, 3), (1, 3, 3), (1, 1, -1))
    k, m = (F(9, 40), F(1517, 40)), (F(27, 20), F(123, 20))
    n, ell = (F(9, 20), F(-943, 20)), (F(-9, 5), F(164, 5))
    k_plus = (k[0] + 4, k[1])
    k_minus = (k[0] - 4, k[1])
    y = ((k_plus, k_minus, m), (k_minus, k_plus, m), (n, n, ell))
    y_code = tuple(tuple(sign_cell(*entry) for entry in row) for row in y)
    x_code = tuple(tuple(1 if entry > 0 else -1 for entry in row) for row in x)
    assert tuple(tuple(dot(row, col) for col in zip(*y_code)) for row in x_code) == z
    h = (1, -1, 0)
    for i, row in enumerate(x):
        for j, column in enumerate(zip(*y)):
            # T = (9/2 - 123/(2√73)) (I - hhᵀ/2)
            #     + 41 Z/√73 + 16 hhᵀ/2, with h=(1,-1,0).
            projector = F(h[i]*h[j], 2)
            complement = F(i == j) - projector
            expected = (F(9, 2)*complement + 16*projector,
                        F(-123, 2)*complement + 41*z[i][j])
            assert tuple(dot(row, coefficients) for coefficients in zip(*column)) == expected
    assert F(17, 2)**2 < 73 < F(43, 5)**2
    assert F(350, 41)**2 < 73  # 383 - 41√73 < 33
    return {"profile": [41, 256, 0], "spectral_excess": "383 - 41 sqrt(73)"}


def remaining_profiles(census):
    candidates = set(map(tuple, ([81, 0, 0], [66, 0, 0], [49, 256, 0], [41, 256, 0])))
    profiles = {tuple(row["profile"]) for row in census["profiles"]}
    assert candidates <= profiles and len(profiles) == 1007
    bounds = {}
    for key in profiles - candidates:
        first, second, third = (singular_upper(key, i) for i in range(1, 4))
        bounds[key] = key[0] + 81 - 18*first + 32*(9 - first - second - third)
    weakest = min(bounds, key=bounds.get)
    assert bounds[weakest] == F(2089737, 62500) > 33
    return {"excluded_by_bound": len(bounds), "weakest_profile": weakest,
            "weakest_certified_excess_lower": str(bounds[weakest])}


def reuse_witness():
    directions = [(5, 1), (5, -1), (0, 1), (1, 1), (1, -1)]
    norms = [dot(vector, vector) for vector in directions]
    maximum_pair_cosine_squared = max(
        F(dot(directions[i], directions[j])**2, norms[i]*norms[j])
        for i, j in combinations(range(len(directions)), 2)
    )
    assert maximum_pair_cosine_squared == F(12, 13)**2
    gram = [[sum(F(v[i]*v[j], norm) for v, norm in zip(directions, norms))
             for j in range(2)] for i in range(2)]
    assert gram == [[F(38, 13), 0], [0, F(27, 13)]]
    assert tuple(gram[i][i] - copies for i, copies in enumerate((2, 1))) == (F(12, 13), F(14, 13))
    loss = F(0)
    for vector, norm in zip(directions, norms):
        largest = max(map(abs, vector))
        squared_error = sum(value**2 if 2*abs(value) <= largest else (largest-abs(value))**2
                            for value in vector)
        loss += F(squared_error, norm)
    assert loss == 1 - F(12, 13) == F(1, 13)
    return {"shared_gram_diagonal": ["38/13", "27/13"], "nearest_rounding_loss": str(loss),
            "pointwise_lower": "1/13"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("census", type=Path, help="JSON from exact_gf_ternary_spectra_n3.py")
    args = parser.parse_args()
    report = {
        "one_drop_chart_minimum_entry_lower_bounds": one_drop_chart(),
        "third_profile_chart": third_profile_chart(),
        "other_profiles_at_delta_16": remaining_profiles(json.loads(args.census.read_text())),
        "reuse_witness": reuse_witness(),
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
