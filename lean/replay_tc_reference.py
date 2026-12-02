#!/usr/bin/env python3
"""Compare the joint Lean replay with the independent exact arithmetic replays."""

import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from exact_gf_correlated_rounding import loss, product
from exact_tc_c4_coupled import in_range_optimum, make_alphabet, rounded
from exact_tc_gradient_observations import add, dot, norm_sq, scale


def fixed_grid():
    alphabet = make_alphabet()
    seed = (Fraction(39, 20), Fraction(13, 10), Fraction(13, 10), Fraction(39, 20))
    alphabet_loss, attainable_loss = in_range_optimum(seed, alphabet)
    by_pair = sorted((u, v, z) for z, pairs in alphabet.items() for u, v in pairs)
    products = [",".join(map(str, z)) for _, _, z in by_pair]
    negative_tie, positive_tie, _, _ = rounded((-Fraction(1, 2), Fraction(1, 2), 0, 0))
    fields = (len(by_pair), len(alphabet), alphabet_loss, attainable_loss, "true", negative_tie,
              positive_tie)
    return fields, products


def gradient_selection():
    direction = (1, 2)
    gaps = []
    normalizers = []
    for r in (-1, 1):
        a = add((1, 0), scale(r, (0, 1)))
        b = add((-1, 0), scale(r, (0, -1)))
        gaps.append(dot(a, direction) - dot(b, direction))
        normalizers.extend(norm_sq(g) * norm_sq(direction) for g in (a, b))
    return *gaps, *normalizers


def validate_adjacent_law(factor, law):
    if sum(mass for _, mass in law) != 1 or any(mass < 0 for _, mass in law):
        raise ArithmeticError("Incorrect factor probabilities")
    for i, row in enumerate(factor):
        for j, entry in enumerate(row):
            allowed = {0, 1} if entry > 0 else {-1, 0} if entry < 0 else {0}
            if any(code[i][j] not in allowed for code, _ in law):
                raise ArithmeticError("Invalid adjacent support")
            mean = sum(mass * code[i][j] for code, mass in law)
            if mean != min(1, max(-1, entry)):
                raise ArithmeticError("Incorrect clipped marginals")


def gauge_floors():
    t = Fraction(7, 16)
    s = 1 - t
    x = [[Fraction(49, 95), -Fraction(17, 95)], [1, -1]]
    y = [[1 + t, 1], [1, t]]
    target = [[s, t], [t, s]]
    if product(x, y) != target:
        raise ArithmeticError("Incorrect nested witness factorization")
    left = (([[1, -1], [1, -1]], Fraction(17, 95)),
            ([[1, 0], [1, -1]], Fraction(32, 95)),
            ([[0, 0], [1, -1]], Fraction(46, 95)))
    right = (([[1, 1], [1, 0]], s), ([[1, 1], [1, 1]], t))
    validate_adjacent_law(x, left)
    validate_adjacent_law(y, right)
    risk = sum(p * q * loss(target, product(u, v)) for u, p in left for v, q in right)
    limiting_risk = 4 * t**2 + 2 * (1 - 2 * t) * t / s
    assert risk == Fraction(91, 95) < limiting_risk == Fraction(553, 576)
    invalid_law = (([[1, 0], [0, 0]], Fraction(1, 2)), ([[-1, 0], [0, 0]], Fraction(1, 2)))
    try:
        validate_adjacent_law([[0, 0], [0, 0]], invalid_law)
    except ArithmeticError as error:
        if str(error) != "Invalid adjacent support":
            raise
        return risk, limiting_risk, "true", "false"
    raise ArithmeticError("Reference accepted nonadjacent codes at zero")


def main():
    fixed_fields, products = fixed_grid()
    expected = {"C": fixed_fields, "T": gradient_selection(), "GF": gauge_floors()}
    traces = sys.stdin.read().splitlines()
    if len(traces) != len(expected):
        raise SystemExit(f"Expected {len(expected)} replay lines, received {len(traces)}")
    for (name, fields), line in zip(expected.items(), traces):
        actual = line.split("\t")
        if name == "C":
            actual_products = actual.pop().split(";")
            if len(actual_products) != len(products):
                raise SystemExit(f"C expected {len(products)} products, received {len(actual_products)}")
            for i, (got, want) in enumerate(zip(actual_products, products)):
                if got != want:
                    raise SystemExit(f"C mismatch at factor pair {i}: expected {want}, received {got}")
        want = list(map(str, (name, *fields)))
        if actual != want:
            raise SystemExit(f"{name} replay mismatch: expected {want!r}, received {actual!r}")
    print("Exact Lean and Python replays agree for C, T, and GaugeFloors.")


if __name__ == "__main__":
    main()
