#!/usr/bin/env python3
"""Compare the Lean manuscript replay with the independent exact research replays."""

import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from exact_gf_correlated_rounding import check_between_factor_witness
from exact_tc_c4_coupled import in_range_optimum, make_alphabet
from exact_tc_gradient_observations import add, dot, norm_sq, scale


def fixed_grid():
    alphabet = make_alphabet()
    seed = (Fraction(39, 20), Fraction(13, 10), Fraction(13, 10), Fraction(39, 20))
    alphabet_loss, attainable_loss = in_range_optimum(seed, alphabet)
    return sum(map(len, alphabet.values())), len(alphabet), alphabet_loss, attainable_loss, "true"


def gradient_selection():
    direction = (1, 2)
    gaps = []
    for r in (-1, 1):
        a = add((1, 0), scale(r, (0, 1)))
        b = add((-1, 0), scale(r, (0, -1)))
        gaps.append(dot(a, direction) - dot(b, direction))
        squared_denominator = norm_sq(a) * norm_sq(direction)
        assert squared_denominator == norm_sq(b) * norm_sq(direction)
    return *gaps, squared_denominator


def gauge_floors():
    # The independent reference verifies the law, both risks, and their ordering.
    check_between_factor_witness()
    return Fraction(91, 95), Fraction(553, 576), "true"


def main():
    expected = {
        "C": fixed_grid(),
        "T": gradient_selection(),
        "GF": gauge_floors(),
    }
    lines = ["\t".join(map(str, (name, *fields))) for name, fields in expected.items()]
    actual = sys.stdin.read().splitlines()
    if actual != lines:
        raise SystemExit(f"Lean replay mismatch\nExpected {lines!r}\nReceived {actual!r}")
    print("Exact Lean and Python replays agree for C, T, and GaugeFloors.")


if __name__ == "__main__":
    main()
