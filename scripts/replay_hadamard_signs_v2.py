#!/usr/bin/env python3
"""Replay shared Walsh sign selection with an exact stored-input crest audit."""

import argparse
from fractions import Fraction
from math import ceil
from pathlib import Path
from time import perf_counter

import numpy as np

from replay_hadamard_signs import (
    BITS,
    METHODS,
    SEEDS,
    check_exact_witnesses,
    dyadic_signs,
    make_bank,
    relative_errors,
    relative_peaks,
    sequential_signs,
    unit_rows,
    walsh,
)


def stored_value_ratio(value):
    if isinstance(value, (int, np.integer)):
        return int(value), 1
    if isinstance(value, (float, np.floating)):
        return value.as_integer_ratio()
    raise TypeError("Expected an integer or a binary floating-point value")


def verify_squared_crest(rows, signs, bound):
    """Raise AssertionError if a stored row exceeds the squared-crest bound.

    Rows contain integers or finite binary floats. The bound can also be a
    Fraction. Coordinate conversion, Walsh butterflies, and comparison all
    preserve the exact stored values.
    """
    if rows.ndim != 2:
        raise ValueError("Expected an array of rows")
    width = rows.shape[1]
    if width < 1 or width & (width - 1):
        raise ValueError("Walsh width must be a positive power of two")
    signs = np.asarray(signs)
    if signs.shape != (width,) or not np.isin(signs, (-1, 1)).all():
        raise ValueError("Expected one sign in {-1, 1} per coordinate")
    signs = [int(sign) for sign in signs]
    if isinstance(bound, Fraction):
        bound_num, bound_den = bound.numerator, bound.denominator
    else:
        bound_num, bound_den = stored_value_ratio(bound)
    if bound_num < 0:
        raise ValueError("The squared-crest bound must be nonnegative")

    for index, row in enumerate(rows):
        ratios = [stored_value_ratio(value) for value in row]
        denominator = max(den for _, den in ratios)
        integers = [num * (denominator // den) for num, den in ratios]
        energy = sum(value ** 2 for value in integers)
        spectrum = [value * sign for value, sign in zip(integers, signs)]
        size = 1
        while size < width:
            for start in range(0, width, 2 * size):
                for j in range(start, start + size):
                    left, right = spectrum[j], spectrum[j + size]
                    spectrum[j], spectrum[j + size] = left + right, left - right
            size *= 2
        if max(value ** 2 for value in spectrum) * bound_den > bound_num * energy:
            raise AssertionError(f"Row {index} exceeds the squared-crest bound")


def check_stored_input_audit():
    for dtype, exponent in ((np.int64, 54), (np.uint64, 62), (object, 80)):
        a = 1 << exponent
        values = [a, a, a, 3 * a, a, a, a, 3 * a]
        signs = [1] * len(values)
        verify_squared_crest(np.asarray([values], dtype=dtype), signs, 6)
        values[0] += 1
        rows = np.asarray([values], dtype=dtype)
        try:
            verify_squared_crest(rows, signs, 6)
        except AssertionError:
            pass
        else:
            raise AssertionError(f"Accepted an out-of-bound stored integer row ({dtype})")
        # The explicitly rounded float array stores a row exactly at the bound.
        verify_squared_crest(rows.astype(np.float64), signs, Fraction(6))

    for dtype in (np.float16, np.float32, np.float64, np.longdouble):
        subnormal = np.nextafter(dtype(0), dtype(1))
        rows = np.asarray([[subnormal, subnormal]], dtype=dtype)
        verify_squared_crest(rows, [1, 1], Fraction(2))


def compare(regime, seed, digits):
    calibration, held_out = make_bank(regime, seed, digits)
    calibration_unit, held_out_unit = unit_rows(calibration), unit_rows(held_out)
    rng = np.random.default_rng(401 + seed)
    width = calibration.shape[1]
    temperature = np.sqrt(2 * np.log(2 * len(calibration) * width))

    begin = perf_counter()
    sampled = rng.choice((-1, 1), size=(32, width))
    peak = []
    distortion = []
    for signs in sampled:
        rotated = walsh(calibration_unit * signs) / np.sqrt(width)
        peak.append(np.max(relative_peaks(rotated)))
        distortion.append(np.mean(relative_errors(rotated, bits=4)))
    sample_time = perf_counter() - begin
    methods = {
        "all_plus": (np.ones(width, dtype=int), 0, 0),
        "random_one": (sampled[0], 0, 0),
        "best_peak_32": (sampled[np.argmin(peak)], sample_time, 0),
        "best_error_32": (sampled[np.argmin(distortion)], sample_time, 0),
    }
    for name, selection in (("sequential", sequential_signs), ("dyadic", dyadic_signs)):
        begin = perf_counter()
        signs = selection(calibration, temperature)
        elapsed = perf_counter() - begin
        peak_limit = temperature / np.sqrt(width)
        assert np.max(relative_peaks(walsh(calibration_unit * signs))) <= peak_limit + 1e-10
        begin = perf_counter()
        verify_squared_crest(calibration, signs, ceil(temperature ** 2))
        methods[name] = (signs, elapsed, perf_counter() - begin)

    for name in METHODS:
        signs, elapsed, audit = methods[name]
        training = walsh(calibration_unit * signs) / np.sqrt(width)
        testing = walsh(held_out_unit * signs) / np.sqrt(width)
        yield (
            np.max(relative_peaks(training)), np.quantile(relative_peaks(testing), 0.95),
            *(np.mean(relative_errors(testing, bits)) for bits in BITS),
            np.mean(relative_errors(testing, bits=4, radius=3.0)), elapsed, audit,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, help="optional scikit-learn digits.csv.gz")
    args = parser.parse_args()
    digits = np.loadtxt(args.digits, delimiter=",") if args.digits else None
    check_exact_witnesses()
    check_stored_input_audit()
    regimes = ["coherent", "shifted", "isotropic", "spiked"]
    if digits is not None:
        regimes.append("digits")
    print("regime,method,calibration_max_peak,heldout_p95_peak,heldout_nmse_2bit,"
          "heldout_nmse_4bit,heldout_nmse_fixed_clipping_4bit,median_selection_ms,median_exact_audit_ms")
    for regime in regimes:
        trials = np.array([list(compare(regime, seed, digits)) for seed in SEEDS])
        for index, method in enumerate(METHODS):
            stats = trials[:, index]
            averages = ",".join(f"{value:.6f}" for value in stats[:, :-2].mean(axis=0))
            selection, audit = 1000 * np.median(stats[:, -2:], axis=0)
            print(f"{regime},{method},{averages},{selection:.4f},{audit:.4f}")


if __name__ == "__main__":
    main()
