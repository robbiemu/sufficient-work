#!/usr/bin/env python3
"""Replay deterministic pre-Hadamard signs and matched random choices."""

import argparse
from fractions import Fraction
from itertools import product
from math import ceil
from pathlib import Path
from time import perf_counter

import numpy as np


BITS = (2, 4)
GROUP = 16
SEEDS = (0, 1, 2)
METHODS = ("all_plus", "random_one", "best_peak_32", "best_error_32", "sequential", "dyadic")


def walsh(rows):
    """Unnormalized Sylvester transform with natural binary index order."""
    values = np.array(rows, dtype=float, copy=True)
    width = values.shape[-1]
    if width < 1 or width & (width - 1):
        raise ValueError("Walsh width must be a power of two")
    size = 1
    while size < width:
        blocks = values.reshape(-1, width // (2 * size), 2, size)
        left = blocks[:, :, 0].copy()
        right = blocks[:, :, 1].copy()
        blocks[:, :, 0] = left + right
        blocks[:, :, 1] = left - right
        size *= 2
    return values


def unit_rows(rows):
    rows = np.asarray(rows, dtype=float)
    peaks = np.max(abs(rows), axis=1, keepdims=True)
    reduced = rows / np.where(peaks == 0, 1, peaks)
    norms = np.linalg.norm(reduced, axis=1, keepdims=True)
    return reduced / np.where(norms == 0, 1, norms)


def sequential_signs(rows, temperature):
    scaled = temperature * unit_rows(rows)
    width = rows.shape[1]
    indices = np.arange(width, dtype=np.uint64)
    matrix = 1 - 2 * (np.bitwise_count(indices[:, None] & indices) % 2).astype(float)
    residual = np.prod(np.cosh(scaled), axis=1)
    partial = np.zeros_like(scaled)
    signs = np.ones(width, dtype=int)
    for column in range(width):
        factor = scaled[:, column, None] * matrix[:, column]
        residual /= np.cosh(scaled[:, column])
        plus = np.sum(residual[:, None] * np.cosh(partial + factor))
        minus = np.sum(residual[:, None] * np.cosh(partial - factor))
        if minus < plus:
            signs[column] = -1
        partial += signs[column] * factor
    return signs


def prefix_means(values):
    levels = [values]
    while levels[-1].shape[1] > 1:
        current = levels[-1]
        levels.append(current.reshape(len(current), -1, 2).mean(axis=-1))
    return list(reversed(levels))


def choose_shift(left, right, weights):
    prefix = 0
    for a, b in zip(prefix_means(left)[1:], prefix_means(right)[1:]):
        indices = np.arange(a.shape[1])
        prefix *= 2
        even = np.sum(weights[:, None] * a * b[:, indices ^ prefix])
        odd = np.sum(weights[:, None] * a * b[:, indices ^ (prefix + 1)])
        if odd < even:
            prefix += 1
    return prefix


def dyadic_signs(rows, temperature):
    scaled = temperature * unit_rows(rows)
    width = rows.shape[1]
    products = np.prod(np.cosh(scaled), axis=1)
    initial = products.sum()
    frontier = [(scaled[:, j:j + 1], np.ones(1, dtype=int)) for j in range(width)]
    while len(frontier) > 1:
        merged = []
        for (left, left_signs), (right, right_signs) in zip(frontier[::2], frontier[1::2]):
            a, b = np.cosh(left), np.cosh(right)
            outside = products / (a.mean(axis=1) * b.mean(axis=1))
            shift = choose_shift(a, b, outside)
            indices = np.arange(right.shape[1], dtype=np.uint64)
            shifted = right[:, indices ^ shift]
            character = 1 - 2 * (np.bitwise_count(indices & shift) % 2).astype(int)
            parent = np.concatenate((left + shifted, left - shifted), axis=1)
            products = outside * np.cosh(parent).mean(axis=1)
            merged.append((parent, np.r_[left_signs, right_signs * character]))
        frontier = merged
    spectrum, signs = frontier[0]
    np.testing.assert_allclose(spectrum, walsh(scaled * signs), atol=1e-11)
    assert products.sum() <= initial * (1 + 1e-11)
    return signs


def verify_squared_crest(rows, signs, bound):
    """Check the original dyadic coordinates using exact integer butterflies."""
    width = rows.shape[1]
    for row in rows:
        ratios = [float(value).as_integer_ratio() for value in row]
        denominator = max(divisor for _, divisor in ratios)
        integers = [value * (denominator // divisor) for value, divisor in ratios]
        energy = sum(value ** 2 for value in integers)
        spectrum = [value * int(sign) for value, sign in zip(integers, signs)]
        size = 1
        while size < width:
            for start in range(0, width, 2 * size):
                for index in range(start, start + size):
                    a, b = spectrum[index], spectrum[index + size]
                    spectrum[index], spectrum[index + size] = a + b, a - b
            size *= 2
        assert max(value ** 2 for value in spectrum) <= bound * energy


def relative_peaks(rotated):
    return np.max(abs(unit_rows(rotated)), axis=-1)


def relative_errors(rotated, bits, radius=None):
    levels = (1 << (bits - 1)) - 1
    rotated = unit_rows(rotated)
    rows = rotated.reshape(len(rotated), -1, GROUP)
    if radius is None:
        peak = np.max(abs(rows), axis=-1, keepdims=True)
    else:
        peak = radius * np.linalg.norm(rotated, axis=-1)[:, None, None] / np.sqrt(rotated.shape[1])
    step = np.where(peak > 0, peak / levels, 1)
    rounded = step * np.clip(np.rint(rows / step), -levels, levels)
    energy = np.sum(rows ** 2, axis=(1, 2))
    return np.sum((rounded - rows) ** 2, axis=(1, 2)) / np.where(energy == 0, 1, energy)


def check_exact_witnesses():
    def squared_error(values, signs, clipping):
        rotated = [
            Fraction(sum((-1) ** ((r & j).bit_count()) * v * s
                         for j, (v, s) in enumerate(zip(values, signs))), 2)
            for r in range(4)
        ]
        peak = max(map(abs, rotated))
        step = clipping * peak / 7
        error = sum((v - step * max(-7, min(7, round(v / step)))) ** 2 for v in rotated)
        return peak, error

    for signs in product((-1, 1), repeat=4):
        odd = signs.count(-1) % 2
        expected = (Fraction(5, 2), Fraction(1, 49)) if odd else (Fraction(7, 2), 0)
        assert squared_error((1, 1, 1, 4), signs, Fraction(1)) == expected
        clipped = Fraction(3679, 3136) if odd else Fraction(49, 64)
        assert squared_error((1, 1, 1, 4), signs, Fraction(3, 4))[1] == clipped
        held_out = squared_error((1, 1, 1, -2), signs, Fraction(1))[1]
        assert held_out == (Fraction(3, 49) if odd else Fraction(1, 196))

    for bits in range(1, 11):
        width = 1 << bits
        vector = np.zeros(width)
        vector[[0, *(1 << j for j in range(bits))]] = 1
        rng = np.random.default_rng(bits)
        for signs in rng.choice((-1, 1), size=(12, width)):
            assert np.max(abs(walsh(vector * signs))) == bits + 1

    temperature = np.sqrt(2 * np.log(128))
    for inputs in (np.ones((1, 64), dtype=int), np.full((1, 64), 1e-300), np.full((1, 64), 1e300)):
        for choose in (sequential_signs, dyadic_signs):
            signs = choose(inputs, temperature)
            verify_squared_crest(inputs, signs, ceil(temperature ** 2))


def make_bank(regime, seed, digits):
    rng = np.random.default_rng(seed)
    if regime == "digits":
        sampled = digits[rng.permutation(len(digits))[:320], :-1]
        return sampled[:64], sampled[64:]

    width = 128
    template = rng.choice((-1, 1), size=width)
    if regime == "coherent":
        calibration = template + 0.1 * rng.normal(size=(64, width))
        held_out = template + 0.1 * rng.normal(size=(256, width))
    elif regime == "shifted":
        calibration = template + 0.1 * rng.normal(size=(64, width))
        other = rng.choice((-1, 1), size=width)
        held_out = other + 0.1 * rng.normal(size=(256, width))
    else:
        calibration = rng.normal(size=(64, width))
        held_out = rng.normal(size=(256, width))
        if regime == "spiked":
            calibration[:, 0] *= 16
            held_out[:, 0] *= 16
    return calibration, held_out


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
