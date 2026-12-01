#!/usr/bin/env python3
"""Independently enclose one frozen-head softmax-gradient cutoff in real arithmetic."""

import argparse
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
import json
from pathlib import Path

import numpy as np


DOWN = Context(prec=50, rounding=ROUND_FLOOR)
UP = Context(prec=50, rounding=ROUND_CEILING)
NEAREST = Context(prec=50)
ZERO = Decimal(0)


def add(a, b):
    return DOWN.add(a[0], b[0]), UP.add(a[1], b[1])


def subtract(a, b):
    return DOWN.subtract(a[0], b[1]), UP.subtract(a[1], b[0])


def multiply(a, b):
    return (
        min(DOWN.multiply(x, y) for x in a for y in b),
        max(UP.multiply(x, y) for x in a for y in b),
    )


def dot_intervals(rows, feature, bias=None):
    """Outward FP64 sum enclosure for finite f32 products with no underflow."""
    sums, errors = [], []
    terms = feature.size + int(bias is not None)
    rounding_budget = 4 * terms * np.finfo(np.float64).eps
    if rounding_budget >= 0.01:
        raise ValueError("Dot product exceeds the supported rounding budget")
    for start in range(0, len(rows), 2048):
        block = rows[start:start + 2048].astype(np.float64)
        products = block * feature.astype(np.float64)
        center = products.sum(axis=1)
        absolute = np.abs(products).sum(axis=1)
        if bias is not None:
            center += bias[start:start + len(block)]
            absolute += np.abs(bias[start:start + len(block)])
        sums.append(center)
        errors.append(np.nextafter(rounding_budget * absolute, np.inf))
    center, error = np.concatenate(sums), np.concatenate(errors)
    return np.nextafter(center - error, -np.inf), np.nextafter(center + error, np.inf)


def exponentials(bounds):
    lower, upper = bounds
    anchor = Decimal.from_float(float(upper.max()))
    for lo, hi in zip(lower, upper):
        x = DOWN.subtract(Decimal.from_float(float(lo)), anchor)
        y = UP.subtract(Decimal.from_float(float(hi)), anchor)
        # Decimal.exp is correctly rounded to nearest. One outward neighbor
        # on each side encloses the exact transcendental endpoint.
        yield max(ZERO, NEAREST.next_minus(NEAREST.exp(x))), NEAREST.next_plus(NEAREST.exp(y))


def interval_sum(intervals):
    total = (ZERO, ZERO)
    for interval in intervals:
        total = add(total, interval)
    return total


def joint_mass(candidate, validation):
    return interval_sum(
        (DOWN.multiply(x[0], y[0]), UP.multiply(x[1], y[1]))
        for x, y in zip(candidate, validation)
    )


def audit(weights, bias, candidate, validation, label, val_label, cutoff):
    x = list(exponentials(dot_intervals(weights, candidate, bias)))
    v = list(exponentials(dot_intervals(weights, validation, bias)))
    zx, zv = interval_sum(x), interval_sum(v)
    denominator = multiply(zx, zv)
    numerator = subtract(joint_mass(x, v), multiply(x[val_label], zv))
    numerator = subtract(numerator, multiply(v[label], zx))
    if label == val_label:
        numerator = add(numerator, denominator)
    hlo, hhi = dot_intervals(candidate[None, :], validation)
    inner = Decimal.from_float(float(hlo[0])), Decimal.from_float(float(hhi[0]))
    if bias is not None:
        inner = add(inner, (Decimal(1), Decimal(1)))
    numerator = multiply(inner, numerator)
    margin = subtract(numerator, multiply((cutoff, cutoff), denominator))
    if denominator[0] <= ZERO:
        raise ArithmeticError("A normalized score requires positive denominator")
    score = (
        min(DOWN.divide(a, b) for a in numerator for b in denominator),
        max(UP.divide(a, b) for a in numerator for b in denominator),
    )
    return {
        "score_interval": list(map(str, score)),
        "scaled_margin_interval": list(map(str, margin)),
        "decision": "accept" if margin[0] > ZERO else "reject" if margin[1] <= ZERO else "undecided",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace", type=Path)
    parser.add_argument("--candidate", type=int, default=169)
    parser.add_argument("--query", type=int, default=2)
    parser.add_argument("--cutoff", type=Decimal, default=ZERO)
    args = parser.parse_args()
    with np.load(args.trace, allow_pickle=False) as trace:
        weights = trace["W"]
        bias = trace["b"] if "b" in trace else None
        candidate = trace["candidate_h"][args.candidate]
        validation = trace["validation_h"][args.query]
        label = int(trace["candidate_labels"][args.candidate])
        val_label = int(trace["validation_labels"][args.query])
    arrays = [weights, candidate, validation] + ([] if bias is None else [bias])
    if any(x.dtype != np.float32 or not np.isfinite(x).all() for x in arrays):
        raise ValueError("Expected finite stored float32 inputs")
    result = audit(weights, bias, candidate, validation, label, val_label, args.cutoff)
    print(json.dumps({
        "trace": args.trace.name, "classes": len(weights), "width": len(candidate),
        "candidate": args.candidate, "query": args.query, "label": label,
        "validation_label": val_label, "cutoff": str(args.cutoff), **result,
    }, indent=2))


if __name__ == "__main__":
    main()
