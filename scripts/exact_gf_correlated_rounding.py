#!/usr/bin/env python3
"""Exact small fixed-factor oracle for marginal-preserving, clipped ternary rounding.

With two rational square factors, enumerate all joint outcomes. Solve the finite
multi-marginal LP by primal simplex with rational arithmetic and Bland's rule.
An independent routine checks the primal, dual, and all pointwise inequalities.
Inputs are JSON with X and Y matrices (integers, rational strings, or decimals).
Run without arguments to replay the examples.
"""

import argparse
import json
from fractions import Fraction as F
from itertools import accumulate
from math import prod
from pathlib import Path


def product(x, y):
    return [[sum(a * b for a, b in zip(row, col)) for col in zip(*y)] for row in x]


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


def loss(target, output):
    return sum((a - b) ** 2 for row, other in zip(target, output) for a, b in zip(row, other))


def inverse(matrix):
    n = len(matrix)
    work = [
        [F(value) for value in row] + [F(i == j) for j in range(n)]
        for i, row in enumerate(matrix)
    ]
    for j in range(n):
        pivot = next((i for i in range(j, n) if work[i][j]), None)
        if pivot is None:
            raise ValueError("Singular matrix")
        work[j], work[pivot] = work[pivot], work[j]
        scale = work[j][j]
        work[j] = [v / scale for v in work[j]]
        for i, row in enumerate(work):
            if i != j and row[j]:
                multiplier = row[j]
                work[i] = [a - multiplier * b for a, b in zip(row, work[j])]
    return [row[n:] for row in work]


def feature(mask, n_active):
    return [1] + [(mask >> bit) & 1 for bit in range(n_active)]


def affine_values(coefficients):
    """Evaluate every binary mask, with its bit-0 entry first."""
    values = [coefficients[0]]
    for coefficient in coefficients[1:]:
        values += [value + coefficient for value in values]
    return values


def minimize(probabilities, costs):
    m = len(probabilities)
    rhs = [F(1), *probabilities]
    # Nested endpoint events give a feasible square basis, even at ties.
    order = sorted(range(m), key=lambda i: -probabilities[i])
    basis = [0, *accumulate((1 << bit for bit in order), int.__or__)]
    pivots = 0
    while True:
        basis_matrix = list(zip(*(feature(mask, m) for mask in basis)))
        inv_basis = inverse(basis_matrix)
        weights = [dot(row, rhs) for row in inv_basis]
        if any(weight < 0 for weight in weights):
            raise ArithmeticError("The simplex basis is infeasible")
        basis_costs = [costs[mask] for mask in basis]
        dual = [dot(basis_costs, col) for col in zip(*inv_basis)]
        trial_values = affine_values(dual)
        entering = next((j for j, value in enumerate(trial_values) if value > costs[j]), None)
        if entering is None:
            return {j: mass for j, mass in zip(basis, weights) if mass}, dual, pivots
        col = feature(entering, m)
        direction = [dot(row, col) for row in inv_basis]
        _, _, leaving = min(
            (weight / d, basis[i], i)
            for i, (weight, d) in enumerate(zip(weights, direction))
            if d > 0
        )
        basis[leaving] = entering
        pivots += 1


def verify(probabilities, costs, support, dual):
    m = len(probabilities)
    if any(mass < 0 for mass in support.values()) or sum(support.values()) != 1:
        raise ArithmeticError("Incorrect joint masses")
    for bit, probability in enumerate(probabilities):
        if sum(mass for mask, mass in support.items() if (mask >> bit) & 1) != probability:
            raise ArithmeticError("Incorrect singleton marginal")
    for mask, cost in enumerate(costs):
        if dot(feature(mask, m), dual) > cost:
            raise ArithmeticError("Dual inequality fails")
    primal = sum(mass * costs[mask] for mask, mass in support.items())
    if primal != dot([F(1), *probabilities], dual):
        raise ArithmeticError("Primal and dual values differ")
    return primal


def solve(x, y):
    x, y = ([[F(v) for v in row] for row in matrix] for matrix in (x, y))
    n = len(x)
    if not n or len(y) != n or any(len(row) != n for row in x + y):
        raise ValueError("X and Y must be square matrices of the same positive order")
    inverse(x)
    inverse(y)
    target = product(x, y)
    entries = [v for row in x + y for v in row]
    signs = [(v > 0) - (v < 0) for v in entries]
    probabilities = [min(abs(v), F(1)) for v in entries]
    active = [i for i, p in enumerate(probabilities) if 0 < p < 1]
    active_prob = [probabilities[i] for i in active]
    fixed = [sign if p == 1 else 0 for sign, p in zip(signs, probabilities)]

    def decode(mask):
        values = fixed.copy()
        for bit, i in enumerate(active):
            if (mask >> bit) & 1:
                values[i] = signs[i]
        rows = [values[i:i + n] for i in range(0, len(values), n)]
        return rows[:n], rows[n:]

    costs = [loss(target, product(*decode(mask))) for mask in range(1 << len(active))]
    support, dual, pivots = minimize(active_prob, costs)
    optimum = verify(active_prob, costs, support, dual)
    nearest_mask = sum(1 << bit for bit, p in enumerate(active_prob) if p > F(1, 2))
    independent = sum(
        cost * prod(p if (mask >> bit) & 1 else 1 - p for bit, p in enumerate(active_prob))
        for mask, cost in enumerate(costs)
    )
    # Independently check the baseline by channel moments; each scalar code satisfies
    # E[A^2]=|E[A]|, and the cross-channel products are independent per output entry.
    clipped = [min(max(v, -1), 1) for v in entries]
    means = [clipped[i:i + n] for i in range(0, len(clipped), n)]
    mean_x, mean_y = means[:n], means[n:]
    bias_sq = loss(target, product(mean_x, mean_y))
    variance = sum(abs(a * b) - (a * b) ** 2
                   for row in mean_x for col in zip(*mean_y) for a, b in zip(row, col))
    if independent != bias_sq + variance:
        raise ArithmeticError("Independent loss disagrees with the exact moment formula")
    return {
        "X": x, "Y": y, "K": target,
        "active_coordinates": [
            {"factor": "X" if i < n * n else "Y", "row": (i // n) % n,
             "column": i % n, "nonzero_code": signs[i], "probability": probabilities[i]}
            for i in active
        ],
        "outcomes": len(costs), "pivots": pivots,
        "deterministic_nearest": costs[nearest_mask],
        "independent": independent, "correlated": optimum,
        "primal": [
            {"mask": mask, "A": decode(mask)[0], "B": decode(mask)[1], "mass": mass}
            for mask, mass in sorted(support.items())
        ],
        "dual_affine": dual, "verified_dual_inequalities": len(costs),
    }


def check_between_factor_witness():
    t = F(7, 16)
    s = 1 - t
    x = [[F(49, 95), -F(17, 95)], [1, -1]]
    y = [[F(23, 16), 1], [1, t]]
    target = [[s, t], [t, s]]
    if product(x, y) != target:
        raise ArithmeticError("Incorrect factorization for the t=7/16 witness")

    # Use the explicit manuscript law, without optimizing within either factor.
    rounded_x = (
        ([[1, -1], [1, -1]], F(17, 95)),
        ([[1, 0], [1, -1]], F(32, 95)),
        ([[0, 0], [1, -1]], F(46, 95)),
    )
    rounded_y = (([[1, 1], [1, 0]], 1 - t), ([[1, 1], [1, 1]], t))
    for factor, law in ((x, rounded_x), (y, rounded_y)):
        if sum(mass for _, mass in law) != 1 or any(mass < 0 for _, mass in law):
            raise ArithmeticError("Incorrect factor probabilities for the t=7/16 witness")
        for i, row in enumerate(factor):
            for j, entry in enumerate(row):
                mean = sum(mass * code[i][j] for code, mass in law)
                if mean != min(1, max(-1, entry)):
                    raise ArithmeticError("Incorrect clipped marginals for the t=7/16 witness")

    risk = sum(
        px * py * loss(target, product(u, v))
        for u, px in rounded_x
        for v, py in rounded_y
    )
    large_r_risk = 4 * t ** 2 + 2 * (1 - 2 * t) * t / s
    if risk != F(91, 95) or large_r_risk != F(553, 576) or risk >= large_r_risk:
        raise ArithmeticError("Unexpected exact loss for the t=7/16 witness")


def examples():
    center = [["3/4", "1/4"], ["1/4", "3/4"]]
    identity = [[1, 0], [0, 1]]
    clipped = [["6/5", "3/5"], ["3/5", "6/5"]]
    overloaded = [["3/2", 1], ["1/10", "13/10"]]
    signed_clipped = [[-1, "1/2"], ["1/4", "3/2"]]
    center_offset_y = [["49/64", "1/4"], ["15/64", "3/4"]]
    cases = [
        ("permutation_mixture", center, center),
        ("identity_gauge", identity, [["5/8", "3/8"], ["3/8", "5/8"]]),
        ("open_box_corner", center, center_offset_y),
        ("clipped_square_root", clipped, clipped),
        ("overloaded_correlated_improvement", overloaded, list(zip(*overloaded))),
        ("signed_clipped_tie", signed_clipped, [[1, "-1/2"], ["1/4", 1]]),
        ("no_active_entries", identity, identity),
    ]
    results = {name: solve(x, y) for name, x, y in cases}
    expected = {
        "permutation_mixture": ("9/16", "39/32", "9/16"),
        "identity_gauge": ("9/16", "15/16", "15/16"),
        "open_box_corner": ("4513/8192", "19803/16384", "4581/8192"),
        "clipped_square_root": ("442/625", "1202/625", "622/625"),
        "overloaded_correlated_improvement": ("983/400", "4947/2000", "39/16"),
        "signed_clipped_tie": ("99/64", "87/64", "27/64"),
        "no_active_entries": ("0", "0", "0"),
    }
    for name, targets in expected.items():
        case = results[name]
        observed = (case["deterministic_nearest"], case["independent"], case["correlated"])
        if observed != tuple(F(s) for s in targets):
            raise ArithmeticError("Unexpected exact losses for " + name)
    check_between_factor_witness()
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.input:
        inputs = json.loads(args.input.read_text(), parse_float=F)
        result = solve(inputs["X"], inputs["Y"])
    else:
        result = examples()
    data = json.dumps(result, indent=2, default=str) + "\n"
    if args.output:
        args.output.write_text(data)
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
