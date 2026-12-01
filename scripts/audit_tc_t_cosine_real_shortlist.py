#!/usr/bin/env python3
"""Audit exact-real projected upper keys and shortlist fallback for the wide model."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import torch

import audit_tc_t_cosine_real_intervals as certified
import replay_tc_t_cosine_staged as replay
import replay_tc_t3 as t3


def projected_upper(weights, activations, gates, residual, direction, mean_norm, depth):
    dweights, dbiases = direction
    last = len(weights) - 1
    observed_layer = last - depth
    dots = certified.Box.point(np.zeros(len(residual.lo), dtype=np.float64))
    squared = certified.Box.point(np.zeros(len(residual.lo), dtype=np.float64))
    coefficient = [certified.add(certified.Box.point(1), certified.total(certified.square(a), axis=1))
                   for a in activations]
    local = [certified.add(certified.matmul(a, dw.transpose()), db)
             for a, dw, db in zip(activations, dweights, dbiases, strict=True)]
    for layer in range(last, observed_layer - 1, -1):
        dots = certified.add(dots, certified.total(certified.product(residual, local[layer]), axis=1))
        norm_term = certified.product(coefficient[layer], certified.total(certified.square(residual), axis=1))
        squared = certified.add(squared, norm_term)
        if layer > observed_layer:
            residual = certified.gated(certified.matmul(residual, weights[layer]), gates[layer - 1])
    beta_squared = certified.Box.point(np.zeros(len(residual.lo), dtype=np.float64))
    for layer in range(observed_layer):
        admissible_direction = certified.gated(local[layer], gates[layer])
        direction_squared = certified.total(certified.square(admissible_direction), axis=1)
        beta_squared = certified.add(beta_squared, certified.divide(direction_squared, coefficient[layer]))

    positive_dots = certified.Box(np.maximum(0, dots.lo), np.maximum(0, dots.hi))
    projected_scale = certified.sqrt(certified.add(
        certified.divide(certified.square(positive_dots), squared), beta_squared))
    # The unnormalized score is capped by the shared validation-mean norm.
    return certified.Box(np.minimum(projected_scale.lo, mean_norm.lo),
                         np.minimum(projected_scale.hi, mean_norm.hi))


def outcome(exact, optimistic, exact_order, k, b):
    selected = exact_order[:k]
    picked = np.argsort(-optimistic.hi, kind="stable")[:b]
    eligible = np.zeros(len(exact_order), dtype=bool)
    eligible[picked] = True
    selected_lower = float(exact.lo[selected].min())
    uncovered_upper = float(optimistic.hi[~eligible].max()) if b < len(exact_order) else None
    repaired = certified.boundaries(k, exact_order, exact, exact)
    # Ranking within the chosen set uses exact score boxes, with global membership
    # proved by bounding every omitted optimistic upper key.
    inside_other = eligible.copy()
    inside_other[selected] = False
    inside_other_upper = float(exact.hi[inside_other].max()) if inside_other.any() else None
    found_all = bool(eligible[selected].all())
    excludes_outside = uncovered_upper is None or selected_lower > uncovered_upper
    excludes_inside = inside_other_upper is None or selected_lower > inside_other_upper
    ties_ordered = (repaired["scaled_internal_adjacent_separation_lower"] is None
                    or repaired["scaled_internal_adjacent_separation_lower"] > 0)
    passes = found_all and excludes_outside and excludes_inside and ties_ordered
    return dict(
        shortlist_rows=b,
        proved_by_projected_screen=passes,
        proved_by_exact_fallback=not passes and repaired["proved_real_ordered_top_k"],
        scaled_true_selected_min_lower=selected_lower,
        scaled_largest_omitted_projected_upper=uncovered_upper,
        scaled_largest_inside_nonwinner_upper=inside_other_upper,
        minimum_sufficient_rows_with_these_enclosures=int((optimistic.hi >= selected_lower).sum()),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--depth", type=int, choices=(0, 1), default=1)
    parser.add_argument("--ks", type=int, nargs="+", default=(1, 5, 16, 64))
    parser.add_argument("--extras", type=int, nargs="+", default=(15, 63, 127))
    args = parser.parse_args()
    if min(args.ks) < 1 or max(args.ks) >= 597 or min(args.extras) < 0:
        parser.error("expected 1 <= k < 597 and nonnegative shortlist increments")
    if sha256(args.digits.read_bytes()).hexdigest() != t3.DIGITS_SHA256:
        parser.error("expected the pinned scikit-learn 1.7.2 digits.csv.gz")
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    certified.check_primitives()
    fixture = next(replay.fixture_list(args.digits, ("wide384",)))
    checkpoint = replay.checkpoint_hash(fixture)
    if checkpoint != certified.PINNED_CHECKPOINT:
        raise ArithmeticError("regenerated checkpoint does not match the pinned Spark snapshot")
    model = tuple(tuple(certified.Box.point(t.numpy()) for t in group)
                  for group in (fixture.weights, fixture.biases))
    validation, candidates = (tuple(t.numpy() for t in part) for part in (fixture.validation, fixture.pool))
    a, g, residual, _ = certified.forward(model, validation)
    direction = certified.mean_gradient(model[0], a, g, residual)
    mean_norm = certified.direction_norm(direction)
    a, g, residual, _ = certified.forward(model, candidates)
    exact, _ = certified.candidate_scores(model[0], a, g, residual, direction)
    optimistic = projected_upper(model[0], a, g, residual, direction, mean_norm, args.depth)
    if np.any(exact.lo > optimistic.hi):
        raise ArithmeticError("a projected upper key contradicted the fused interval proof")
    with torch.no_grad():
        _, _, exact_order, _ = replay.fp64_reference(fixture, args.ks, 24)
    order = exact_order.numpy()
    cases = []
    for k in args.ks:
        results = [outcome(exact, optimistic, order, k, min(len(order), k + extra)) for extra in args.extras]
        if not all(r["proved_by_projected_screen"] or r["proved_by_exact_fallback"] for r in results):
            raise ArithmeticError("no exact-real branch completed a shortlist case")
        cases.append(dict(k=k, budgets=results))
        print(f"k={k}: projected passes={[row['proved_by_projected_screen'] for row in results]}, "
              f"minimum sufficient={results[0]['minimum_sufficient_rows_with_these_enclosures']}")
    report = dict(checkpoint_sha256=checkpoint, script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  interval_module_sha256=sha256(Path(certified.__file__).read_bytes()).hexdigest(),
                  assumptions=certified.ASSUMPTIONS, depth=args.depth, extras=args.extras, cases=cases)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
