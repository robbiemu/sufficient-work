#!/usr/bin/env python3
"""Replay existing Walsh policies and compare direct deterministic sign selection."""

import argparse
import json
from math import log, sqrt
import os
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np

from replay_hadamard_layers import audit_crest, draw_signs, integer_threshold, squared_norm
from replay_hadamard_matched_clip import ALPHA, SEEDS, crest_summary, digest
from replay_hadamard_practical import DOMAINS, WIDTH, Policy, prepared_groups, score_mask, summarize
from replay_hadamard_signs import dyadic_signs, unit_rows


def coordinate_signs(rows, temperature):
    """Choose one sign at a time using the difference of the two cosh sums."""
    scaled = temperature * unit_rows(rows)
    remaining_cosh = np.cosh(scaled)
    row_product = remaining_cosh.prod(axis=1)
    scaled_sinh = np.sinh(scaled)
    columns = np.arange(rows.shape[1], dtype=np.uint64)
    characters = 1.0 - 2.0 * (np.bitwise_count(columns[:, None] & columns[None, :]) % 2)
    partial = np.zeros_like(scaled)
    signs = np.ones(len(columns), dtype=np.int64)
    for column, character in enumerate(characters):
        row_product /= remaining_cosh[:, column]
        difference = (row_product * scaled_sinh[:, column]) @ (np.sinh(partial) @ character)
        if difference > 0:
            signs[column] = -1
        partial += (signs[column] * scaled[:, column, None]) * character
    return signs


def fit_selectors(calibration, weight, repeats):
    groups = calibration.reshape(-1, WIDTH)
    size = groups.size
    threshold = integer_threshold(len(groups), WIDTH)

    def draw_and_verify():
        rng = np.random.default_rng(SEEDS[0])
        draws = 0
        while True:
            draws += 1
            signs = draw_signs(rng, WIDTH)
            if audit_crest(groups, signs, threshold):
                return signs, draws

    selectors = {
        "dyadic": (dyadic_signs, sqrt(2 * log(2 * size)), threshold),
        "coordinate_conditional_expectation": (coordinate_signs, sqrt(2 * log(4 * size)),
                                               integer_threshold(2 * len(groups), WIDTH)),
        "coordinate_common_temperature": (coordinate_signs, sqrt(2 * log(2 * size)), threshold),
        "draw_and_certify": (None, None, threshold),
    }
    policies, results = {}, {}
    # Warm the scoring and certificate paths before timing a selected mask.
    warmup, _ = draw_and_verify()
    score_mask(prepared_groups(calibration, warmup), warmup, ALPHA, weight)
    for name, (selector, temperature, guarantee) in selectors.items():
        trials = []
        for _ in range(repeats):
            start = perf_counter()
            if selector is None:
                signs, draws = draw_and_verify()
                built = None
            else:
                signs = selector(groups, temperature)
                built = perf_counter()
                if not audit_crest(groups, signs, guarantee):
                    raise ArithmeticError(f"{name} failed its exact stored-input audit")
                draws = None
            certified = perf_counter()
            residual, _, _ = score_mask(prepared_groups(calibration, signs), signs, ALPHA, weight)
            scored = perf_counter()
            trials.append({"selection_seconds": None if built is None else built - start,
                           "audit_seconds": None if built is None else certified - built,
                           "selection_and_audit_seconds": certified - start,
                           "score_seconds": scored - certified, "seconds": scored - start})
        policies[name] = Policy(name, signs, ALPHA, float(residual.sum()))
        results[name] = {"temperature": temperature, "certified_squared_crest": guarantee,
                         "passes_common_integer_crest": audit_crest(groups, signs, threshold),
                         "random_draws": draws, "measurements": trials,
                         "median_selection_and_audit_seconds": median(t["selection_and_audit_seconds"] for t in trials),
                         "median_seconds": median(t["seconds"] for t in trials)}
    return policies, results


def run_projection(original, fresh, i, matched, deployed, repeats):
    name = str(original["projection_names"][i])
    calibration = original[f"p{i}_x"][original["splits"] == "cal"]
    rows = fresh[f"p{i}_x"]
    weight = original[f"p{i}_w"].astype(np.float64)
    bias_key = f"p{i}_b"
    bias = original[bias_key] if bias_key in original else 0
    reference = squared_norm(rows @ weight.T + bias)
    input_energy = squared_norm(rows.astype(np.float64))
    policies, timing = fit_selectors(calibration, weight, repeats)
    old_dyadic = matched["metrics"]["dyadic"]["policy"]
    np.testing.assert_array_equal(policies["dyadic"].signs, old_dyadic["signs"])
    frozen = {"plain": matched["metrics"]["plain"]["policy"],
              "seed_search": matched["metrics"][f"below_{SEEDS[0]}"]["policy"],
              "projection_fixed_clip": {**deployed["policies"]["reference"], "alpha": ALPHA},
              "projection_tuned_clip": deployed["policies"][deployed["deployed"]]}
    for key, config in frozen.items():
        signs, alpha = np.asarray(config["signs"]), config["alpha"]
        residual, _, _ = score_mask(prepared_groups(calibration, signs), signs, alpha, weight)
        policies[key] = Policy(config.get("mask", key), signs, alpha, float(residual.sum()))
    scores = {}
    docs, domains = fresh["doc_ids"], fresh["domains"]
    for key, policy in policies.items():
        prepared = prepared_groups(rows, policy.signs)
        output, activation, _ = score_mask(prepared, policy.signs, policy.alpha, weight)
        metrics = summarize(output, activation.sum(axis=1), reference, input_energy, docs, domains)
        for domain in DOMAINS:
            metrics[domain]["crest"] = crest_summary(prepared[0][domains == domain])
        scores[key] = {"policy": policy.parameters(), "fresh": metrics,
                       "calibration_crest": crest_summary(prepared_groups(calibration, policy.signs)[0])}
    print(f"Scored {name}", flush=True)
    return {"metrics": scores, "timing": timing}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "fresh", "matched", "deployed", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("repeats must be positive")
    matched = json.loads(args.matched.read_text())
    deployed = json.loads(args.deployed.read_text())
    if deployed["fixture_sha256"] != matched["original_sha256"]:
        raise ValueError("the deployed policy comes from a different calibration fixture")
    for key in ("original", "fresh"):
        if matched[f"{key}_sha256"] != digest(getattr(args, key)):
            raise ValueError(f"{key} fixture differs from the matched comparison")
    with np.load(args.original, allow_pickle=False) as original, np.load(args.fresh, allow_pickle=False) as fresh:
        projections = tuple(map(str, original["projection_names"]))
        if tuple(fresh["projection_names"]) != projections:
            raise ValueError("projection lists differ")
        report = {"original_sha256": matched["original_sha256"], "fresh_sha256": matched["fresh_sha256"],
                  "checkpoint_revision": matched["checkpoint_revision"], "seed_search_stream": SEEDS[0],
                  "numpy_version": np.__version__,
                  "threads": {name: os.environ.get(name) for name in
                              ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")},
                  "projections": {name: run_projection(original, fresh, i, matched["projections"][name],
                                                       deployed["projections"][name], args.repeats)
                                  for i, name in enumerate(projections)}}
    args.output.write_text(json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
