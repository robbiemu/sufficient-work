#!/usr/bin/env python3
"""Recompute H2 results from normalized per-parent scores. Requires NumPy."""

import gzip
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
ARMS = ("fp32", "dyadic", "one_epoch", "hybrid")
FIELDS = ("mean_nll", "mean_kl_fp32_to_policy", "top1_accuracy", "top1_agreement_fp32")
DOMAINS = ("prose", "code")
SOURCE_SHIFT = "cpython_test_a100"
DRAWS = 10_000


def read_scores():
    with gzip.open(HERE / "scores.json.gz", "rt", encoding="utf-8") as stream:
        evidence = json.load(stream)
    if tuple(evidence["arms"]) != ARMS or tuple(evidence["fields"]) != FIELDS:
        raise ValueError("Unexpected score axes")
    return evidence


def means(scores, mask=None):
    values = scores.mean(axis=0) if mask is None else (scores[mask].mean(axis=0) + scores[~mask].mean(axis=0)) / 2
    return {arm: dict(zip(FIELDS, row.tolist())) for arm, row in zip(ARMS, values)}


def percentile(draws):
    return np.quantile(draws, [0.025, 0.975]).tolist()


def resample_parents(delta, rng):
    indices = rng.integers(0, len(delta), (DRAWS, len(delta)))
    return delta[indices].mean(axis=1)


def resample_families(delta, families):
    sizes = np.bincount(families)
    totals = np.bincount(families, weights=delta)
    indices = np.random.default_rng(45740).integers(0, len(sizes), (DRAWS, len(sizes)))
    return totals[indices].sum(axis=1) / sizes[indices].sum(axis=1)


def tails(delta, weights, interpolated=False):
    quantiles = [0.95, 0.99]
    if interpolated:
        values = np.quantile(delta, quantiles)
    else:
        order = np.argsort(delta)
        values = delta[order[np.searchsorted(weights[order].cumsum(), quantiles)]]
    above = delta > 0.05
    return {"tail_p95_p99": values.tolist(), "maximum": float(delta.max()),
            "above_0p05": int(above.sum()), "weighted_fraction_above_0p05": float(weights[above].sum())}


def analyze(name, group):
    scores = np.asarray(group["scores"], dtype=np.float64)
    count = len(scores)
    if scores.shape != (count, len(ARMS), len(FIELDS)) or not np.isfinite(scores).all():
        raise ValueError(f"Malformed scores for {name}")
    delta = scores[:, ARMS.index("hybrid"), 0] - scores[:, ARMS.index("dyadic"), 0]
    rng = np.random.default_rng(45739)
    uniform = np.full(count, 1 / count)
    if name == SOURCE_SHIFT:
        families = np.asarray(group["families"], dtype=np.int64)
        if len(families) != count or np.unique(families).tolist() != list(range(420)):
            raise ValueError("Unexpected test-file family partition")
        result = dict(parents=count, mean_nll_delta=float(delta.mean()), means=means(scores),
                      parent_bootstrap_95=percentile(resample_parents(delta, rng)),
                      path_family_bootstrap_95=percentile(resample_families(delta, families)))
        result.update(tails(delta, uniform))
        return result

    prose = np.asarray(group["domains"]) == "prose"
    masks = (prose, ~prose)
    domain_draws = [resample_parents(delta[mask], rng) for mask in masks]
    result = dict(parents=count, means=means(scores, prose),
                  mean_nll_delta=float(np.mean([delta[mask].mean() for mask in masks])),
                  parent_bootstrap_95=percentile((domain_draws[0] + domain_draws[1]) / 2))
    result["domains"] = {
        domain: dict(parents=int(mask.sum()), mean_nll_delta=float(delta[mask].mean()),
                     parent_bootstrap_95=percentile(draws),
                     **tails(delta[mask], np.full(int(mask.sum()), 1 / mask.sum()), count == 192))
        for domain, mask, draws in zip(DOMAINS, masks, domain_draws)
    }
    result.update(tails(delta, np.where(prose, 0.5 / prose.sum(), 0.5 / (~prose).sum()), count == 192))
    return result


def context_failure(short, previous):
    prior_idx = short["source_rows"]
    if len(prior_idx) != 427 or prior_idx != sorted(set(prior_idx)) or prior_idx[-1] >= 768:
        raise ValueError("Malformed matched-context order")
    errors = np.abs(np.asarray(short["scores"])[:, :, 0] - np.asarray(previous["scores"])[prior_idx, :, 0])
    return {arm: {"max_abs_nll": float(errors[:, i].max()),
                  "parents_over_tolerance": np.flatnonzero(errors[:, i] > 0.00002).tolist()}
            for i, arm in enumerate(ARMS)}


def compare(actual, expected):
    if isinstance(expected, dict):
        if set(actual) != set(expected):
            raise ValueError(f"Unexpected result fields {set(actual) ^ set(expected)}")
        for key in expected:
            compare(actual[key], expected[key])
    elif isinstance(expected, list):
        if len(actual) != len(expected):
            raise ValueError("Unexpected result array length")
        for item, target in zip(actual, expected):
            compare(item, target)
    elif isinstance(expected, float):
        np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-15)
    elif actual != expected:
        raise ValueError(f"Expected {expected!r}, got {actual!r}")


def summarize(evidence):
    cohorts = evidence["cohorts"]
    summary = {name: analyze(name, rows) for name, rows in cohorts.items()}
    summary["short_context_first_attempt"] = context_failure(evidence["short_context_first_attempt"], cohorts[SOURCE_SHIFT])
    return summary


if __name__ == "__main__":
    evidence = read_scores()
    saved = json.loads((HERE / "summary.json").read_text())
    result = summarize(evidence)
    compare(result, saved["recomputed"])
    cpu = np.asarray(evidence["cohorts"]["additional_cpu"]["scores"])[:, :, 0]
    a100 = np.asarray(evidence["cohorts"]["additional_a100"]["scores"])[:, :, 0]
    compare(dict(zip(ARMS, np.abs(cpu - a100).max(axis=0).tolist())),
            saved["cpu_a100_192"]["maximum_absolute_nll_drift"])
    print(json.dumps(result, indent=2, sort_keys=True))
