#!/usr/bin/env python3
"""Fit and validate a single runtime INT4 scale coefficient per projection."""

import argparse
from dataclasses import dataclass
from fractions import Fraction
import hashlib
import json
from math import comb
from pathlib import Path
from time import perf_counter

import numpy as np

from replay_hadamard_layers import audit_crest, draw_signs, integer_threshold, squared_norm
from replay_hadamard_signs import dyadic_signs, walsh


WIDTH = 128
Q = 7
ALPHAS = (1.0, 0.975, 0.95, 0.925, 0.9, 0.875, 0.85, 0.825, 0.8, 0.775, 0.75)
REFERENCE_ALPHAS = (1.0, 0.9)
REFERENCE_DRAWS = 8
SEED = 98101
EXCESS = 0.10
INCIDENCE_LIMIT = 0.10
MIN_POOLED_IMPROVEMENT = 0.01
ERROR_PROBABILITY = Fraction(1, 20)
DOMAINS = ("prose", "code")
CHALLENGERS = ("scale", "dyadic")
CREST_BINS = ((0, 2.5), (2.5, 3.5), (3.5, float("inf")))


def finite_upper(population, sample, events, delta):
    """Invert the exact one-sided hypergeometric tail for a finite pool."""
    if not 0 <= events <= sample <= population or population <= 0:
        raise ValueError("invalid counts for the finite-population regression test")
    denominator = comb(population, sample)
    left, right = 0, population
    while left < right:
        bad = (left + right + 1) // 2
        low = max(0, sample - (population - bad))
        high = min(sample, events, bad)
        numerator = sum(comb(bad, n) * comb(population - bad, sample - n) for n in range(low, high + 1))
        if numerator * delta.denominator >= denominator * delta.numerator:
            left = bad
        else:
            right = bad - 1
    return left / population


def prepared_groups(rows, signs):
    full = walsh(rows.reshape(len(rows), -1, WIDTH) * signs) / np.sqrt(WIDTH)
    groups = full.astype(np.float32)
    return full, groups, np.max(abs(groups), axis=-1, keepdims=True)


def quantized_groups(groups, peak, alpha, levels=Q):
    factor = np.float32(alpha / levels)
    scale = peak * factor
    scale[(peak > 0) & (scale == 0)] = np.nextafter(np.float32(0), np.float32(1))
    safe_scale = np.where(scale == 0, np.float32(1), scale)
    with np.errstate(over="ignore", invalid="ignore"):
        inverse = np.float32(1) / safe_scale
        normal_inverse = np.isfinite(inverse)
        codes = groups * np.where(normal_inverse, inverse, np.float32(1))
        np.divide(groups, safe_scale, out=codes, where=~normal_inverse)
    codes = np.clip(np.rint(codes), -levels, levels)
    return codes.astype(np.float64) * scale, scale


def score_mask(prepared, signs, alpha, weight):
    full, groups, peak = prepared
    quantized, scale = quantized_groups(groups, peak, alpha)
    residual = quantized - full
    original = walsh(residual) * (signs / np.sqrt(WIDTH))
    output = original.reshape(len(original), -1) @ weight.T
    return squared_norm(output), squared_norm(residual), scale


@dataclass
class Policy:
    mask: str
    signs: np.ndarray
    alpha: float
    calibration_sse: float

    def parameters(self):
        return {"mask": self.mask, "alpha": self.alpha, "signs": self.signs.tolist(),
                "calibration_sse": self.calibration_sse}


def fit_alpha(rows, weight, name, signs, alphas):
    prepared = prepared_groups(rows, signs)
    sweep = []
    for alpha in alphas:
        output, activation, _ = score_mask(prepared, signs, alpha, weight)
        sweep.append({"alpha": alpha, "layer_sse": float(output.sum()),
                      "activation_sse": float(activation.sum())})
    best = min(sweep, key=lambda result: result["layer_sse"])
    return Policy(name, signs, best["alpha"], best["layer_sse"]), sweep


def fit_policies(rows, weight):
    rng = np.random.default_rng(SEED)
    plain = np.ones(WIDTH, dtype=np.int64)
    start = perf_counter()
    reference, _ = fit_alpha(rows, weight, "plain", plain, REFERENCE_ALPHAS)
    for index in range(1, REFERENCE_DRAWS + 1):
        trial, _ = fit_alpha(rows, weight, f"seed_{index}", draw_signs(rng, WIDTH), REFERENCE_ALPHAS)
        if trial.calibration_sse < reference.calibration_sse:
            reference = trial
    reference_seconds = perf_counter() - start

    start = perf_counter()
    scale, reference_sweep = fit_alpha(rows, weight, reference.mask, reference.signs, ALPHAS)
    scale_seconds = perf_counter() - start
    start = perf_counter()
    groups = rows.reshape(-1, WIDTH)
    temperature = np.sqrt(2 * np.log(2 * len(groups) * WIDTH))
    signs = dyadic_signs(groups, temperature)
    threshold = integer_threshold(len(groups), WIDTH)
    if not audit_crest(groups, signs, threshold):
        raise ArithmeticError("dyadic mask failed its stored-input crest check")
    dyadic, dyadic_sweep = fit_alpha(rows, weight, "dyadic", signs, ALPHAS)
    dyadic_seconds = perf_counter() - start

    # Record the two ordinary-search prefixes which bracket the extra
    # time used to fit the scale and certify and fit the dyadic mask.
    budget = scale_seconds + dyadic_seconds
    start = perf_counter()
    extra_below, below_draws, below_seconds = reference, 0, 0.0
    extra = reference
    draws = 0
    while True:
        draws += 1
        trial, _ = fit_alpha(
            rows, weight, f"seed_{REFERENCE_DRAWS + draws}", draw_signs(rng, WIDTH), REFERENCE_ALPHAS
        )
        if trial.calibration_sse < extra.calibration_sse:
            extra = trial
        elapsed = perf_counter() - start
        if elapsed > budget:
            break
        extra_below, below_draws, below_seconds = extra, draws, elapsed

    def from_sweep(alpha, sweep, policy):
        result = next(row for row in sweep if row["alpha"] == alpha)
        return Policy(policy.mask, policy.signs, alpha, result["layer_sse"])

    return {
        "reference_absmax": from_sweep(1.0, reference_sweep, reference),
        "reference_fixed_90": from_sweep(0.9, reference_sweep, reference),
        "reference": reference,
        "scale": scale,
        "dyadic": dyadic,
        "random_below": extra_below,
        "random_above": extra,
    }, {
        "reference_seconds": reference_seconds,
        "scale_seconds": scale_seconds,
        "dyadic_seconds": dyadic_seconds,
        "random_below": {"extra_draws": below_draws, "seconds": below_seconds},
        "random_above": {"extra_draws": draws, "seconds": elapsed},
        "crest_threshold": threshold,
        "reference_sweep": reference_sweep,
        "dyadic_sweep": dyadic_sweep,
    }


def summarize(out, activation, reference, input_energy, docs, domains):
    ratio = np.divide(out, reference, out=np.full_like(out, np.inf), where=reference > 0)
    ratio[(out == 0) & (reference == 0)] = 0
    if not np.all(np.isfinite(ratio)):
        raise ValueError("a nonzero output residual has a zero reference output")
    result = {}
    for domain in DOMAINS:
        use = domains == domain
        result[domain] = {
            "layer_sse": float(out[use].sum()),
            "layer_nmse": float(out[use].sum() / reference[use].sum()),
            "activation_nmse": float(activation[use].sum() / input_energy[use].sum()),
            "token_p99": float(np.quantile(ratio[use], 0.99)),
            "n_tokens": int(use.sum()),
            "doc_sse": {
                str(key): float(out[docs == key].sum()) for key in np.unique(docs[use])
            },
        }
    return result


def comparison(candidate, baseline):
    scores = {}
    for domain in DOMAINS:
        left = candidate[domain]["doc_sse"]
        right = baseline[domain]["doc_sse"]
        if left.keys() != right.keys():
            raise ValueError("unpaired documents")
        scores[domain] = {
            "n": len(left),
            "regressions": sum(left[key] > (1 + EXCESS) * right[key] for key in left),
            "token_p99_ratio": candidate[domain]["token_p99"] / baseline[domain]["token_p99"],
            "relative_sse": candidate[domain]["layer_sse"] / baseline[domain]["layer_sse"],
        }
    return scores


def validate(reports, pool_counts, delta):
    reference = reports["reference"]
    base_sse = sum(reference[domain]["layer_sse"] for domain in DOMAINS)
    details = {}
    allowed = []
    for method in CHALLENGERS:
        results = comparison(reports[method], reference)
        pooled = sum(reports[method][domain]["layer_sse"] for domain in DOMAINS) / base_sse
        for domain, row in results.items():
            row["risk_upper"] = finite_upper(pool_counts[domain], row["n"], row["regressions"], delta)
        passed = pooled <= 1 - MIN_POOLED_IMPROVEMENT and all(
            row["risk_upper"] <= INCIDENCE_LIMIT and row["relative_sse"] <= 1
            for row in results.values()
        )
        details[method] = {"passed": passed, "pooled_relative_sse": pooled, "domains": results}
        if passed:
            allowed.append((pooled, method))
    return min(allowed)[1] if allowed else "reference", details


def evaluate(rows, weight, bias, docs, domains, policies):
    reference = squared_norm(rows @ weight.T + bias)
    input_energy = squared_norm(rows.astype(np.float64))
    reports = {}
    cache = {}
    for name, policy in policies.items():
        key = policy.signs.tobytes(), policy.alpha
        if key not in cache:
            prepared = prepared_groups(rows, policy.signs)
            output, group_error, _ = score_mask(prepared, policy.signs, policy.alpha, weight)
            cache[key] = summarize(output, group_error.sum(axis=-1), reference, input_energy, docs, domains)
        reports[name] = cache[key]
    return reports


def explain_scale(rows, signs, baseline_alpha, candidate_alpha):
    full, groups, max_abs = prepared_groups(rows, signs)
    unit = np.sqrt(squared_norm(full) / WIDTH)
    crest = np.divide(max_abs[..., 0], unit, where=unit > 0, out=np.zeros_like(unit))
    base, _ = quantized_groups(groups, max_abs, baseline_alpha)
    candidate, scale = quantized_groups(groups, max_abs, candidate_alpha)
    base_sse = squared_norm(base - full)
    new_sse = (candidate - full)**2
    beyond = abs(groups) > Q * scale.astype(np.float64)
    output = []
    for low, high in CREST_BINS:
        selected = (crest >= low) & (crest < high)
        start = float(base_sse[selected].sum())
        end = float(new_sse[selected].sum())
        output.append({
            "crest_from": low, "crest_until": high if np.isfinite(high) else None,
            "n_groups": int(selected.sum()), "base_activation_sse": start, "candidate_activation_sse": end,
            "fraction_groups_worse": float(np.mean(new_sse[selected].sum(axis=-1) > base_sse[selected]))
            if selected.any() else None,
            "fraction_new_sse_on_saturated_coordinates": float(new_sse[selected][beyond[selected]].sum() / end)
            if end else None,
        })
    return output


def run_projection(x, weight, bias, docs, domains, splits, pool_sizes, delta):
    cal = splits == "cal"
    val = splits == "val"
    test = splits == "test"
    policies, timing = fit_policies(x[cal], weight)
    pool_counts = {
        domain: int(pool_sizes[domain]) - len(np.unique(docs[cal & (domains == domain)]))
        for domain in DOMAINS
    }
    validation = evaluate(x[val], weight, bias, docs[val], domains[val], policies)
    deployed, guard = validate(validation, pool_counts, delta)
    test_reports = evaluate(x[test], weight, bias, docs[test], domains[test], policies)
    test_comparisons = {key: comparison(metrics, test_reports["reference"])
                        for key, metrics in test_reports.items()}
    dynamics = {
        domain: explain_scale(x[test & (domains == domain)], policies["scale"].signs,
                              policies["reference"].alpha, policies["scale"].alpha)
        for domain in DOMAINS
    }
    return {
        "timing": timing, "policies": {name: policy.parameters() for name, policy in policies.items()},
        "deployed": deployed, "validation": validation, "guard": guard,
        "test": test_reports, "test_comparisons": test_comparisons, "scale_dynamics": dynamics,
    }


def check_primitives():
    assert finite_upper(10, 4, 0, Fraction(1, 20)) == 0.4
    assert finite_upper(12, 12, 4, Fraction(1, 20)) == 1 / 3
    groups = np.array([[[0, 7, 0.5, 1.5, -0.5, -1.5, 4, -7]]], dtype=np.float32)
    values, scales = quantized_groups(groups, np.array([[[7]]], dtype=np.float32), 1.0)
    np.testing.assert_array_equal(scales, 1)
    np.testing.assert_array_equal(values, [[[0, 7, 0, 2, 0, -2, 4, -7]]])
    values, scales = quantized_groups(np.zeros_like(groups), np.zeros_like(scales), 0.875)
    np.testing.assert_array_equal(values, 0)
    np.testing.assert_array_equal(scales, 0)


def deployed_artifact(report, metadata, fixture_path):
    digest = hashlib.sha256()
    with fixture_path.open("rb") as artifact:
        for block in iter(lambda: artifact.read(1024 * 1024), b""):
            digest.update(block)
    projections = {}
    for name, entry in report["projections"].items():
        deployed = entry["deployed"]
        keys = ("reference_absmax", "reference", deployed)
        projections[name] = {
            "deployed": deployed,
            "policies": {key: {field: entry["policies"][key][field] for field in ("alpha", "signs")}
                         for key in keys},
        }
    return {
        "checkpoint": metadata["model_id"], "revision": metadata["revision"],
        "fixture_sha256": digest.hexdigest(), "width": WIDTH, "q": Q,
        "convention": "Natural-order pre-Walsh signs shared across groups. Float32 step = float32(alpha/7) "
                      "times maxabs. Reciprocal multiplication and round-to-nearest-even. Fold the same "
                      "signed Walsh transform into the weight input axis.",
        "projections": projections,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path, help="corpus activation capture NPZ")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--policy-output", type=Path, help="write the compact deployment configuration")
    parser.add_argument("--projection", type=int, nargs="+", help="zero-based fixture projections")
    args = parser.parse_args()
    check_primitives()
    report = {"width": WIDTH, "q": Q, "seed": SEED, "reference_draws": REFERENCE_DRAWS,
              "regression_excess": EXCESS, "incidence_limit": INCIDENCE_LIMIT,
              "min_pooled_improvement": MIN_POOLED_IMPROVEMENT, "projections": {}}
    with np.load(args.fixture, allow_pickle=False) as fixture:
        docs, domains, splits = (fixture[key] for key in ("doc_ids", "domains", "splits"))
        if set(splits) != {"cal", "val", "test"} or set(domains) != set(DOMAINS) or any(
            len(set(splits[docs == key])) != 1 or len(set(domains[docs == key])) != 1
            for key in np.unique(docs)
        ):
            raise ValueError("each document must belong to one known split and one domain")
        metadata = json.loads(str(fixture["metadata_json"]))
        pool_sizes = metadata["eligible_parent_pools"]
        names = fixture["projection_names"]
        # Allocate the error probability across all predeclared panels and arms.
        delta = ERROR_PROBABILITY / (len(names) * len(DOMAINS) * len(CHALLENGERS))
        report["per_comparison_delta"] = float(delta)
        report["eligible_pool_sizes"] = pool_sizes
        for index in args.projection if args.projection is not None else range(len(names)):
            name = str(names[index])
            print(f"Fitting and validating {name}", flush=True)
            x = fixture[f"p{index}_x"]
            weight = np.asarray(fixture[f"p{index}_w"], dtype=np.float64, order="C")
            bias = fixture[f"p{index}_b"] if f"p{index}_b" in fixture else 0
            report["projections"][name] = run_projection(x, weight, bias, docs, domains, splits, pool_sizes, delta)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    if args.policy_output is not None:
        lean = deployed_artifact(report, metadata, args.fixture)
        args.policy_output.write_text(json.dumps(lean, indent=2) + "\n")


if __name__ == "__main__":
    main()
