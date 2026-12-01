#!/usr/bin/env python3
"""Compare certified Walsh masks at a fixed clip and matched offline cost."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
from statistics import median
from time import perf_counter

import numpy as np

from replay_hadamard_layers import audit_crest, draw_signs, integer_threshold, squared_norm
from replay_hadamard_practical import DOMAINS, WIDTH, Policy, prepared_groups, score_mask, summarize
from replay_hadamard_signs import dyadic_signs


ALPHA = 0.90
SEEDS = (104729, 130363, 155921, 181081, 206369, 232003, 257283, 282661, 308081)


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def fixed_clip_selection(rows, weight):
    groups = rows.reshape(-1, WIDTH)
    threshold = integer_threshold(len(groups), WIDTH)
    temperature = np.sqrt(2 * np.log(2 * len(groups) * WIDTH))
    plain = np.ones(WIDTH, dtype=np.int64)

    def assess(name, signs):
        output, _, _ = score_mask(prepared_groups(rows, signs), signs, ALPHA, weight)
        return Policy(name, signs, ALPHA, float(output.sum()))

    def dyadic():
        start = perf_counter()
        signs = dyadic_signs(groups, temperature)
        constructed = perf_counter()
        if not audit_crest(groups, signs, threshold):
            raise ArithmeticError("dyadic mask failed the crest audit")
        verified = perf_counter()
        policy = assess("dyadic", signs)
        return policy, {
            "construction_seconds": constructed - start,
            "audit_seconds": verified - constructed,
            "seconds": perf_counter() - start,
        }

    def search(seed, draws):
        start = perf_counter()
        rng = np.random.default_rng(seed)
        candidates = [assess("plain", plain)]
        candidates.extend(assess(f"draw_{i + 1}", draw_signs(rng, WIDTH)) for i in range(draws))
        candidates.sort(key=lambda candidate: candidate.calibration_sse)
        scored = perf_counter()
        winner = None
        for attempts, candidate in enumerate(candidates, 1):
            if audit_crest(groups, candidate.signs, threshold):
                winner = candidate
                break
        verified = perf_counter()
        return winner, {"seed": seed, "audit_attempts": attempts, "certified": winner is not None,
                        "score_seconds": scored - start, "audit_seconds": verified - scored,
                        "seconds": verified - start}

    # Warm both numeric paths. This pilot only determines where to start searching.
    plain_policy = assess("plain", plain)
    certified_plain, plain_time = search(SEEDS[0], 0)
    _, pilot = dyadic()
    start_draws = max(0, int((pilot["seconds"] - plain_time["audit_seconds"])
                            / plain_time["score_seconds"]) - 1)
    trials = {}

    def over_budget(draws):
        if draws not in trials:
            deterministic, random = [], []
            for i, seed in enumerate(SEEDS):
                if i % 2:
                    random.append(search(seed, draws))
                    deterministic.append(dyadic())
                else:
                    deterministic.append(dyadic())
                    random.append(search(seed, draws))
            trials[draws] = deterministic, random
        deterministic, random = trials[draws]
        return median(t["seconds"] for _, t in random) > median(t["seconds"] for _, t in deterministic)

    upper = start_draws
    if over_budget(upper):
        while upper > 0 and over_budget(upper - 1):
            upper -= 1
    else:
        upper += 1
        while not over_budget(upper):
            upper += 1
    if upper == 0:
        raise RuntimeError("the dyadic runtime was below the cost of certifying and scoring plain Walsh")

    policies = {"plain": plain_policy, "dyadic": trials[upper - 1][0][0][0]}
    brackets = {}
    for name, draws in (("below", upper - 1), ("above", upper)):
        deterministic, random = trials[draws]
        for policy, _ in deterministic:
            np.testing.assert_array_equal(policy.signs, policies["dyadic"].signs)
        for policy, trial in random:
            if policy is not None:
                policies[f"{name}_{trial['seed']}"] = policy
        brackets[name] = {
            "seed_draws": draws,
            "dyadic_trials": [trial for _, trial in deterministic],
            "search_trials": [trial for _, trial in random],
            "dyadic_median_seconds": median(trial["seconds"] for _, trial in deterministic),
            "search_median_seconds": median(trial["seconds"] for _, trial in random),
        }
    return policies, {"certified_squared_crest": threshold, "calibration_groups": len(groups),
                      "plain_certified": certified_plain is not None, "brackets": brackets}


def crest_summary(full):
    rms = np.sqrt(squared_norm(full) / WIDTH)
    crest = np.divide(np.max(abs(full), axis=-1), rms, out=np.zeros_like(rms), where=rms > 0)
    return {"max": float(crest.max()), "p99": float(np.quantile(crest, 0.99))}


def evaluate_frozen(calibration, rows, weight, bias, docs, domains, policies):
    reference = squared_norm(rows @ weight.T + bias)
    input_energy = squared_norm(rows.astype(np.float64))
    cache = {}
    metrics = {}
    for name, policy in policies.items():
        key = policy.signs.tobytes()
        if key not in cache:
            prepared = prepared_groups(rows, policy.signs)
            out, activation, _ = score_mask(prepared, policy.signs, ALPHA, weight)
            fresh = summarize(out, activation.sum(axis=-1), reference, input_energy, docs, domains)
            for domain in DOMAINS:
                fresh[domain]["crest"] = crest_summary(prepared[0][domains == domain])
            calibration_crest = crest_summary(prepared_groups(calibration, policy.signs)[0])
            cache[key] = {"fresh": fresh, "calibration_crest": calibration_crest}
        metrics[name] = {"policy": policy.parameters(), **cache[key]}

    comparisons = {}
    for bracket in ("below", "above"):
        comparisons[bracket] = {}
        for domain in DOMAINS:
            candidate = metrics["dyadic"]["fresh"][domain]
            controls = ((seed, metrics[f"{bracket}_{seed}"]["fresh"][domain])
                        for seed in SEEDS if f"{bracket}_{seed}" in metrics)
            paired = [
                {"seed": seed,
                 "relative_layer_sse": candidate["layer_sse"] / control["layer_sse"],
                 "relative_token_p99": candidate["token_p99"] / control["token_p99"],
                 "documents_worse_by_over_10_percent": sum(
                     sse > 1.10 * control["doc_sse"][doc] for doc, sse in candidate["doc_sse"].items()
                 )}
                for seed, control in controls
            ]
            comparisons[bracket][domain] = {"n_documents": len(candidate["doc_sse"]), "trials": paired}
    for summary in cache.values():
        for report in summary["fresh"].values():
            del report["doc_sse"]
    return metrics, comparisons


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "fresh", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    original_sha, fresh_sha = digest(args.original), digest(args.fresh)
    report = {"alpha": ALPHA, "group_width": WIDTH, "numpy_version": np.__version__,
              "platform": platform.platform(), "seeds": SEEDS, "original_sha256": original_sha,
              "fresh_sha256": fresh_sha, "blas": np.__config__.CONFIG["Build Dependencies"]["blas"],
              "thread_env": {name: os.environ.get(name) for name in
                             ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")},
              "projections": {}}
    with np.load(args.original, allow_pickle=False) as original, np.load(args.fresh, allow_pickle=False) as fresh:
        metadata = json.loads(str(fresh["metadata_json"]))
        projections = original["projection_names"]
        if metadata["original_sha256"] != original_sha or not np.array_equal(projections, fresh["projection_names"]):
            raise ValueError("fresh fixture does not match the original")
        old_windows, new_windows = (set(map(tuple, bundle["token_windows"])) for bundle in (original, fresh))
        if old_windows & new_windows or len(new_windows) != len(fresh["window_doc_ids"]):
            raise ValueError("fresh fixture has repeated token windows")
        if set(original["window_doc_ids"]) & set(fresh["window_doc_ids"]):
            raise ValueError("fresh fixture reused parent documents")
        report["checkpoint_revision"] = metadata["revision"]
        report["fresh_documents_per_domain"] = metadata["documents_per_domain"]
        cal = original["splits"] == "cal"
        docs, domains = fresh["doc_ids"], fresh["domains"]
        for i, projection in enumerate(projections):
            calibration = original[f"p{i}_x"][cal]
            rows = fresh[f"p{i}_x"]
            weight = np.asarray(original[f"p{i}_w"], dtype=np.float64, order="C")
            bias_key = f"p{i}_b"
            bias = original[bias_key] if bias_key in original else 0
            if any(x.dtype != np.float32 or not np.isfinite(x).all() for x in (calibration, rows)):
                raise ValueError(f"invalid activation capture for {projection}")
            policies, timing = fixed_clip_selection(calibration, weight)
            metrics, comparisons = evaluate_frozen(calibration, rows, weight, bias, docs, domains, policies)
            report["projections"][str(projection)] = {"timing": timing, "metrics": metrics, "paired": comparisons}
            print(f"Completed {projection}", flush=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
