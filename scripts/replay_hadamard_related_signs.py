#!/usr/bin/env python3
"""Replay GHA and Narita–Sato signed-rotation variants on the fixed-clip A4 bank."""

import argparse
from dataclasses import dataclass, field, replace
import json
import os
from pathlib import Path
import platform
from time import perf_counter

import numpy as np

from replay_hadamard_layers import audit_crest, draw_signs, integer_threshold, squared_norm
from replay_hadamard_matched_clip import ALPHA, crest_summary, digest
from replay_hadamard_practical import DOMAINS, Q, WIDTH, comparison, prepared_groups, quantized_groups, summarize
from replay_hadamard_signs import dyadic_signs, walsh


CANDIDATE_SEEDS = (104729, 130363, 155921, 181081, 206369, 232003, 257283, 282661, 308081, 333667)
REPRESENTATIVES = ("median", "mean", "extreme")
W4_METHODS = ("plain", "dyadic", "gha_selected", "narita_sampled_joint", "narita_l2_only", "l2_smoothrot_joint")
NORMALIZER = np.sqrt(WIDTH)
SYLVESTER = walsh(np.eye(WIDTH)).astype(np.int16)
PLAIN_SIGNS = np.ones(WIDTH, dtype=np.int64)


@dataclass(frozen=True)
class Rotation:
    signs: np.ndarray
    permutation: np.ndarray | None = None
    scale: np.ndarray | None = None

    def parameters(self):
        return {
            "group_width": WIDTH,
            "signs": self.signs.tolist(),
            "permutation": None if self.permutation is None else self.permutation.tolist(),
            "scale": None if self.scale is None else self.scale.tolist(),
        }


@dataclass(frozen=True)
class Fit:
    rotation: Rotation
    calibration_sse: float
    seconds: float
    a4_calibration_candidates_scored: int = 1
    flat_target_candidates_scored: int = 0
    selection: dict = field(default_factory=dict)


def grouped(rows):
    return rows.reshape(len(rows), -1, WIDTH)


def permute(rows, order):
    if order is None:
        return rows
    return np.take_along_axis(grouped(rows), order.reshape(1, -1, WIDTH), axis=-1).reshape(rows.shape)


def prepared_rotation(rows, rotation):
    if rotation.scale is not None:
        rows = rows / rotation.scale
    return prepared_groups(permute(rows, rotation.permutation), rotation.signs)


def transformed_weights(weight, rotation):
    compensated = weight if rotation.scale is None else weight * rotation.scale
    values = grouped(permute(compensated, rotation.permutation)) * rotation.signs
    return walsh(values).reshape(weight.shape) / NORMALIZER


def weight_rtn(values):
    step = np.max(abs(values), axis=-1, keepdims=True) / Q
    return np.clip(np.rint(values / np.where(step == 0, 1, step)), -Q, Q) * step


def evaluate(rows, weight, rotation, measure_activation=False, w4_reference=None):
    full, values, peak = prepared_rotation(rows, rotation)
    quantized, _ = quantized_groups(values, peak, ALPHA)
    residual = quantized - full
    original = (walsh(residual) * (rotation.signs / NORMALIZER)).reshape(rows.shape)
    if rotation.permutation is not None:
        original = permute(original, np.argsort(rotation.permutation, axis=-1))
    if rotation.scale is not None:
        original *= rotation.scale
    if w4_reference is None:
        output = squared_norm(original @ weight.T)
    else:
        wr4 = weight_rtn(transformed_weights(weight, rotation))
        output = squared_norm(quantized.reshape(rows.shape) @ wr4.T - w4_reference)
    if measure_activation:
        activation = squared_norm(residual).sum(axis=-1) if rotation.scale is None else squared_norm(original)
        return output, activation, full
    return output


def check_weight_compensation(rows, weight, rotation):
    """Check the equivalent forward linear layer before activation quantization."""
    wr = transformed_weights(weight, rotation)
    xr = prepared_rotation(rows, rotation)[0]
    reference = rows @ weight.T
    transformed = xr.reshape(rows.shape) @ wr.T
    relative_error = np.linalg.norm(transformed - reference) / max(np.linalg.norm(reference), 1)
    if relative_error > 1e-12:
        raise ArithmeticError("the transformed activations and frozen weights changed the linear layer")
    return float(relative_error)


def calibration_sse(rows, weight, rotation):
    return float(evaluate(rows, weight, rotation).sum())


def representative(rows, docs, statistic, shared):
    """Pool the captured token rows within their original calibration windows."""
    values = grouped(rows).astype(np.float64)
    if statistic == "mean":
        return values.reshape(-1, 1, WIDTH).mean(axis=0) if shared else values.mean(axis=0)

    windows = [values[docs == doc] for doc in np.unique(docs)]
    if shared:
        windows = [window.reshape(-1, 1, WIDTH) for window in windows]
    if statistic == "median":
        pooled = [np.median(window, axis=0) for window in windows]
    elif statistic == "extreme":
        pooled = [np.take_along_axis(window, np.argmax(abs(window), axis=0, keepdims=True), axis=0)[0]
                  for window in windows]
    else:
        raise ValueError(f"unknown representative {statistic}")
    return np.median(pooled, axis=0)


def greedy_alignment(vector):
    """Algorithms 1–2 of Ye et al. (2026), with an integer-scaled pullback."""
    radius = np.linalg.norm(vector)
    if radius == 0:
        return np.arange(WIDTH), PLAIN_SIGNS.copy(), 0

    # Each assigned flat coordinate contributes ±radius / WIDTH times a
    # Sylvester row to H.T @ z. Keep its integer multiple to preserve ties.
    source_order = np.argsort(-abs(vector), kind="stable")
    source = abs(vector[source_order]) * (WIDTH / radius)
    remaining = np.arange(WIDTH)
    pullback = np.zeros(WIDTH, dtype=np.int16)
    for _ in range(WIDTH):
        basis = SYLVESTER[remaining]
        updates = np.stack((basis, -basis), axis=1).reshape(-1, WIDTH)
        candidates = pullback + updates
        sorted_abs = np.sort(abs(candidates), axis=1)[:, ::-1]
        winner = int(np.argmin(squared_norm(sorted_abs - source)))
        pullback = candidates[winner]
        remaining = np.delete(remaining, winner // 2)

    target_order = np.argsort(-abs(pullback), kind="stable")
    permutation = np.empty(WIDTH, dtype=np.int64)
    permutation[target_order] = source_order
    signs = np.where(pullback * vector[permutation] < 0, -1, 1)
    return permutation, signs, WIDTH * (WIDTH + 1)


def fit_gha(rows, docs, weight, statistic, shared=False):
    start = perf_counter()
    reps = representative(rows, docs, statistic, shared)
    represented = perf_counter()
    permutations, masks, trials = zip(*(greedy_alignment(vector) for vector in reps))
    rotation = Rotation(masks[0], permutations[0]) if shared else Rotation(np.stack(masks), np.stack(permutations))
    fitted = perf_counter()
    score = calibration_sse(rows, weight, rotation)
    return Fit(rotation, score, perf_counter() - start, flat_target_candidates_scored=sum(trials), selection={
        "representative": statistic,
        "representative_vectors": len(reps),
        "representative_seconds": represented - start,
        "alignment_seconds": fitted - represented,
    })


def fit_dyadic(rows, weight):
    start = perf_counter()
    groups = rows.reshape(-1, WIDTH)
    temperature = np.sqrt(2 * np.log(2 * len(groups) * WIDTH))
    signs = dyadic_signs(groups, temperature)
    constructed = perf_counter()
    squared_crest = integer_threshold(len(groups), WIDTH)
    if not audit_crest(groups, signs, squared_crest):
        raise ArithmeticError("dyadic mask failed the calibration crest audit")
    audited = perf_counter()
    rotation = Rotation(signs)
    sse = calibration_sse(rows, weight, rotation)
    return Fit(rotation, sse, perf_counter() - start, selection={
        "construction_seconds": constructed - start,
        "audit_seconds": audited - constructed,
        "certified_squared_crest": squared_crest,
    })


def fit_fixed(rows, weight, rotation, **selection):
    start = perf_counter()
    sse = calibration_sse(rows, weight, rotation)
    return Fit(rotation, sse, perf_counter() - start, selection=selection)


def l2_scales(rows, weight):
    """Narita and Sato Eq. 17 in the original input channel order."""
    activations = np.linalg.norm(rows.astype(np.float64), axis=0)
    columns = np.linalg.norm(weight, axis=0)
    supported = (activations > 0) & (columns > 0)
    return np.sqrt(np.divide(activations, columns, out=np.ones_like(activations), where=supported))


def sampled_signs():
    by_projection_type = {"attention_output": [], "ffn_down": []}
    for seed in CANDIDATE_SEEDS:
        rng = np.random.default_rng(seed)
        for choices in by_projection_type.values():
            choices.append(draw_signs(rng, WIDTH))
    return by_projection_type


def fit_projection(rows, docs, weight, projection_type, signs):
    fits = {"plain": fit_fixed(rows, weight, Rotation(PLAIN_SIGNS)), "dyadic": fit_dyadic(rows, weight)}
    for statistic in REPRESENTATIVES:
        fits[f"gha_{statistic}"] = fit_gha(rows, docs, weight, statistic)
    fits["gha_pooled_median"] = fit_gha(rows, docs, weight, "median", shared=True)

    start = perf_counter()
    candidates = [fits[f"gha_{statistic}"] for statistic in REPRESENTATIVES]
    best = min(candidates, key=lambda fit: fit.calibration_sse)
    fits["gha_selected"] = Fit(best.rotation, best.calibration_sse,
                               sum(fit.seconds for fit in candidates) + perf_counter() - start,
                               a4_calibration_candidates_scored=len(candidates),
                               flat_target_candidates_scored=sum(fit.flat_target_candidates_scored for fit in candidates),
                               selection={"representative": best.selection["representative"],
                                          "objective": "minimum calibration layer SSE among independent block GHA fits"})

    start = perf_counter()
    scale = l2_scales(rows, weight) if projection_type == "ffn_down" else None
    scale_seconds = perf_counter() - start if scale is not None else 0.0
    if scale is None:
        fits["narita_l2_only"] = fits["plain"]
    else:
        fitted = fit_fixed(rows, weight, Rotation(PLAIN_SIGNS, scale=scale), scale_seconds=scale_seconds)
        fits["narita_l2_only"] = replace(fitted, seconds=fitted.seconds + scale_seconds)

    raw = [fit_fixed(rows, weight, Rotation(mask), seed=seed) for seed, mask in zip(CANDIDATE_SEEDS, signs)]
    scaled = raw if scale is None else [
        fit_fixed(rows, weight, Rotation(mask, scale=scale), seed=seed) for seed, mask in zip(CANDIDATE_SEEDS, signs)
    ]
    fits["narita_sor_first"] = raw[0]
    fits["narita_sor_l2_first"] = replace(scaled[0], seconds=scaled[0].seconds + scale_seconds,
                                          selection={**scaled[0].selection, "scale_seconds": scale_seconds})
    return fits, {"raw": raw, "l2": scaled, "scale_seconds": scale_seconds}


def sampled_fit(candidates, winner, overhead, scope):
    fit = candidates[winner]
    return replace(fit, seconds=sum(trial.seconds for trial in candidates) + overhead,
                   a4_calibration_candidates_scored=len(candidates),
                   selection={**fit.selection, "scope": scope,
                              "calibration_sse_by_seed": {str(trial.selection["seed"]): trial.calibration_sse
                                                          for trial in candidates}})


def select_samples(projections):
    """Select shared per-category signs using only the four calibration banks."""
    report = {}
    for bank, method in (("raw", "narita_sampled_joint"), ("l2", "l2_smoothrot_joint")):
        start = perf_counter()
        pool = [sum(projection["samples"][bank][index].calibration_sse for projection in projections.values())
                for index in range(len(CANDIDATE_SEEDS))]
        winner = int(np.argmin(pool))
        selection_seconds = perf_counter() - start
        for projection in projections.values():
            samples = projection["samples"]
            overhead = samples["scale_seconds"] if bank == "l2" else 0.0
            projection["fits"][method] = sampled_fit(samples[bank], winner, overhead, "joint")
        report[method] = {
            "seed": CANDIDATE_SEEDS[winner],
            "summed_calibration_layer_sse_by_seed": dict(zip(map(str, CANDIDATE_SEEDS), pool)),
            "projected_candidates_scored": len(projections) * len(CANDIDATE_SEEDS),
            "joint_candidates_scored": len(CANDIDATE_SEEDS),
            "calibration_seconds": selection_seconds + sum(p["fits"][method].seconds for p in projections.values()),
        }

    for projection in projections.values():
        start = perf_counter()
        raw = projection["samples"]["raw"]
        winner = min(range(len(raw)), key=lambda index: raw[index].calibration_sse)
        projection["fits"]["narita_sampled_local"] = sampled_fit(raw, winner, perf_counter() - start, "projection")
    return report


def evaluate_projection(projection, fresh, docs, domains):
    weight, calibration, bias = projection["weight"], projection["rows"], projection["bias"]
    reference = squared_norm(fresh @ weight.T + bias)
    input_energy = squared_norm(fresh.astype(np.float64))
    cache, metrics = {}, {}
    for name, fit in projection["fits"].items():
        rotation = fit.rotation
        parameters = rotation.parameters()
        key = json.dumps(parameters)
        if key not in cache:
            output, activation, full = evaluate(fresh, weight, rotation, measure_activation=True)
            holdout = summarize(output, activation, reference, input_energy, docs, domains)
            for domain in DOMAINS:
                holdout[domain]["crest"] = crest_summary(full[domains == domain])
            cache[key] = {
                "fresh": holdout,
                "calibration_crest": crest_summary(prepared_rotation(calibration, rotation)[0]),
                "unquantized_weight_compensation_error": check_weight_compensation(calibration[:8], weight, rotation),
            }
        metrics[name] = {"parameters": parameters, "calibration_layer_sse": fit.calibration_sse,
                         "calibration_seconds": fit.seconds,
                         "a4_calibration_candidates_scored": fit.a4_calibration_candidates_scored,
                         "flat_target_candidates_scored": fit.flat_target_candidates_scored,
                         "selection": fit.selection, **cache[key]}
    for metric in metrics.values():
        metric["paired"] = {method: comparison(metric["fresh"], metrics[method]["fresh"])
                            for method in ("plain", "dyadic")}
    return metrics


def evaluate_weight_rtn(projection, fresh, docs, domains):
    weight, bias = projection["weight"], projection["bias"]
    reference = fresh @ weight.T
    reference_energy = squared_norm(reference + bias)
    input_energy = squared_norm(fresh.astype(np.float64))
    metrics = {}
    for name in W4_METHODS:
        rotation = projection["fits"][name].rotation
        output, activation, _ = evaluate(fresh, weight, rotation, measure_activation=True, w4_reference=reference)
        metrics[name] = summarize(output, activation, reference_energy, input_energy, docs, domains)
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "fresh", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--w4-output", type=Path, help="Write a separate held-out W4A4 RTN sensitivity report")
    args = parser.parse_args()
    original_sha, fresh_sha = digest(args.original), digest(args.fresh)
    report = {
        "alpha": ALPHA, "group_width": WIDTH, "candidate_seeds": CANDIDATE_SEEDS,
        "original_sha256": original_sha, "fresh_sha256": fresh_sha, "numpy_version": np.__version__,
        "platform": platform.platform(), "blas": np.__config__.CONFIG["Build Dependencies"]["blas"],
        "thread_env": {name: os.environ.get(name) for name in
                       ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")},
        "transform": {"grouping": "Contiguous blocks in original projection input order",
                      "activation": "H(gather(x / scale, permutation) * signs)",
                      "weight_row": "H(gather(W * scale, permutation) * signs)",
                      "orientation": "Normalized symmetric Sylvester Hadamard on the last axis",
                      "permutation": "Local zero-based gather indices, with null denoting identity",
                      "signs": "Applied after the gather, before Hadamard",
                      "sharing": "Vectors repeat across blocks; matrices have one row per block",
                      "scale": "Original input order, with null denoting unit scales"},
        "settings": {"gha": "Ye et al. Algorithms 1–2 independently in each block, or a shared pooled median",
                     "sampling": "Joint per-seed attention-output and FFN-down signs, shared across layers by category",
                     "selection": "Fixed-clip local frozen-weight A4 SSE, pooled by sum for joint sign selection",
                     "weight_quantization": "Frozen reference weights with exact inverse compensation",
                     "activation_nmse": "Measured after undoing any nonorthogonal scaling in the original coordinates"},
        "projections": {},
    }
    w4_report = {
        "configuration": "Per-output-channel symmetric unclipped weight RTN with frozen A4-selected transformations",
        "alpha": ALPHA, "group_width": WIDTH, "projections": {},
        "original_sha256": original_sha, "fresh_sha256": fresh_sha,
    }
    with np.load(args.original, allow_pickle=False) as original, np.load(args.fresh, allow_pickle=False) as fresh:
        metadata = json.loads(str(fresh["metadata_json"]))
        names = original["projection_names"]
        if metadata["original_sha256"] != original_sha or not np.array_equal(names, fresh["projection_names"]):
            raise ValueError("fresh fixture does not match the original")
        old_windows, new_windows = (set(map(tuple, bundle["token_windows"])) for bundle in (original, fresh))
        if old_windows & new_windows or len(new_windows) != len(fresh["window_doc_ids"]):
            raise ValueError("fresh fixture has repeated token windows")
        if set(original["window_doc_ids"]) & set(fresh["window_doc_ids"]):
            raise ValueError("fresh fixture reused parent documents")
        report["checkpoint_revision"] = metadata["revision"]
        report["fresh_documents_per_domain"] = metadata["documents_per_domain"]
        cal = original["splits"] == "cal"
        cal_docs = original["doc_ids"][cal]
        report["calibration_rows"] = int(cal.sum())
        report["calibration_documents"] = len(np.unique(cal_docs))

        signs = sampled_signs()
        projections = {}
        for i, name in enumerate(map(str, names)):
            projection_type = "ffn_down" if name.endswith(".down_proj") else "attention_output"
            rows = original[f"p{i}_x"][cal]
            weight = np.asarray(original[f"p{i}_w"], dtype=np.float64, order="C")
            bias = original[f"p{i}_b"] if f"p{i}_b" in original else 0
            if rows.dtype != np.float32 or not np.isfinite(rows).all():
                raise ValueError(f"invalid calibration activation capture for {name}")
            fits, samples = fit_projection(rows, cal_docs, weight, projection_type, signs[projection_type])
            projections[name] = {"weight": weight, "bias": bias, "rows": rows,
                                 "projection_type": projection_type, "fits": fits, "samples": samples}
            print(f"Calibrated {name}", flush=True)

        report["joint_sign_selection"] = select_samples(projections)
        docs, domains = fresh["doc_ids"], fresh["domains"]
        for i, (name, projection) in enumerate(projections.items()):
            rows = fresh[f"p{i}_x"]
            if rows.dtype != np.float32 or not np.isfinite(rows).all():
                raise ValueError(f"invalid fresh activation capture for {name}")
            report["projections"][name] = {
                "projection_type": projection["projection_type"],
                "metrics": evaluate_projection(projection, rows, docs, domains),
            }
            if args.w4_output is not None:
                w4_report["projections"][name] = evaluate_weight_rtn(projection, rows, docs, domains)
            print(f"Evaluated {name}", flush=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
    if args.w4_output is not None:
        args.w4_output.write_text(json.dumps(w4_report, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
