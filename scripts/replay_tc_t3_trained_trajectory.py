#!/usr/bin/env python3
"""Time the complete trained-width T3 checkpoint trajectory at each fixed cutoff."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform

import numpy as np
import torch

import replay_tc_t3 as base
import replay_tc_t3_drift as drift
import replay_tc_t3_drift_forward as observed
import replay_tc_t3_drift_gates as gate
import replay_tc_t3_trained_width as trained


def full_decisions(models, batches, cutoff):
    return [drift.scores(model, batch) > cutoff for model in models for batch in batches]


def staged_decisions(models, batches, cutoff):
    decisions = full_decisions(models[:1], batches, cutoff)
    for weights, biases in models[1:]:
        bounds = base.spectral_bound_squares(weights)
        for batch in batches:
            state = base.forward(weights, biases, *batch)
            decisions.append(base.staged_decisions(weights, state, bounds, cutoff))
    return decisions


def cached_decisions(models, batches, cutoff, mode):
    anchor = models[0]
    gains = [None] + [drift.op_bound(weight) for weight in anchor[0][1:]]
    caches = [gate.prepare(anchor, batch, mode) for batch in batches]
    decisions = [cache.anchor_squared > cutoff for cache in caches]
    for cache in caches:
        cache.anchor_squared = None
    for model in models[1:]:
        dw = observed.changes(anchor, model)
        for batch, cache in zip(batches, caches, strict=True):
            state = base.forward(*model, *batch)
            selected = trained.classify_rows(gains, dw, cache, state, mode, cutoff)
            decisions.append(trained.finish(model[0], state, selected, cutoff))
    return decisions


def interleaved_order(items, rotation, reverse):
    start = rotation % len(items)
    order = (*items[start:], *items[:start])
    return order[::-1] if reverse else order


def measure_trajectories(models, batches, cuts, truths, args, device):
    all_ops = {
        "full": lambda cut: full_decisions(models, batches, cut),
        "staged": lambda cut: staged_decisions(models, batches, cut),
        **{mode: (lambda cut, mode=mode: cached_decisions(models, batches, cut, mode))
           for mode in trained.MODES},
    }
    samples = [{name: [] for name in args.methods} for _ in cuts]
    cutoff_indices = tuple(range(len(cuts)))
    for repeat in range(args.warmup + args.repeats):
        cutoff_order = interleaved_order(cutoff_indices, repeat, repeat % 2 == 1)
        for i in cutoff_order:
            order = interleaved_order(args.methods, repeat + i, (repeat + i) % 2 == 1)
            for name in order:
                operation = all_ops[name]
                decisions, elapsed = base.measure(lambda: operation(cuts[i]), device)
                base.audit_decisions(decisions, truths[i])
                if repeat >= args.warmup:
                    samples[i][name].append(elapsed)
    return samples


def timing_summary(samples):
    out = {}
    full = np.asarray(samples["full"])
    full_median = float(np.median(full))
    for name, raw in samples.items():
        method = np.asarray(raw)
        paired = full / method
        out[name] = dict(**base.timing(raw),
                         speedup_ratio_of_medians=full_median / float(np.median(method)),
                         median_paired_speedup=float(np.median(paired)),
                         paired_speedup_interquartile_range=np.quantile(paired, [0.25, 0.75]).tolist(),
                         paired_trials_faster_than_full=int(np.sum(method < full)))
    return out


def run(data, width, seed, args, device):
    anchor, (train, validation, pool), split_hashes, fit_seconds = trained.fixture(data, seed, width)
    current = [model for _, model in drift.continuation(
        anchor, train, trained.CHECKPOINT_STEPS, trained.LEARNING_RATE, False)]
    snapshots = [anchor, *current]
    models = [drift.snapshot(model, device) for model in snapshots]
    host_models64 = [drift.snapshot(model, "cpu", torch.float64) for model in snapshots]
    host_batches = base.batch_data(pool, args.batch)
    batches = base.batch_data(tuple(t.to(device) for t in pool), args.batch)
    validations = [trained.health(model, validation) for model in host_models64]
    if min(h["accuracy"] for h in validations) < 0.9:
        raise AssertionError(f"unhealthy validation accuracy for width {width}, seed {seed}")
    validation_scores = trained.autograd_scores(host_models64[0], validation)
    cuts = [float(np.float32(np.quantile(validation_scores.numpy(), q))) for q in base.QUANTILES]
    reference = [trained.independent_reference(model, host_batches, cuts) for model in host_models64]
    truths = [[s > cut for _, scores, _ in reference for s in scores] for cut in cuts]
    accepted = [[sum(int((s > cut).sum()) for s in scores) for _, scores, _ in reference]
                for cut in cuts]
    if not all(0 < n < len(pool[0]) for counts in accepted for n in counts):
        raise AssertionError(f"degenerate cutoff for width {width}, seed {seed}")

    samples = measure_trajectories(models, batches, cuts, truths, args, device)
    cases = [dict(q=q, cutoff=cut, accepted_rows_by_checkpoint=counts,
                  decision_sha256_by_checkpoint=[
                      drift.digest([s > cut for s in scores]) for _, scores, _ in reference],
                  methods=timing_summary(raw))
             for q, cut, counts, raw in zip(base.QUANTILES, cuts, accepted, samples, strict=True)]
    print(f"width={width} seed={seed}, direct medians ms "
          + " | ".join(f"q={case['q']:g} " + " ".join(
              f"{name}={method['median_ms']:.3f}" for name, method in case["methods"].items())
                       for case in cases), flush=True)
    return dict(width=width, seed=seed, split_row_indices_sha256=split_hashes,
                pool_sha256=drift.digest(pool), training_wall_seconds=fit_seconds,
                validation_by_checkpoint=validations,
                checkpoint_sha256=[drift.digest([*weights, *biases]) for weights, biases in snapshots],
                independent_score_audit_rows=len(snapshots) * len(pool[0]),
                max_relative_score_error_independent=max(error for _, _, error in reference),
                cases=cases)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--digits", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    p.add_argument("--widths", type=int, nargs="+", choices=trained.WIDTHS, default=trained.WIDTHS)
    p.add_argument("--seeds", type=int, nargs="+", choices=trained.SEEDS, default=trained.SEEDS)
    p.add_argument("--methods", nargs="+", choices=trained.METHODS, default=trained.METHODS,
                   help="limit timing to a subset that includes full scoring")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--batch", type=int, default=512)
    p.add_argument("--warmup", type=int, default=5)
    p.add_argument("--repeats", type=int, default=21)
    args = p.parse_args()
    if min(args.repeats, args.threads, args.batch) < 1 or args.warmup < 0:
        p.error("repeats, threads, and batch must be positive and warmup must be nonnegative")
    if "full" not in args.methods or len(args.methods) != len(set(args.methods)):
        p.error("methods must include full scoring and each method can occur once")
    if sha256(args.digits.read_bytes()).hexdigest() != base.DIGITS_SHA256:
        p.error("supply the pinned scikit-learn digits.csv.gz archive")
    data = np.loadtxt(args.digits, delimiter=",")
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    device = torch.device(args.device)
    if device.type == "cuda":
        torch.backends.cuda.matmul.allow_tf32 = False
    report = dict(schema=1, torch=torch.__version__, numpy=np.__version__,
                  platform=platform.platform(), device=str(device),
                  cuda_name=torch.cuda.get_device_name(device) if device.type == "cuda" else None,
                  cuda_version=torch.version.cuda, digits_sha256=base.DIGITS_SHA256,
                  args={k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
                  checkpoint_steps=[0, *trained.CHECKPOINT_STEPS], anchor_steps=trained.ANCHOR_STEPS,
                  learning_rate=trained.LEARNING_RATE, fixtures=[])
    with torch.inference_mode():
        observed.gate_control(device)
        base.audit_ties(device)
        for width in args.widths:
            for seed in args.seeds:
                report["fixtures"].append(run(data, width, seed, args, device))
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
