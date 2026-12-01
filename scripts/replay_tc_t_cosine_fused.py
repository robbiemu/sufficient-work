#!/usr/bin/env python3
"""Compare staged cosine ranking with an exact numerator/norm reverse sweep."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform

import numpy as np
import torch

import diagnose_tc_t_cosine_staged as diagnostic
import replay_tc_t_cosine_staged as cosine
import replay_tc_t3 as t3
import replay_tc_t_full_topk as topk


DEFAULT_METHODS = ("fused_reverse", "full_jvp", "staged", "anchored", "anchored_depth1")


def fused_prepare(model, pool):
    features, labels = pool
    logits, activations = topk.logits_and_inputs(model, features)
    return activations, cosine.cross_entropy_residual(logits, labels)


def fused_reverse_scores(weights, direction, prepared, trace=None):
    """Accumulate the exact dot and squared norm in the same reverse traversal."""
    activations, residual = prepared
    dweights, dbiases = direction
    if trace is not None:
        trace.phase("candidate_reverse_accumulators")
    dots = residual.new_zeros(len(residual))
    squared = torch.zeros_like(dots)
    for layer in reversed(range(len(weights))):
        activation = activations[layer]
        if trace is not None:
            trace.phase("candidate_local_direction_and_dot")
        local = torch.addmm(dbiases[layer], activation, dweights[layer].T)
        local.mul_(residual)
        dots.add_(local.sum(dim=1))

        if trace is not None:
            trace.phase("candidate_norm_terms")
        squared.addcmul_(activation.square().sum(dim=1) + 1, residual.square().sum(dim=1))
        if layer:
            if trace is not None:
                trace.phase("candidate_reverse_matmul_and_gate")
            residual = residual @ weights[layer]
            residual.mul_(activation > 0)
    if trace is not None:
        trace.phase("candidate_cosine")
    scores = cosine.cosine_score(dots, squared)
    if trace is not None:
        trace.phase(None)
    return scores, dots, squared


def fused_rank(weights, direction, prepared, k):
    scores, _, _ = fused_reverse_scores(weights, direction, prepared)
    return topk.top_index(scores, k)


def audit_edge_cases(device, dtype):
    model = t3.model_tensors(([[1.0]], [[1.0], [-1.0]]), ([0.0], [0.0, 0.0]))
    model = tuple(tuple(p.to(device=device, dtype=dtype) for p in group) for group in model)
    x = torch.zeros((6, 1), dtype=dtype, device=device)
    y = torch.tensor([1, 0, 1, 0, 1, 0], device=device)
    prepared = fused_prepare(model, (x, y))
    for validation, cases in (
        ((x[:1], y[1:2]), ((2, [1, 3]), (4, [1, 3, 5, 0]))),
        ((x[:2], y[:2]), ((3, [0, 1, 2]),)),
    ):
        direction, _ = cosine.validation_direction(model, validation)
        for k, ids in cases:
            cosine.audit_equal(fused_rank(model[0], direction, prepared, k), torch.tensor(ids))


def fixture_result(fixture, device, dtype, args):
    model = cosine.moved_model(fixture, device, dtype)
    weights = model[0]
    pool, validation = (cosine.moved(data, device, dtype) for data in (fixture.pool, fixture.validation))
    reference, reference_sq, order, oracle = cosine.fp64_reference(fixture, args.ks, args.audit_rows)
    guard = cosine.GUARDS[dtype]

    mean, _ = cosine.validation_direction(model, validation)
    plain = cosine.forward_jvp(model, mean, pool)
    projected = cosine.forward_jvp(model, mean, pool, projected=True) if "projected" in args.methods else None
    fused = fused_prepare(model, pool)
    bounds = cosine.operator_bound_squares(weights)
    trace = cosine.PhaseTrace(device)
    fused_score, fused_dot, fused_sq = fused_reverse_scores(weights, mean, fused, trace)
    fused_score, fused_dot, fused_sq = (v.cpu().double() for v in (fused_score, fused_dot, fused_sq))
    max_score_error = float((fused_score - reference).abs().amax())
    max_jvp_error = float((fused_dot - plain.dots.cpu().double()).abs().amax())
    max_norm_error = float(((fused_sq - reference_sq).abs() / reference_sq).amax())
    if not bool(torch.isfinite(fused_score).all()) or max_score_error > guard:
        raise ArithmeticError("the fused cosine exceeded the fixed guard versus CPU FP64")
    if max_jvp_error > guard * max(1, float(fused_dot.abs().amax())) or max_norm_error > guard:
        raise ArithmeticError("the fused dot or squared norm exceeded its fixed audit guard")

    def rank_prepared(method, direction, prepared, k, bound_squares):
        if method == "fused_reverse":
            return fused_rank(weights, direction, prepared, k)
        if method == "full_jvp":
            return cosine.full_rank(weights, prepared, k)
        if method in ("staged", "projected"):
            return cosine.staged_rank(weights, prepared, bound_squares, k, guard)
        return diagnostic.anchored_rank(weights, prepared, k, guard, depth_one=method == "anchored_depth1")

    def end_to_end(method, k, fresh=False):
        direction, _ = cosine.validation_direction(model, validation)
        bound_squares = cosine.operator_bound_squares(weights) if fresh else bounds
        if method == "fused_reverse":
            prepared = fused_prepare(model, pool)
        else:
            prepared = cosine.forward_jvp(model, direction, pool, projected=method == "projected")
        return rank_prepared(method, direction, prepared, k, bound_squares)

    prep_times = cosine.benchmark({
        "common_validation_mean_gradient": lambda: cosine.validation_direction(model, validation),
        "candidate_primal_for_fused_reverse": lambda: fused_prepare(model, pool),
        "candidate_primal_and_jvp": lambda: cosine.forward_jvp(model, mean, pool),
        "checkpoint_operator_bounds": lambda: cosine.operator_bound_squares(weights),
    }, device, args)
    widths = [weights[0].shape[1], *[len(w) for w in weights]]
    first_macs, later_macs = weights[0].numel(), sum(w.numel() for w in weights[1:])
    n, m = len(pool[0]), len(validation[0])
    work = dict(candidate_rows=n, validation_rows=m,
                validation_mean_dense_macs=m * (2 * first_macs + 3 * later_macs),
                fused_primal_dense_macs=n * (first_macs + later_macs),
                fused_reverse_dot_and_norm_dense_macs=n * (first_macs + 2 * later_macs),
                candidate_primal_and_jvp_dense_macs=n * (2 * first_macs + 3 * later_macs),
                full_candidate_norm_reverse_macs=n * later_macs)
    cases = []
    for k in args.ks:
        expected = order[:k]
        cached = {name: lambda name=name: end_to_end(name, k) for name in args.methods}
        prepared = {name: lambda name=name: rank_prepared(
            name, mean, fused if name == "fused_reverse" else projected if name == "projected" else plain,
            k, bounds) for name in args.methods}
        if args.fresh:
            for method in ("staged", "projected"):
                if method in args.methods:
                    cached[f"{method}_fresh_bounds"] = lambda method=method: end_to_end(method, k, fresh=True)
        total_times = cosine.benchmark(cached, device, args, expected)
        post_times = cosine.benchmark(prepared, device, args, expected)
        cases.append(dict(k=k, end_to_end_wall=total_times, after_method_candidate_prep_wall=post_times,
                          ordered_top_k_sha256=sha256(expected.numpy().astype("<i8").tobytes()).hexdigest()))
        print(f"{fixture.name} k={k} "
              + " ".join(f"{name}={times['median_ms']:.3f}ms" for name, times in total_times.items()),
              flush=True)
    return dict(fixture=fixture.name, checkpoint_sha256=cosine.checkpoint_hash(fixture),
                widths=widths, oracle=oracle, fused_vs_cpu_fp64_cosine_max_abs_error=max_score_error,
                fused_vs_jvp_dot_max_abs_error=max_jvp_error,
                fused_vs_cpu_fp64_norm_sq_max_relative_error=max_norm_error,
                prep_wall=prep_times, fused_diagnostic_synchronized_wall_ms=trace.times,
                analytic_dense_mac_ledger=work, cases=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--dtype", choices=("float32", "float64"), default="float64")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--warmup", type=int, default=3)
    parser.add_argument("--repeats", type=int, default=9)
    parser.add_argument("--ks", type=int, nargs="+", default=(1, 5, 16, 64))
    parser.add_argument("--fixtures", nargs="+", choices=cosine.FIXTURE_NAMES, default=("wide192", "wide384"))
    parser.add_argument("--methods", nargs="+", choices=(*DEFAULT_METHODS, "projected"), default=DEFAULT_METHODS)
    parser.add_argument("--audit-rows", type=int, default=24)
    parser.add_argument("--fresh", action="store_true", help="include a staged path refreshing model bounds")
    args = parser.parse_args()
    if min(args.ks) < 1 or max(args.ks) >= 597:
        parser.error("expected 1 <= k < 597")
    if args.warmup < 0 or args.repeats < 1 or args.threads < 1 or args.audit_rows < 1:
        parser.error("expected positive repeats, threads and audit rows, and nonnegative warmup")
    if sha256(args.digits.read_bytes()).hexdigest() != t3.DIGITS_SHA256:
        parser.error("the input does not match the pinned scikit-learn 1.7.2 digits.csv.gz")
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    device, dtype = torch.device(args.device), getattr(torch, args.dtype)
    if device.type not in ("cpu", "cuda"):
        parser.error("expected a CPU or CUDA device")
    report = dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  staged_script_sha256=sha256(Path(cosine.__file__).read_bytes()).hexdigest(),
                  diagnostic_script_sha256=sha256(Path(diagnostic.__file__).read_bytes()).hexdigest(),
                  torch=torch.__version__, numpy=np.__version__, platform=platform.platform(),
                  device=str(device), dtype=args.dtype, threads=args.threads, warmup=args.warmup,
                  accelerator=torch.cuda.get_device_name(device) if device.type == "cuda" else None,
                  repeats=args.repeats, methods=args.methods, results=[])
    with torch.no_grad():
        audit_edge_cases(device, dtype)
        for fixture in cosine.fixture_list(args.digits, args.fixtures):
            report["results"].append(fixture_result(fixture, device, dtype, args))
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
