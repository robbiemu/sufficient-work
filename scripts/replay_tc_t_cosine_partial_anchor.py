#!/usr/bin/env python3
"""Compare an anchored partial-dot reverse screen with the fused exact baseline."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import platform

import numpy as np
import torch

import replay_tc_t_cosine_fused as fused
import replay_tc_t_cosine_staged as cosine
import replay_tc_t3 as t3
import replay_tc_t_full_topk as topk


CAP_METHODS = ("moment8", "moment4", "range8")


def smaller_gram(matrix):
    small = matrix if matrix.shape[0] <= matrix.shape[1] else matrix.T
    return small @ small.T


def range_upper_square(matrix, frobenius_sq, rng):
    rank = min(8, *matrix.shape)
    omega = torch.randint(0, 2, (matrix.shape[1], rank), generator=rng, dtype=torch.int8)
    omega = omega.to(device=matrix.device, dtype=matrix.dtype).mul_(2).sub_(1)
    q, _ = torch.linalg.qr(matrix @ omega, mode="reduced")
    b = q.T @ matrix
    gram_error = (q.T @ q - torch.eye(rank, dtype=q.dtype, device=q.device)).norm()
    # This also covers an inexact Q: use the exact projection into span(Q)
    # and bound the eigenvalues of Q.T @ Q by 1 +/- gram_error.
    captured_op_sq = smaller_gram(b).norm() / (1 - gram_error).clamp_min(0.5)
    residual_sq = (frobenius_sq - b.square().sum() / (1 + gram_error)).clamp_min(0)
    return torch.where(gram_error < 0.5, captured_op_sq + residual_sq, frobenius_sq)


def direction_prefix_caps(direction, method):
    """Squared upper bounds on the direction support visible to unread layers."""
    rng = torch.Generator().manual_seed(619) if method == "range8" else None
    values = []
    dweights, dbiases = direction
    for w, b in zip(dweights[:-1], dbiases[:-1], strict=True):
        block = torch.cat((w, b[:, None]), dim=1)
        frobenius_sq = block.square().sum()
        if method == "range8":
            cap = range_upper_square(block, frobenius_sq, rng)
        else:
            gram = smaller_gram(block)
            if method == "moment8":
                cap = (gram @ gram).norm().sqrt()
            else:
                cap = gram.norm()
        guard = 1 + 32 * max(block.shape) * torch.finfo(block.dtype).eps
        values.append(torch.minimum(cap, frobenius_sq) * guard)
    return tuple(torch.stack(values).cumsum(0).cpu().tolist())


@dataclass
class ReadSuffix:
    layer: int
    residual: torch.Tensor
    dot: torch.Tensor
    squared: torch.Tensor


def add_layer(direction, layer, activation, residual, dot, squared):
    dweights, dbiases = direction
    inject = torch.addmm(dbiases[layer], activation, dweights[layer].T)
    dot.add_(inject.mul_(residual).sum(dim=1))
    squared.addcmul_(activation.square().sum(dim=1) + 1, residual.square().sum(dim=1))


def initial_suffix(direction, prepared):
    activations, residual = prepared
    layer = len(activations) - 1
    dots = residual.new_zeros(len(residual))
    squared = torch.zeros_like(dots)
    add_layer(direction, layer, activations[-1], residual, dots, squared)
    return ReadSuffix(layer, residual, dots, squared)


def read_through(weights, direction, activations, suffix, stop, ids=None):
    if ids is None:
        residual, dot, squared = suffix.residual, suffix.dot, suffix.squared
        scoped_activations = activations[stop:suffix.layer + 1]
    else:
        residual, dot, squared = (value.index_select(0, ids)
                                  for value in (suffix.residual, suffix.dot, suffix.squared))
        scoped_activations = [a.index_select(0, ids) for a in activations[stop:suffix.layer + 1]]
    for layer in range(suffix.layer - 1, stop - 1, -1):
        residual = residual @ weights[layer + 1]
        residual.mul_(scoped_activations[layer + 1 - stop] > 0)
        add_layer(direction, layer, scoped_activations[layer - stop], residual, dot, squared)
    return ReadSuffix(stop, residual, dot, squared)


def anchored_partial_rank(weights, direction, prepared, k, prefix_caps_sq, guard, trace=None):
    activations, _ = prepared
    if trace is not None:
        trace.phase("head_dot_norm_and_anchor_selection")
    head = initial_suffix(direction, prepared)
    anchors = topk.top_index(cosine.cosine_score(head.dot, head.squared), k)

    if trace is not None:
        trace.phase("anchor_exact_reverse")
    anchor = read_through(weights, direction, activations, head, 0, anchors)
    anchor_scores = cosine.cosine_score(anchor.dot, anchor.squared)

    if trace is not None:
        trace.phase("anchor_threshold_and_screen_depth")
    cutoff = float(anchor_scores.amin()) - 2 * guard
    screen_layer = next((layer for layer in range(head.layer, 0, -1)
                         if cutoff > 0 and cutoff * cutoff > prefix_caps_sq[layer - 1]), None)
    if trace is not None:
        trace.phase("dense_partial_reverse")
    observed = read_through(weights, direction, activations, head, screen_layer or 0)
    if trace is not None:
        trace.screen_layer = screen_layer
        trace.anchor_cutoff = cutoff
    if screen_layer is None:
        if trace is not None:
            trace.phase("stable_sort_after_dense_fallback")
            trace.fallback_rows = len(head.dot)
            trace.discarded = None
        scores = cosine.cosine_score(observed.dot, observed.squared)
        answer = topk.top_index(scores, k)
        if trace is not None:
            trace.phase(None)
        return answer

    if trace is not None:
        trace.phase("signed_screen_and_compaction")
    separation_square = cutoff * cutoff - prefix_caps_sq[screen_layer - 1]
    # For a positive cutoff, the unbounded-tail upper compares as
    # max(r, 0)^2 < ||g_read||^2 (cutoff^2 - ||v_unread||^2).
    discard = observed.dot.clamp_min(0).square() < observed.squared * separation_square
    if trace is not None:
        trace.discarded = torch.where(discard)[0]
    keep = ~discard
    keep.index_fill_(0, anchors, False)
    fallback_ids = torch.nonzero(keep, as_tuple=True)[0]
    scores = torch.full_like(head.dot, -torch.inf)
    scores.index_copy_(0, anchors, anchor_scores)
    if trace is not None:
        trace.fallback_rows = len(fallback_ids)
        trace.phase("fallback_reverse_and_stable_sort")
    if len(fallback_ids):
        exact = read_through(weights, direction, activations, observed, 0, fallback_ids)
        scores.index_copy_(0, fallback_ids, cosine.cosine_score(exact.dot, exact.squared))
    answer = topk.top_index(scores, k)
    if trace is not None:
        trace.phase(None)
    return answer


def assert_spectral_caps(direction, caps):
    weights, biases = direction
    squares = []
    for w, b in zip(weights[:-1], biases[:-1], strict=True):
        block = torch.cat((w, b[:, None]), dim=1).cpu().double()
        squares.append(torch.linalg.svdvals(block)[0].square())
    exact_prefix = torch.stack(squares).cumsum(0)
    for kind, values in caps.items():
        if bool((torch.tensor(values, dtype=exact_prefix.dtype) < exact_prefix).any()):
            raise ArithmeticError(f"{kind} prefix failed the independent FP64 spectral audit")
    return exact_prefix.tolist()


def audit_edge_cases(device, dtype, methods):
    model = t3.model_tensors(([[1.0]], [[1.0], [-1.0]]), ([0.0], [0.0, 0.0]))
    model = tuple(tuple(p.to(device=device, dtype=dtype) for p in group) for group in model)
    x = torch.zeros((6, 1), dtype=dtype, device=device)
    y = torch.tensor([1, 0, 1, 0, 1, 0], device=device)
    prepared = fused.fused_prepare(model, (x, y))
    for validation, cases in (
        ((x[:1], y[1:2]), ((2, [1, 3]), (4, [1, 3, 5, 0]))),
        ((x[:2], y[:2]), ((3, [0, 1, 2]),)),
    ):
        direction, _ = cosine.validation_direction(model, validation)
        for method in methods:
            cap = direction_prefix_caps(direction, method)
            for k, ids in cases:
                answer = anchored_partial_rank(model[0], direction, prepared, k, cap,
                                               cosine.GUARDS[dtype])
                cosine.audit_equal(answer, torch.tensor(ids))


def fixture_result(fixture, device, dtype, args):
    model = cosine.moved_model(fixture, device, dtype)
    weights = model[0]
    pool, validation = (cosine.moved(data, device, dtype) for data in (fixture.pool, fixture.validation))
    reference, _, order, oracle = cosine.fp64_reference(fixture, args.ks, args.audit_rows)
    guard = cosine.GUARDS[dtype]
    direction, _ = cosine.validation_direction(model, validation)
    prepared = fused.fused_prepare(model, pool)
    caps = {name: direction_prefix_caps(direction, name) for name in args.caps}
    exact_caps = assert_spectral_caps(direction, caps)
    names = ("fused_reverse", *args.caps)

    def rank(name, mean, state, k, caps_sq=None):
        if name == "fused_reverse":
            return fused.fused_rank(weights, mean, state, k)
        return anchored_partial_rank(weights, mean, state, k, caps_sq, guard)

    def query(name, k, setup):
        if setup:
            mean, _ = cosine.validation_direction(model, validation)
            caps_sq = direction_prefix_caps(mean, name) if name != "fused_reverse" else None
        else:
            mean, caps_sq = direction, caps.get(name)
        return rank(name, mean, fused.fused_prepare(model, pool), k, caps_sq)

    prep_times = cosine.benchmark({
        "shared_validation_mean_and_normalization": lambda: cosine.validation_direction(model, validation),
        "shared_primal_forward": lambda: fused.fused_prepare(model, pool),
        **{f"direction_cap_{name}": (lambda name=name: direction_prefix_caps(direction, name))
           for name in args.caps},
    }, device, args)
    meas = tuple(w.numel() for w in weights)
    layer_work = {len(weights) - 1: meas[-1]}
    for layer in range(len(weights) - 2, -1, -1):
        layer_work[layer] = layer_work[layer + 1] + meas[layer] + meas[layer + 1]
    full_reverse_macs = len(pool[0]) * layer_work[0]
    cases = []
    for k in args.ks:
        expected = order[:k]
        trace_details = {}
        for name, cap in caps.items():
            trace = cosine.PhaseTrace(device)
            answer = anchored_partial_rank(weights, direction, prepared, k, cap, guard, trace)
            cosine.audit_equal(answer, expected)
            if trace.discarded is not None:
                ids = trace.discarded.cpu()
                if not bool((reference[ids] < reference[expected[-1]]).all()):
                    raise ArithmeticError("an anchored partial screen discarded a possible reference winner")
            depth = trace.screen_layer or 0
            macs = (len(pool[0]) * layer_work[depth]
                    + k * (layer_work[0] - meas[-1])
                    + (trace.fallback_rows * (layer_work[0] - layer_work[depth])))
            trace_details[name] = dict(screen_layer_zero_based=trace.screen_layer,
                                       anchor_score_cutoff=trace.anchor_cutoff,
                                       fallback_rows=trace.fallback_rows,
                                       post_primal_macs=macs,
                                       fraction_of_fused_post_primal_macs=macs / full_reverse_macs,
                                       synchronized_diagnostic_wall_ms=trace.times)
        total = {name: lambda name=name: query(name, k, setup=True) for name in names}
        cached = {name: lambda name=name: query(name, k, setup=False) for name in names}
        after = {name: lambda name=name: rank(name, direction, prepared, k, caps.get(name)) for name in names}
        wall = dict(end_to_end_with_mean_and_bounds=cosine.benchmark(total, device, args, expected),
                    candidates_with_cached_mean_and_bounds=cosine.benchmark(cached, device, args, expected),
                    after_candidate_primal_forward=cosine.benchmark(after, device, args, expected))
        times = " ".join(f"{n}={v['median_ms']:.3f}ms"
                         for n, v in wall["end_to_end_with_mean_and_bounds"].items())
        print(f"{fixture.name} k={k} {times}", flush=True)
        cases.append(dict(k=k, wall=wall, work=trace_details,
                          ordered_top_k_sha256=sha256(expected.numpy().astype("<i8").tobytes()).hexdigest()))
    return dict(fixture=fixture.name, checkpoint_sha256=cosine.checkpoint_hash(fixture),
                layer_widths=[weights[0].shape[1], *(len(w) for w in weights)],
                prep_wall=prep_times, audited_direction_prefix_caps_sq=caps,
                independent_fp64_spectral_prefix_squares=exact_caps,
                fused_post_primal_macs=full_reverse_macs, oracle=oracle, cases=cases)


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
    parser.add_argument("--caps", nargs="+", choices=CAP_METHODS, default=CAP_METHODS)
    parser.add_argument("--audit-rows", type=int, default=24)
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
                  exact_baseline_script_sha256=sha256(Path(fused.__file__).read_bytes()).hexdigest(),
                  torch=torch.__version__, numpy=np.__version__, platform=platform.platform(),
                  device=str(device), dtype=args.dtype, threads=args.threads, warmup=args.warmup,
                  accelerator=torch.cuda.get_device_name(device) if device.type == "cuda" else None,
                  repeats=args.repeats, caps=args.caps, results=[])
    with torch.no_grad():
        audit_edge_cases(device, dtype, args.caps)
        for fixture in cosine.fixture_list(args.digits, args.fixtures):
            report["results"].append(fixture_result(fixture, device, dtype, args))
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
