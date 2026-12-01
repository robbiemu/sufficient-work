#!/usr/bin/env python3
"""Matched full versus staged exact cosine top-k for pinned digits checkpoints.

Put the reviewed repository's scripts directory on PYTHONPATH. Both timings
use one mean-validation-gradient JVP and analytic rank-one gradient norms.
The algebraic pruning rule is exact; the timed FP32/FP64 implementations use
an outward numerical guard, with coverage and rankings audited against CPU
FP64 and an explicit-gradient oracle.
"""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
import torch

import replay_tc_t3 as t3
from replay_tc_t3_trained_width import fixture as wide_fixture
import replay_tc_t_full_topk as topk


FIXTURE_NAMES = ("digits19", "digits37", "digits83", "wide192", "wide384")
METHODS = ("full", "staged", "projected")
GUARDS = {torch.float32: 5e-5, torch.float64: 1e-10}


@dataclass
class Query:
    forward: t3.Forward
    dots: torch.Tensor
    prefix_tangents: tuple
    prefix_direction_squares: tuple


def cross_entropy_residual(logits, labels):
    residual = logits.softmax(dim=1)
    target = labels[:, None]
    # p_y - 1 equals the negative non-target mass without cancellation.
    residual.scatter_(1, target, 0.0)
    residual.scatter_(1, target, -residual.sum(dim=1, keepdim=True))
    return residual


def validation_direction(model, validation):
    """Batch mean gradient followed by a single validation norm."""
    weights, _ = model
    x, y = validation
    logits, activations = topk.logits_and_inputs(model, x)
    residual = cross_entropy_residual(logits, y) / len(x)
    dweights, dbiases = [], []
    for layer in reversed(range(len(weights))):
        activation = activations[layer]
        dweights.append(residual.T @ activation)
        dbiases.append(residual.sum(dim=0))
        if layer:
            residual = (residual @ weights[layer]) * (activation > 0)
    dweights.reverse()
    dbiases.reverse()
    norm = torch.stack([w.square().sum() + b.square().sum()
                        for w, b in zip(dweights, dbiases, strict=True)]).sum().sqrt()
    floor = torch.finfo(norm.dtype).tiny
    denom = norm.clamp_min(floor)
    direction = tuple(tuple(t / denom for t in group)
                      for group in (dweights, dbiases))
    return direction, norm


class PhaseTrace:
    """Separate diagnostic wall pass with a synchronization at each boundary."""

    def __init__(self, device):
        self.device = device
        self.times = {}
        self.previous = None
        self.active_rows = []
        self.intervals = []

    def phase(self, name):
        if self.device.type == "cuda":
            torch.cuda.synchronize(self.device)
        now = perf_counter()
        if self.previous is not None:
            label, start = self.previous
            self.times[label] = self.times.get(label, 0.0) + 1000 * (now - start)
        self.previous = (name, now) if name is not None else None


def forward_jvp(model, direction, data, projected=False, trace=None):
    """A fused primal/candidate JVP, retaining only needed projected state."""
    weights, biases = model
    dweights, dbiases = direction
    activation, labels = data
    tangent = None
    prefix_square = None
    masks, factors, tangents, prefix_squares = [], [], [], []
    for layer, (w, b, dw, db) in enumerate(zip(weights, biases, dweights, dbiases, strict=True)):
        if trace is not None:
            trace.phase("candidate_primal_forward")
        layer_input = activation
        coefficient = layer_input.square().sum(dim=1) + 1
        factors.append(coefficient)
        preactivation = torch.addmm(b, layer_input, w.T)
        mask = preactivation > 0 if layer + 1 < len(weights) else None
        if mask is not None:
            activation = preactivation.relu()
            masks.append(mask)

        if trace is not None:
            trace.phase("candidate_jvp")
        local = torch.addmm(db, layer_input, dw.T)
        preactivation_tangent = local if tangent is None else torch.addmm(local, tangent, w.T)
        tangent = preactivation_tangent if mask is None else preactivation_tangent * mask

        if projected:
            if trace is not None:
                trace.phase("projection_prepare")
            if mask is not None:
                local = local * mask
            block_square = local.square().sum(dim=1) / coefficient
            prefix_square = block_square if prefix_square is None else prefix_square + block_square
            tangents.append(preactivation_tangent)
            prefix_squares.append(prefix_square)
    if trace is not None:
        trace.phase("candidate_residual")
    residual = cross_entropy_residual(preactivation, labels)
    if trace is not None:
        trace.phase("candidate_jvp")
    dots = (residual * tangent).sum(dim=1)
    if trace is not None:
        trace.phase(None)
    return Query(t3.Forward(factors, masks, residual), dots, tuple(tangents), tuple(prefix_squares))


def operator_bound_squares(weights):
    """Squared operator bounds from ||W||_16, evaluated via the smaller weight Gram."""
    values = []
    for weight in weights[1:]:
        w = weight.to(dtype=torch.float64)
        transposed = w.T if w.shape[0] > w.shape[1] else w
        gram = transposed @ transposed.T
        gram2 = gram @ gram
        gram4 = gram2 @ gram2
        # ||G^4||_F^(1/4) = (sum_i sigma_i(W)^16)^(1/8) >= sigma_max(W)^2
        rounding_pad = 1 + 32 * max(w.shape) * torch.finfo(w.dtype).eps
        values.append(gram4.norm().sqrt().sqrt() * rounding_pad)
    return (0.0, *torch.stack(values).cpu().tolist()) if values else (0.0,)


def cosine_score(dots, squared):
    # Convention for a zero candidate gradient, or a zero validation mean, is score 0.
    denom = squared.sqrt().clamp_min(torch.finfo(dots.dtype).tiny)
    return torch.where(squared > 0, dots / denom, 0.0)


def full_rank(weights, query, k):
    squared = t3.full_squared_norms(weights, query.forward)
    return topk.top_index(cosine_score(query.dots, squared), k)


def score_bounds(dots, lower_sq, upper_sq, guard):
    tiny = torch.finfo(dots.dtype).tiny
    closest = (dots / lower_sq.sqrt().clamp_min(tiny)).clamp(-1, 1)
    farthest = (dots / upper_sq.sqrt().clamp_min(tiny)).clamp(-1, 1)
    # A negative numerator reverses the two score endpoints.
    lower, upper = torch.minimum(closest, farthest), torch.maximum(closest, farthest)
    inconsistent = (lower_sq > upper_sq) | ((upper_sq == 0) & (dots != 0))
    return torch.where(inconsistent, -1.0, lower) - guard, torch.where(inconsistent, 1.0, upper) + guard


def select_rows(values, active, total_rows):
    return values if len(active) == total_rows else values.index_select(0, active)


def staged_rank(weights, query, bounds, k, guard, trace=None):
    state = query.forward
    if trace is not None:
        trace.phase("nested_bound_factors")
    factors = [state.activation_factors[0]]
    for layer in range(1, len(weights)):
        factors.append(torch.add(state.activation_factors[layer], factors[-1], alpha=bounds[layer]))

    residual = state.residual
    total_rows = len(residual)
    active = torch.arange(total_rows, device=residual.device)
    deeper = torch.zeros_like(query.dots)
    dots = query.dots
    for layer in reversed(range(1, len(weights))):
        if trace is not None:
            trace.active_rows.append(len(active))
            trace.phase("score_intervals_and_kth_lower")
        delta_square = residual.square().sum(dim=1)
        coefficient = select_rows(state.activation_factors[layer], active, total_rows)
        observed = torch.addcmul(deeper, coefficient, delta_square)
        if len(active) > k:
            unknown_upper = select_rows(factors[layer], active, total_rows)
            upper_sq = torch.addcmul(deeper, unknown_upper, delta_square)
            lower_sq = observed
            if query.prefix_tangents:
                tangent = select_rows(query.prefix_tangents[layer], active, total_rows)
                prefix_dot = (residual * tangent).sum(dim=1)
                beta_sq = select_rows(query.prefix_direction_squares[layer], active, total_rows)
                projected_norm = prefix_dot.square() / beta_sq.clamp_min(torch.finfo(dots.dtype).tiny)
                projected_norm = torch.where(beta_sq > 0, projected_norm, 0.0)
                lower_sq = torch.maximum(lower_sq, deeper + projected_norm)
            lower, upper = score_bounds(dots, lower_sq, upper_sq, guard)
            cutoff = torch.topk(lower, k, sorted=False).values.amin()
            discard = upper < cutoff
            if trace is not None:
                trace.intervals.append((active, discard, lower_sq, upper_sq, lower, upper))
                trace.phase("compaction_and_mask_gather")
            keep = torch.nonzero(~discard, as_tuple=True)[0]
            if len(keep) < len(active):
                active = active.index_select(0, keep)
                residual = residual.index_select(0, keep)
                observed = observed.index_select(0, keep)
                dots = dots.index_select(0, keep)
        elif trace is not None:
            trace.phase("compaction_and_mask_gather")
        mask = select_rows(state.masks[layer - 1], active, total_rows)
        if trace is not None:
            trace.phase("survivor_reverse_matmul_and_mask")
        residual = residual @ weights[layer]
        residual.mul_(mask)
        deeper = observed

    if trace is not None:
        trace.active_rows.append(len(active))
        trace.phase("terminal_exact_norm_and_stable_sort")
    coefficient = select_rows(state.activation_factors[0], active, total_rows)
    squared = torch.addcmul(deeper, coefficient, residual.square().sum(dim=1))
    answer = active.index_select(0, topk.top_index(cosine_score(dots, squared), k))
    if trace is not None:
        trace.phase(None)
    return answer


def audit_equal(answer, expected):
    actual = answer.cpu()
    if not torch.equal(actual, expected):
        raise AssertionError(f"ordered top-k mismatch: got {actual.tolist()}, "
                             f"expected {expected.tolist()}")


def benchmark(operations, device, args, expected=None):
    names = list(operations)
    samples = {name: [] for name in names}
    for repeat in range(args.warmup + args.repeats):
        first = repeat % len(names)
        order = names[first:] + names[:first]
        for name in order:
            value, elapsed = t3.measure(operations[name], device)
            if expected is not None:
                audit_equal(value, expected)
            if repeat >= args.warmup:
                samples[name].append(elapsed)
    return {name: t3.timing(times) for name, times in samples.items()}


def moved(data, device, dtype):
    features, labels = data
    return features.to(device=device, dtype=dtype), labels.to(device=device)


def moved_model(fixture, device, dtype):
    return tuple(tuple(t.to(device=device, dtype=dtype) for t in group)
                 for group in (fixture.weights, fixture.biases))


def checkpoint_hash(fixture):
    digest = sha256()
    for tensor in (*fixture.weights, *fixture.biases):
        digest.update(tensor.contiguous().numpy().tobytes())
    return digest.hexdigest()


def fixture_list(path, wanted):
    requested = set(wanted)
    if any(name.startswith("digits") for name in requested):
        for fixture in t3.digit_fixtures(path, quick=requested == {"digits19"}):
            if f"digits{fixture.details['seed']}" in requested:
                yield fixture
    if any(name.startswith("wide") for name in requested):
        data = np.loadtxt(path, delimiter=",")
        for width in (192, 384):
            if f"wide{width}" in requested:
                model, datasets, splits, seconds = wide_fixture(data, 19, width)
                yield t3.Fixture(f"digits_19_w{width}", *model, datasets[1], datasets[2],
                                 {"seed": 19, "width": width, "anchor_steps": 160,
                                  "train_rows": 900, "split_sha256": splits,
                                  "training_wall_seconds": seconds,
                                  "digits_sha256": t3.DIGITS_SHA256})


def fp64_reference(fixture, ks, audit_rows):
    model = moved_model(fixture, "cpu", torch.float64)
    pool = moved(fixture.pool, "cpu", torch.float64)
    validation = moved(fixture.validation, "cpu", torch.float64)
    direction, validation_norm = validation_direction(model, validation)
    ref = forward_jvp(model, direction, pool)
    squared = t3.full_squared_norms(model[0], ref.forward)
    scores = cosine_score(ref.dots, squared)
    order = topk.top_index(scores, len(scores))
    if not bool(torch.isfinite(scores).all()):
        raise ArithmeticError("nonfinite reference cosine")
    if not bool((squared > 0).all()) or not float(validation_norm):
        raise ArithmeticError("expected nonzero gradients for the timing fixtures")

    _, jvp = torch.func.jvp(lambda params: topk.losses(params, *pool), (model,), (direction,))
    mean = topk.mean_model_direction(model, *validation)
    mean_error = max(float((a * validation_norm - b).abs().amax())
                     for dot_group, mean_group in zip(direction, mean, strict=True)
                     for a, b in zip(dot_group, mean_group, strict=True))
    jvp_error = float((jvp - ref.dots).abs().amax())

    audit_ids = torch.linspace(0, len(scores) - 1, min(audit_rows, len(scores))).long()
    cutoff_ids = torch.cat([order[max(0, k - 2):k + 2] for k in ks])
    audit_ids = torch.cat((audit_ids, cutoff_ids)).unique()
    head_direction = torch.cat([group[-1].flatten() for group in direction])
    body_direction = torch.cat([t.flatten() for group in direction for t in group[:-1]])
    norm_error, dot_error, score_error = 0.0, 0.0, 0.0
    for ids in audit_ids.split(24):
        features, labels = (t.index_select(0, ids) for t in pool)
        head, body = topk.gradients(model, features, labels)
        explicit_squared = head.square().sum(dim=1) + body.square().sum(dim=1)
        explicit_dots = head @ head_direction + body @ body_direction
        explicit_scores = cosine_score(explicit_dots, explicit_squared)
        norm_error = max(norm_error, float(((explicit_squared - squared[ids]).abs()
                                           / squared[ids]).amax()))
        dot_error = max(dot_error, float((explicit_dots - ref.dots[ids]).abs().amax()))
        score_error = max(score_error, float((explicit_scores - scores[ids]).abs().amax()))
    if max(mean_error, jvp_error, norm_error, dot_error, score_error) > 2e-10:
        raise ArithmeticError("explicit gradient, mean direction, or JVP failed the CPU FP64 audit")

    report = dict(explicit_candidate_rows=len(audit_ids), explicit_mean_gradient_max_abs_error=mean_error,
                  independent_torch_jvp_max_abs_error=jvp_error,
                  explicit_norm_sq_max_relative_error=norm_error,
                  explicit_normalized_dot_max_abs_error=dot_error,
                  explicit_cosine_max_abs_error=score_error,
                  validation_gradient_norm=float(validation_norm),
                  positive_cosines=int((scores > 0).sum()),
                  negative_cosines=int((scores < 0).sum()),
                  zero_cosines=int((scores == 0).sum()))
    return scores, squared, order, report


def traced_stage(weights, query, bounds, k, device, guard, reference, reference_sq, expected):
    trace = PhaseTrace(device)
    answer = staged_rank(weights, query, bounds, k, guard, trace)
    audit_equal(answer, expected)
    raw_norm_excursion = raw_score_excursion = 0.0
    rejected = []
    cutoff = reference[expected[-1]]
    for active, discard, lower_sq, upper_sq, lower, upper in trace.intervals:
        ids = active.cpu()
        truth_sq, truth = reference_sq[ids], reference[ids]
        lo_sq, hi_sq = lower_sq.cpu().double(), upper_sq.cpu().double()
        lo, hi = lower.cpu().double(), upper.cpu().double()
        norm_err = torch.maximum(lo_sq - truth_sq, truth_sq - hi_sq) / truth_sq
        score_err = torch.maximum(lo + guard - truth, truth - hi + guard)
        raw_norm_excursion = max(raw_norm_excursion, float(norm_err.amax()))
        raw_score_excursion = max(raw_score_excursion, float(score_err.amax()))
        if bool(((truth < lo) | (truth > hi)).any()):
            raise ArithmeticError("a padded cosine interval excluded its CPU FP64 reference")
        gone = ids[discard.cpu()]
        if len(gone) and not bool((reference[gone] < cutoff).all()):
            raise ArithmeticError("pruning removed a row at or above the reference kth score")
        rejected.append(len(gone))
    rows = trace.active_rows
    macs = sum(count * weight.numel()
               for count, weight in zip(rows[1:], reversed(weights[1:]), strict=True))
    return dict(rows_at_layers_output_to_input=rows, certified_discards_by_stage=rejected,
                terminal_fallback_rows=rows[-1], reverse_macs=macs,
                max_relative_raw_norm_sq_excursion_vs_cpu_fp64=raw_norm_excursion,
                max_absolute_raw_score_excursion_vs_cpu_fp64=raw_score_excursion,
                padded_score_intervals_containing_cpu_fp64=True,
                diagnostic_synchronized_wall_ms=trace.times)


def audit_edge_cases(device, dtype, guard):
    model = t3.model_tensors(([[1.0]], [[1.0], [-1.0]]), ([0.0], [0.0, 0.0]))
    model = tuple(tuple(p.to(device=device, dtype=dtype) for p in group) for group in model)
    x = torch.zeros((6, 1), dtype=dtype, device=device)
    y = torch.tensor([1, 0, 1, 0, 1, 0], device=device)
    bounds = operator_bound_squares(model[0])
    for validation, cases in (
        ((x[:1], y[1:2]), ((2, [1, 3]), (4, [1, 3, 5, 0]))),
        ((x[:2], y[:2]), ((3, [0, 1, 2]),)),
    ):
        direction, _ = validation_direction(model, validation)
        plain = forward_jvp(model, direction, (x, y))
        projected = forward_jvp(model, direction, (x, y), projected=True)
        for k, ids in cases:
            expected = torch.tensor(ids)
            audit_equal(full_rank(model[0], plain, k), expected)
            for query in (plain, projected):
                audit_equal(staged_rank(model[0], query, bounds, k, guard), expected)


def run_fixture(fixture, device, dtype, args):
    model = moved_model(fixture, device, dtype)
    weights = model[0]
    pool, validation = (moved(data, device, dtype) for data in (fixture.pool, fixture.validation))
    guard = GUARDS[dtype]
    reference, reference_sq, order, oracle = fp64_reference(fixture, args.ks, args.audit_rows)
    direction, _ = validation_direction(model, validation)
    prep = lambda projected=False: forward_jvp(model, direction, pool, projected=projected)
    plain, projected = prep(), prep(True)
    if not torch.equal(plain.dots, projected.dots):
        raise AssertionError("projection retention changed the shared JVP")
    bounds, first_bound_ms = t3.measure(lambda: operator_bound_squares(weights), device)
    found_sq = t3.full_squared_norms(weights, plain.forward)
    measured_scores = cosine_score(plain.dots, found_sq).cpu().double()
    if not bool(torch.isfinite(measured_scores).all()):
        raise ArithmeticError("nonfinite measured cosine")
    measured_error = float((measured_scores - reference).abs().amax())
    if measured_error > guard:
        raise ArithmeticError("measured cosines exceeded the fixed precision guard")
    shared_times = benchmark({
        "validation_mean_gradient_and_normalization": lambda: validation_direction(model, validation),
        "candidate_forward_and_jvp": prep,
        "candidate_forward_jvp_and_projection_prepare": lambda: prep(True),
        "checkpoint_operator_bounds": lambda: operator_bound_squares(weights),
    }, device, args)
    phase_times = {}
    for name in ("full", "projected"):
        trace = PhaseTrace(device)
        forward_jvp(model, direction, pool, projected=name == "projected", trace=trace)
        phase_times[name] = trace.times

    def rank(method, prepared, k, operator_bounds):
        if method == "full":
            return full_rank(weights, prepared, k)
        return staged_rank(weights, prepared, operator_bounds, k, guard)

    def end_to_end(method, k, refresh=False):
        operator_bounds = operator_bound_squares(weights) if refresh else bounds
        validation_mean, _ = validation_direction(model, validation)
        prepared = forward_jvp(model, validation_mean, pool, projected=method == "projected")
        return rank(method, prepared, k, operator_bounds)

    cases = []
    full_macs = len(reference) * sum(weight.numel() for weight in weights[1:])
    for k in args.ks:
        expected = order[:k]
        after_prep = {name: lambda name=name: rank(name, projected if name == "projected" else plain,
                                                  k, bounds) for name in METHODS}
        total_cached = {name: lambda name=name: end_to_end(name, k) for name in METHODS}
        total_fresh = {name: lambda name=name: end_to_end(name, k, refresh=name != "full")
                       for name in METHODS}
        measurements = dict(after_candidate_forward_and_jvp=benchmark(after_prep, device, args, expected),
                            end_to_end_cached_checkpoint_bounds=benchmark(total_cached, device, args, expected),
                            end_to_end_fresh_checkpoint_bounds=benchmark(total_fresh, device, args, expected))
        work = {"full": dict(terminal_fallback_rows=len(reference), reverse_macs=full_macs)}
        for name, prepared in (("staged", plain), ("projected", projected)):
            ledger = traced_stage(weights, prepared, bounds, k, device, guard,
                                  reference, reference_sq, expected)
            ledger["reverse_mac_fraction"] = ledger["reverse_macs"] / full_macs
            work[name] = ledger
        cases.append(dict(k=k, reference_cutoff=float(reference[order[k - 1]]),
                          reference_boundary_gap=float(reference[order[k - 1]] - reference[order[k]]),
                          ordered_top_k_sha256=sha256(expected.numpy().astype("<i8").tobytes()).hexdigest(),
                          timings=measurements, work=work))
        hot = measurements["end_to_end_cached_checkpoint_bounds"]
        print(f"{fixture.name} k={k} full/staged/projected cached ms "
              + "/".join(f"{hot[method]['median_ms']:.3f}" for method in METHODS)
              + f", reverse fractions {work['staged']['reverse_mac_fraction']:.3f}/"
                f"{work['projected']['reverse_mac_fraction']:.3f}", flush=True)

    return dict(fixture=fixture.name, details=fixture.details, checkpoint_sha256=checkpoint_hash(fixture),
                layer_widths=[weights[0].shape[1], *(weight.shape[0] for weight in weights)],
                candidate_rows=len(pool[0]), validation_rows=len(validation[0]),
                operator_bound_squares=bounds, first_bound_build_wall_ms=first_bound_ms,
                shared_phase_wall=shared_times, candidate_diagnostic_synchronized_wall_ms=phase_times,
                oracle=oracle, max_measured_cosine_error_vs_cpu_fp64=measured_error, cases=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", required=True, type=Path)
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--dtype", choices=("float32", "float64"), default="float64")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--warmup", type=int, default=3)
    parser.add_argument("--repeats", type=int, default=9)
    parser.add_argument("--ks", type=int, nargs="+", default=(1, 5, 16, 64))
    parser.add_argument("--fixtures", nargs="+", choices=FIXTURE_NAMES, default=FIXTURE_NAMES)
    parser.add_argument("--audit-rows", type=int, default=24,
                        help="uniform deterministic CPU FP64 autograd sample, plus cutoff neighbors")
    parser.add_argument("--output", required=True, type=Path)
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
                  device=str(device), dtype=args.dtype, guard=GUARDS[dtype],
                  cross_entropy_target_residual="negative non-target probability mass",
                  torch=torch.__version__, numpy=np.__version__, python=platform.python_version(),
                  platform=platform.platform(), processor=platform.processor(),
                  accelerator=torch.cuda.get_device_name(device) if device.type == "cuda" else None,
                  threads=args.threads, warmup=args.warmup, repeats=args.repeats, k_values=args.ks,
                  edge_cases_signed_cutoff_stable_ties_and_zero_direction=True, results=[])
    with torch.no_grad():
        audit_edge_cases(device, dtype, GUARDS[dtype])
        for fixture in fixture_list(args.digits, args.fixtures):
            report["results"].append(run_fixture(fixture, device, dtype, args))
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
