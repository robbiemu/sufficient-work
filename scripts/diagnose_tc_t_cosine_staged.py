#!/usr/bin/env python3
"""Measure a one-stage anchor screen and replay clairvoyant interval cost floors."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import torch

import replay_tc_t_cosine_staged as cosine
import replay_tc_t3 as t3
import replay_tc_t_full_topk as topk


def dense_layer_intervals(weights, projected_query, bounds, guard):
    """Record every row's intervals in an untimed, uncompacted reverse pass."""
    state = projected_query.forward
    factors = [state.activation_factors[0]]
    for layer in range(1, len(weights)):
        factors.append(torch.add(state.activation_factors[layer], factors[-1], alpha=bounds[layer]))

    residual = state.residual
    dots = projected_query.dots
    deeper = torch.zeros_like(dots)
    pairs = {"staged": [], "projected": []}
    for layer in reversed(range(1, len(weights))):
        delta_square = residual.square().sum(dim=1)
        observed = torch.addcmul(deeper, state.activation_factors[layer], delta_square)
        upper = torch.addcmul(deeper, factors[layer], delta_square)
        prefix_dot = (residual * projected_query.prefix_tangents[layer]).sum(dim=1)
        beta = projected_query.prefix_direction_squares[layer]
        projected = torch.where(beta > 0, prefix_dot.square() / beta.clamp_min(torch.finfo(dots.dtype).tiny),
                                0.0)
        for name, lower in (("staged", observed), ("projected", torch.maximum(observed, deeper + projected))):
            pairs[name].append(cosine.score_bounds(dots, lower, upper, guard))
        residual = (residual @ weights[layer]) * state.masks[layer - 1]
        deeper = observed
    exact = cosine.cosine_score(dots, torch.addcmul(deeper, state.activation_factors[0],
                                                    residual.square().sum(dim=1)))
    for levels in pairs.values():
        levels.append((exact, exact))
    return pairs, exact


def stable_separator_floor(levels, exact, k, work):
    """Enumerate all exact lexicographic insertion positions at this precision.

    Every possible separating cutoff has the same certification predicates
    as one insertion position between successive endpoint keys.
    """
    exact = np.asarray(exact, dtype=np.float64)
    order = np.argsort(-exact, kind="stable")
    inside = np.zeros(len(exact), dtype=bool)
    inside[order[:k]] = True
    inside_boundary, outside_boundary = order[k - 1:k + 1]
    lower_key = (exact[outside_boundary], -int(outside_boundary))
    upper_key = (exact[inside_boundary], -int(inside_boundary))
    endpoints = {
        (float(value), -row)
        for pair in levels for side in pair
        for row, value in enumerate(side)
    }
    endpoint_keys = sorted(endpoints | {lower_key, upper_key})
    positions = {key: i for i, key in enumerate(endpoint_keys)}
    lo_keys = np.asarray([[positions[(float(x), -row)] for row, x in enumerate(a)]
                          for a, _ in levels])
    hi_keys = np.asarray([[positions[(float(x), -row)] for row, x in enumerate(b)]
                          for _, b in levels])
    min_position, max_position = positions[lower_key], positions[upper_key]
    if min_position >= max_position:
        raise ArithmeticError("the reference did not provide distinct lexicographic keys")

    best_set_cost, best_rejection_cost = None, None
    for position in range(min_position, max_position):
        # The cutoff leaves all keys <= endpoint_keys[position] on the outside.
        certifiable = np.where(inside[None, :], lo_keys > position, hi_keys <= position)
        if not bool(certifiable[-1].all()):
            raise ArithmeticError("terminal exact keys cannot certify the indicated true set")
        depths = certifiable.argmax(axis=0)
        cost = work[depths]
        set_cost = int(cost.sum())
        reject_cost = int(cost[~inside].sum() + k * work[-1])
        if best_set_cost is None or set_cost < best_set_cost[0]:
            best_set_cost = (set_cost, position, depths.copy())
        if best_rejection_cost is None or reject_cost < best_rejection_cost[0]:
            depths[inside] = len(work) - 1
            best_rejection_cost = (reject_cost, position, depths)

    def describe(solution):
        macs, position, depths = solution
        return dict(reverse_macs=int(macs), reverse_mac_fraction=float(macs / (len(exact) * work[-1])),
                    separating_key_after=endpoint_keys[position],
                    separating_key_before=endpoint_keys[position + 1],
                    selected_rows_first_certified_by_depth=np.bincount(depths[inside], minlength=len(work)).tolist(),
                    excluded_rows_first_certified_by_depth=np.bincount(depths[~inside], minlength=len(work)).tolist())

    return dict(separator_positions_tested=max_position - min_position,
                both_sides=describe(best_set_cost),
                rejection_and_exact_winners=describe(best_rejection_cost))


def subset_scores(weights, query, ids):
    subset = t3.Forward(
        [row.index_select(0, ids) for row in query.forward.activation_factors],
        [row.index_select(0, ids) for row in query.forward.masks],
        query.forward.residual.index_select(0, ids),
    )
    squared = t3.full_squared_norms(weights, subset)
    return cosine.cosine_score(query.dots.index_select(0, ids), squared)


def positive_cosine_upper(dots, squared):
    denom = squared.sqrt().clamp_min(torch.finfo(dots.dtype).tiny)
    # A score with a nonpositive numerator is always at most zero.
    return (dots.clamp_min(0) / denom).clamp_max(1)


def exact_tail_scores(weights, query, ids, residual, squared):
    """Continue after the first reverse affine, retaining the output and head-hidden norms."""
    state = query.forward
    residual = residual.index_select(0, ids)
    squared = squared.index_select(0, ids)
    for layer in reversed(range(1, len(weights) - 1)):
        residual = residual @ weights[layer]
        residual.mul_(state.masks[layer - 1].index_select(0, ids))
        coefficient = state.activation_factors[layer - 1].index_select(0, ids)
        squared.addcmul_(coefficient, residual.square().sum(dim=1))
    return cosine.cosine_score(query.dots.index_select(0, ids), squared)


def anchored_rank(weights, query, k, guard, trace=None, depth_one=False):
    """Perform one-sided screening after the output or first reverse affine."""
    if trace is not None:
        trace.phase("head_upper_and_anchor_selection")
    state = query.forward
    head_squared = state.residual.square().sum(dim=1) * state.activation_factors[-1]
    optimistic = positive_cosine_upper(query.dots, head_squared)
    # Both variants choose exactly the same anchors from the head bounds.
    anchor_ids = topk.top_index(optimistic, k)
    if depth_one:
        if trace is not None:
            trace.phase("dense_output_reverse_and_second_norm_lower_bound")
        residual = state.residual @ weights[-1]
        residual.mul_(state.masks[-1])
        squared = torch.addcmul(head_squared, state.activation_factors[-2],
                               residual.square().sum(dim=1))
        optimistic = positive_cosine_upper(query.dots, squared)

    def evaluate(ids):
        if depth_one:
            return exact_tail_scores(weights, query, ids, residual, squared)
        return subset_scores(weights, query, ids)

    if trace is not None:
        trace.phase("anchor_exact_reverse")
    anchor_scores = evaluate(anchor_ids)
    cutoff = anchor_scores.amin() - guard

    if trace is not None:
        trace.phase("screen_and_compaction")
    keep = optimistic + guard >= cutoff
    keep.index_fill_(0, anchor_ids, False)
    fallback_ids = torch.nonzero(keep, as_tuple=True)[0]
    exact_scores = torch.full_like(query.dots, -torch.inf)
    exact_scores.index_copy_(0, anchor_ids, anchor_scores)

    if trace is not None:
        trace.phase("fallback_reverse_and_stable_sort")
        trace.active_rows.extend((len(anchor_ids), len(fallback_ids)))
    if len(fallback_ids):
        exact_scores.index_copy_(0, fallback_ids, evaluate(fallback_ids))
    answer = topk.top_index(exact_scores, k)
    if trace is not None:
        trace.phase(None)
    return answer


def audit_edge_cases(device, dtype, guard):
    # All rows are ties within each of the positive and negative score groups.
    model = t3.model_tensors(([[1.0]], [[1.0], [-1.0]]), ([0.0], [0.0, 0.0]))
    model = tuple(tuple(p.to(device=device, dtype=dtype) for p in group) for group in model)
    x = torch.zeros((6, 1), dtype=dtype, device=device)
    y = torch.tensor([1, 0, 1, 0, 1, 0], device=device)
    for validation, cases in (
        ((x[:1], y[1:2]), ((2, [1, 3]), (4, [1, 3, 5, 0]))),
        ((x[:2], y[:2]), ((3, [0, 1, 2]),)),
    ):
        direction, _ = cosine.validation_direction(model, validation)
        query = cosine.forward_jvp(model, direction, (x, y))
        for k, ids in cases:
            for depth_one in (False, True):
                answer = anchored_rank(model[0], query, k, guard, depth_one=depth_one)
                cosine.audit_equal(answer, torch.tensor(ids))


def run_fixture(fixture, device, dtype, args):
    model = cosine.moved_model(fixture, device, dtype)
    weights = model[0]
    validation, pool = (cosine.moved(data, device, dtype) for data in (fixture.validation, fixture.pool))
    guard = cosine.GUARDS[dtype]
    reference, _, order, autograd = cosine.fp64_reference(fixture, args.ks, args.audit_rows)
    mean, _ = cosine.validation_direction(model, validation)
    plain = cosine.forward_jvp(model, mean, pool)
    projected = cosine.forward_jvp(model, mean, pool, projected=True)
    bounds = cosine.operator_bound_squares(weights)
    intervals, exact = dense_layer_intervals(weights, projected, bounds, guard)
    work = np.cumsum([0, *(weight.numel() for weight in reversed(weights[1:]))], dtype=np.int64)
    intervals_on_cpu = {
        name: np.asarray([(lo.cpu().double().numpy(), hi.cpu().double().numpy()) for lo, hi in levels])
        for name, levels in intervals.items()
    }
    for levels in intervals_on_cpu.values():
        if np.any((levels[:-1, 0] > reference.numpy()) | (levels[:-1, 1] < reference.numpy())):
            raise ArithmeticError("an all-depth score interval missed its CPU FP64 reference")
    cpu_exact = exact.cpu().double().numpy()

    def full_query(method, k):
        direction, _ = cosine.validation_direction(model, validation)
        query = cosine.forward_jvp(model, direction, pool)
        if method == "full":
            return cosine.full_rank(weights, query, k)
        return anchored_rank(weights, query, k, guard, depth_one=method == "anchored_depth1")

    cases = []
    for k in args.ks:
        expected = order[:k]
        cosine.audit_equal(topk.top_index(exact, k), expected)
        after = {
            "full": lambda: cosine.full_rank(weights, plain, k),
            "anchored": lambda: anchored_rank(weights, plain, k, guard),
        }
        if args.anchor_depth1:
            after["anchored_depth1"] = lambda: anchored_rank(weights, plain, k, guard, depth_one=True)
        total = {name: lambda name=name: full_query(name, k) for name in after}
        anchor_details = {}
        for name in after:
            if name == "full":
                continue
            depth_one = name == "anchored_depth1"
            trace = cosine.PhaseTrace(device)
            cosine.audit_equal(anchored_rank(weights, plain, k, guard, trace,
                                            depth_one=depth_one), expected)
            seeds, fallback = trace.active_rows
            prefix_macs = int(work[1]) if depth_one else 0
            dense_macs = len(exact) * prefix_macs
            tail_macs = (seeds + fallback) * int(work[-1] - prefix_macs)
            anchor_details[name] = dict(anchors=seeds, fallback=fallback, macs=dense_macs + tail_macs,
                                        fraction=(dense_macs + tail_macs) / (len(exact) * work[-1]),
                                        diagnostic_synchronized_wall_ms=trace.times)
        after_times = cosine.benchmark(after, device, args, expected)
        total_times = cosine.benchmark(total, device, args, expected)
        floors = {name: stable_separator_floor(levels, cpu_exact, k, work)
                  for name, levels in intervals_on_cpu.items()}
        first_anchor = anchor_details["anchored"]
        cases.append(dict(k=k, anchored_seeds=first_anchor["anchors"], anchored_fallback=first_anchor["fallback"],
                          anchored_reverse_fraction=first_anchor["fraction"],
                          after_candidate_forward_and_jvp=after_times, end_to_end=total_times,
                          diagnostic_anchor_synchronized_wall_ms=first_anchor["diagnostic_synchronized_wall_ms"],
                          anchored_reverse_work=anchor_details, clairvoyant_cost_floors=floors))
        counts = "/".join(str(v["anchors"] + v["fallback"]) for v in anchor_details.values())
        times = "/".join(f"{v['median_ms']:.3f}" for v in total_times.values())
        print(f"{fixture.name} k={k} anchor exact rows {counts} of {len(exact)}, "
              f"total full/anchor wall {times} ms, "
              f"staged clairvoyant reverse fraction {floors['staged']['both_sides']['reverse_mac_fraction']:.3f}",
              flush=True)
    return (dict(fixture=fixture.name, checkpoint_sha256=cosine.checkpoint_hash(fixture), autograd=autograd,
                 reverse_macs_per_row_by_depth=work.tolist(), cases=cases),
            {f"{fixture.name}_scores": cpu_exact,
             **{f"{fixture.name}_{name}_intervals": values for name, values in intervals_on_cpu.items()}})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--intervals", type=Path, help="optional compressed arrays for independent sweeps")
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--dtype", choices=("float32", "float64"), default="float64")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--warmup", type=int, default=3)
    parser.add_argument("--repeats", type=int, default=9)
    parser.add_argument("--ks", type=int, nargs="+", default=(1, 5, 16, 64))
    parser.add_argument("--fixtures", nargs="+", choices=cosine.FIXTURE_NAMES, default=cosine.FIXTURE_NAMES)
    parser.add_argument("--audit-rows", type=int, default=24)
    parser.add_argument("--anchor-depth1", action="store_true",
                        help="also compare a single compact after a dense output-layer reverse")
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
                  main_replay_sha256=sha256(Path(cosine.__file__).read_bytes()).hexdigest(),
                  torch=torch.__version__, numpy=np.__version__, device=str(device), dtype=args.dtype,
                  threads=args.threads, warmup=args.warmup, repeats=args.repeats,
                  cutoffs=args.ks, results=[])
    arrays = {}
    with torch.no_grad():
        audit_edge_cases(device, dtype, cosine.GUARDS[dtype])
        for fixture in cosine.fixture_list(args.digits, args.fixtures):
            results, intervals = run_fixture(fixture, device, dtype, args)
            report["results"].append(results)
            if args.intervals is not None:
                arrays.update(intervals)
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    if args.intervals is not None:
        np.savez_compressed(args.intervals, **arrays)


if __name__ == "__main__":
    main()
