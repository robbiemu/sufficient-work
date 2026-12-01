#!/usr/bin/env python3
"""Trained wide digits checkpoint replay. Put the T3 and drift modules on PYTHONPATH."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
import torch

import replay_tc_t3 as base
import replay_tc_t3_drift as drift
import replay_tc_t3_drift_forward as observed
import replay_tc_t3_drift_gates as gate
from audit_tc_t3_drift_overlap import autograd_scores


WIDTHS = (192, 384)
ANCHOR_STEPS = 160
CHECKPOINT_STEPS = (1, 4, 16)
LEARNING_RATE = 0.2
SEEDS = (19, 37, 83)
MODES = ("equal_only", "maximum", "energy")
METHODS = ("full", "staged", *MODES)


def fixture(data, seed, width):
    ids = np.split(np.random.default_rng(seed).permutation(len(data)), (900, 1200))
    x = data[:, :-1] / 16
    x -= x[ids[0]].mean(0)
    y = data[:, -1].astype(np.int64)
    datasets = tuple(base.data_tensors(x[i], y[i]) for i in ids)
    layers = (x.shape[1], width, width, width, 10)
    rng = np.random.default_rng(seed)
    pairs = list(zip(layers, layers[1:]))
    weights = tuple(torch.from_numpy(rng.normal(size=(outgoing, incoming))
                                      * np.sqrt(2 / incoming))
                    for incoming, outgoing in pairs)
    biases = tuple(torch.zeros(outgoing, dtype=torch.float64) for _, outgoing in pairs)
    start = perf_counter()
    (_, anchor), = drift.continuation((weights, biases), datasets[0], [ANCHOR_STEPS],
                                      LEARNING_RATE, False)
    training_seconds = perf_counter() - start
    split_sha256 = [sha256(i.astype("<i8").tobytes()).hexdigest() for i in ids]
    return anchor, datasets, split_sha256, training_seconds


def health(model64, part):
    weights, biases = model64
    x, labels = part
    x = x.double()
    for w, b in zip(weights[:-1], biases[:-1], strict=True):
        x = torch.addmm(b, x, w.T).relu()
    logits = torch.addmm(biases[-1], x, weights[-1].T)
    correct = int((logits.argmax(1) == labels).sum())
    return dict(rows=len(labels), correct=correct, accuracy=correct / len(labels),
                cross_entropy=float(torch.nn.functional.cross_entropy(logits, labels)))


def independent_reference(model64, host_parts, cuts):
    states = [base.forward(*model64, x.double(), y) for x, y in host_parts]
    scores = [autograd_scores(model64, part) for part in host_parts]
    analytic = [base.full_squared_norms(model64[0], state) for state in states]
    error = max(relative_difference(a, s) for a, s in zip(analytic, scores, strict=True))
    if error > 1e-10 or not all(bool(torch.isfinite(s).all()) for s in scores):
        raise ArithmeticError(f"independent FP64 relative score discrepancy {error}")
    for cut in cuts:
        base.audit_decisions([a > cut for a in analytic], [s > cut for s in scores])
    return states, scores, error


def relative_difference(a, b):
    return float(((a.cpu().double() - b).abs() / b.abs().clamp_min(1)).max())


def flips_between(past_masks, current_masks):
    return torch.stack([a.ne(b).sum(1)
                        for a, b in zip(past_masks, current_masks, strict=True)])


def evaluate_interval(gains, dw, cache, state, mode):
    if mode == "equal_only":
        changed, lower, upper = observed.predicted(gains, dw, cache.base, state)
        return ~changed, lower, upper
    lower, upper = gate.intervals(gains, dw, cache, state, mode)
    return None, lower, upper


def classify_rows(gains, dw, cache, state, mode, cutoff, diagnostics=False):
    eligible, lower, upper = evaluate_interval(gains, dw, cache, state, mode)
    guard = base.GUARD * max(1, abs(cutoff))
    yes, no = lower > cutoff + guard, upper <= cutoff - guard
    if eligible is not None:
        yes &= eligible
        no &= eligible
    ids = torch.nonzero(~(yes | no), as_tuple=True)[0]
    if diagnostics:
        return yes, no, ids, eligible, lower, upper
    return yes, ids


def finish(weights, state, selection, cutoff):
    yes, ids = selection
    if len(ids) == len(yes):
        return base.full_squared_norms(weights, state) > cutoff
    decisions = yes.clone()
    if len(ids):
        decisions.index_copy_(0, ids, observed.score_from_state(weights, state, ids) > cutoff)
    return decisions


def fallback_ledger(weights, states, bound_squares, cutoff, truth):
    traces = [base.Trace(state.residual.device) for state in states]
    decisions = [base.staged_decisions(weights, state, bound_squares, cutoff, trace)
                 for state, trace in zip(states, traces, strict=True)]
    base.audit_decisions(decisions, truth)
    rows_in_stage = [0] * len(weights)
    accepted_in_stage = [0] * len(weights)
    rejected_in_stage = [0] * len(weights)
    first_sets = []
    for trace in traces:
        first_sets.append(trace.layers[0][3] | trace.layers[0][4])
        for stage, (ids, _, _, yes, no) in enumerate(trace.layers):
            rows_in_stage[stage] += len(ids)
            accepted_in_stage[stage] += int(yes.sum())
            rejected_in_stage[stage] += int(no.sum())
    macs = sum(n * w.numel() for n, w in zip(rows_in_stage[1:],
                                              reversed(weights[1:]), strict=True))
    return first_sets, dict(rows_in_stage=rows_in_stage, accepted_in_stage=accepted_in_stage,
                            rejected_in_stage=rejected_in_stage,
                            early_certified_yes=accepted_in_stage[0],
                            early_certified_no=rejected_in_stage[0],
                            unique_fallback_rows=rows_in_stage[1], reverse_macs=macs)


def cached_ledger(weights, states, select, cutoff, reference, shared, previous,
                  flip_counts, t3_early):
    details = [select(i, s, diagnostics=True) for i, s in enumerate(states)]
    selected = [(yes, ids) for yes, _, ids, *_ in details]
    truth = [ref > cutoff for ref in reference]
    base.audit_decisions([finish(weights, s, sel, cutoff)
                          for s, sel in zip(states, selected, strict=True)], truth)
    counts = dict(early_certified_yes=0, early_certified_no=0, unique_fallback_rows=0,
                  certified_changed_gate_rows=0, certified_changed_cutoff_rows=0,
                  certified_by_both=0, certified_only_by_cached=0,
                  certified_only_by_current_t3_early=0, neither_certifies=0,
                  changed_cutoff_only_by_cached=0)
    fresh_excursion = shared_excursion = 0.0
    for (yes, no, ids, eligible, low, high), ref, sh, old, flip, t3 in zip(
            details, reference, shared, previous, flip_counts, t3_early, strict=True):
        certified = (yes | no).cpu()
        changed_cutoff = (ref > cutoff).ne(old > cutoff)
        t3 = t3.cpu()
        predicates = dict(early_certified_yes=yes, early_certified_no=no,
                          certified_changed_gate_rows=certified & flip.gt(0).cpu(),
                          certified_changed_cutoff_rows=certified & changed_cutoff,
                          certified_by_both=certified & t3,
                          certified_only_by_cached=certified & ~t3,
                          certified_only_by_current_t3_early=~certified & t3,
                          neither_certifies=~certified & ~t3,
                          changed_cutoff_only_by_cached=certified & ~t3 & changed_cutoff)
        for key, indicator in predicates.items():
            counts[key] += int(indicator.sum())
        counts["unique_fallback_rows"] += len(ids)
        eligible = torch.ones_like(ref, dtype=torch.bool) if eligible is None else eligible.cpu()
        if bool(eligible.any()):
            endpoints = low.cpu().double()[eligible], high.cpu().double()[eligible]
            fresh_excursion = max(fresh_excursion,
                                  base.relative_excursion(*endpoints, ref[eligible]))
            shared_excursion = max(shared_excursion,
                                   base.relative_excursion(*endpoints, sh[eligible]))
    if max(fresh_excursion, shared_excursion) > base.GUARD:
        raise ArithmeticError(f"cached interval excursions fresh={fresh_excursion}, "
                              f"shared={shared_excursion}")
    counts.update(reverse_macs=counts["unique_fallback_rows"]
                               * sum(w.numel() for w in weights[1:]),
                  max_relative_excursion_fresh=fresh_excursion,
                  max_relative_excursion_shared=shared_excursion)
    return selected, counts


def crossover(times, certificate, fallback, forward, refresh, rows, fallback_rows):
    full_after = times["full_after"]["median_ms"]
    full_total = times["full_total"]["median_ms"]
    cert_ms = certificate["median_ms"]
    refresh_ms = refresh["median_ms"]
    reverse_budget = full_after - cert_ms - refresh_ms
    # An optimistic accounting model for this eager certificate. At zero fallback
    # it charges the measured complete classification + compaction and refresh.
    return dict(certificate_only_wall=certificate, known_ids_fallback_wall=fallback,
                zero_fallback_after_estimate_ms=cert_ms + refresh_ms,
                zero_fallback_total_estimate_ms=forward["median_ms"] + cert_ms + refresh_ms,
                optimistic_after_speedup_ceiling=full_after / (cert_ms + refresh_ms),
                optimistic_total_speedup_ceiling=full_total / (forward["median_ms"]
                                                                 + cert_ms + refresh_ms),
                reverse_wall_budget_ms=reverse_budget,
                max_fallback_fraction_if_linear=max(0.0, reverse_budget / full_after),
                actual_fallback_fraction=fallback_rows / rows)


def run_checkpoint(current_cpu, anchor, prepared, old_states, old_scores,
                   validation, host_parts, parts, step, cuts, args, device):
    current = drift.snapshot(current_cpu, device)
    current64 = drift.snapshot(current_cpu, "cpu", torch.float64)
    weights = current[0]
    ref_states, reference, autograd_error = independent_reference(current64, host_parts, cuts)

    def forward_batches():
        return (base.forward(*current, *part) for part in parts)

    states = list(forward_batches())
    _, forward_wall = drift.wall(lambda: list(forward_batches()), device, args.repeats)
    analytical = list(zip(ref_states, reference, strict=True))
    shared, precision_bits, precision_rows = base.reference_checks(current64[0], analytical, states)
    exact_flips = [flips_between(old.masks, new.masks)
                   for old, new in zip(old_states, ref_states, strict=True)]
    old32_masks = [cache.base.masks for cache in prepared["equal_only"][1]]
    measured_flips = [flips_between(old, new.masks)
                      for old, new in zip(old32_masks, states, strict=True)]
    flips_per_row = [f.sum(0) for f in measured_flips]
    count_disagreements = sum(int(a.cpu().ne(b).sum())
                              for a, b in zip(measured_flips, exact_flips, strict=True))
    flip_status_disagreements = sum(int(a.gt(0).cpu().ne(b.sum(0).gt(0)).sum())
                                   for a, b in zip(flips_per_row, exact_flips, strict=True))
    max_full_error = max(relative_difference(base.full_squared_norms(weights, s), ref)
                         for s, ref in zip(states, reference, strict=True))

    refresh = lambda: observed.changes(anchor, current)
    dw, first_refresh = base.measure(refresh, device)
    _, refresh_wall = drift.wall(refresh, device, args.repeats)
    stage_refresh = lambda: base.spectral_bound_squares(weights)
    bound_squares, first_stage_refresh = base.measure(stage_refresh, device)
    _, stage_refresh_wall = drift.wall(stage_refresh, device, args.repeats)
    rows = sum(len(s.residual) for s in states)
    full_work = rows * sum(w.numel() for w in weights[1:])
    cases = []

    for q, cutoff in zip(base.QUANTILES, cuts, strict=True):
        truth = [ref > cutoff for ref in reference]
        accepted = sum(int(t.sum()) for t in truth)
        if accepted in (0, rows):
            raise AssertionError(f"nontrivial cutoff required: step={step} q={q} accepted={accepted}")
        first_sets, stage_ledger = fallback_ledger(weights, states, bound_squares, cutoff, truth)
        diagnostics = {"full": dict(unique_fallback_rows=rows, reverse_macs=full_work),
                       "staged": stage_ledger}

        def full(prepared_states):
            return [base.full_squared_norms(weights, s) > cutoff for s in prepared_states]

        def staged(prepared_states):
            return [base.staged_decisions(weights, s, bound_squares, cutoff)
                    for s in prepared_states]

        def select(mode, i, state, diagnostics=False):
            gains, caches = prepared[mode]
            return classify_rows(gains, dw, caches[i], state, mode, cutoff, diagnostics)

        def query(mode, prepared_states):
            return [finish(weights, s, select(mode, i, s), cutoff)
                    for i, s in enumerate(prepared_states)]

        choices = {}
        ops = {"full_after": lambda: full(states), "full_total": lambda: full(forward_batches()),
               "staged_after": lambda: staged(states),
               "staged_total": lambda: staged(forward_batches())}
        for mode in MODES:
            choices[mode], diagnostics[mode] = cached_ledger(
                weights, states, lambda i, s, diagnostics, mode=mode: select(mode, i, s, diagnostics),
                cutoff, reference, shared, old_scores, flips_per_row, first_sets)
            ops[mode + "_after"] = lambda m=mode: query(m, states)
            ops[mode + "_total"] = lambda m=mode: query(m, forward_batches())

        if not (diagnostics["energy"]["unique_fallback_rows"]
                <= diagnostics["maximum"]["unique_fallback_rows"]
                <= diagnostics["equal_only"]["unique_fallback_rows"]):
            raise AssertionError("cached coverage counts violate interval containment")
        times = drift.timed(ops, truth, device, args)
        timing_limits = {}
        for mode in MODES:
            _, cert_wall = drift.wall(
                lambda m=mode: [select(m, i, s) for i, s in enumerate(states)],
                device, args.repeats)
            _, fallback_wall = drift.wall(
                lambda m=mode: [finish(weights, s, choice, cutoff)
                                for s, choice in zip(states, choices[m], strict=True)],
                device, args.repeats)
            timing_limits[mode] = crossover(times, cert_wall, fallback_wall, forward_wall,
                                             refresh_wall, rows,
                                             diagnostics[mode]["unique_fallback_rows"])
        cases.append(dict(q=q, cutoff=cutoff, accepted_rows=accepted,
                          decision_sha256=drift.digest(truth),
                          anchor_cutoff_changes=sum(int((a.gt(cutoff) != t).sum())
                                                    for a,t in zip(old_scores, truth, strict=True)),
                          methods=diagnostics, wall=times, timing_limits=timing_limits))

    parameter_drift = [[float((new.double() - old.detach().cpu().double()).norm())
                        for new, old in zip(current_group, anchor_group, strict=True)]
                       for current_group, anchor_group in zip(current_cpu, anchor, strict=True)]
    if not all(norm > 0 for group in parameter_drift for norm in group):
        raise AssertionError("every weight and bias tensor must move")
    exact_change = sum(int(f.sum(0).gt(0).sum()) for f in exact_flips)
    case = cases[1]
    checkpoints = dict(steps=step, checkpoint_sha256=drift.digest([*current_cpu[0], *current_cpu[1]]),
                       validation=health(current64, validation),
                       parameter_displacement_frobenius_weight_and_bias=parameter_drift,
                       common_forward_wall=forward_wall,
                       first_drift_refresh_ms=first_refresh, drift_refresh_wall=refresh_wall,
                       first_t3_refresh_ms=first_stage_refresh, t3_refresh_wall=stage_refresh_wall,
                       t3_bound_squares=bound_squares, actual_flip_rows_fp64=exact_change,
                       actual_flip_bits_fp64_by_layer=sum(f.sum(1) for f in exact_flips).tolist(),
                       actual_flip_rows_measured=sum(int(f.gt(0).sum()) for f in flips_per_row),
                       actual_flip_bits_measured_by_layer=sum(f.sum(1) for f in measured_flips).tolist(),
                       current_mask_bit_disagreements_vs_fp64=precision_bits,
                       current_mask_row_disagreements_vs_fp64=precision_rows,
                       gate_flip_count_disagreements_vs_fp64=count_disagreements,
                       gate_flip_status_row_disagreements_vs_fp64=flip_status_disagreements,
                       max_relative_score_error_measured=max_full_error,
                       independent_fp64_score_audit_rows=rows,
                       max_relative_score_error_fp64_independent=autograd_error,
                       cases=cases)
    print(f"  +{step} valid={checkpoints['validation']['accuracy']:.3%} "
          f"flips={exact_change}/{rows} p50 fallback "
          + " ".join(f"{m}={case['methods'][m]['unique_fallback_rows']}" for m in METHODS)
          + "; total ms "
          + " ".join(f"{m}={case['wall'][m + '_total']['median_ms']:.3f}" for m in METHODS),
          flush=True)
    return checkpoints


def trajectories(anchor_full, build_wall, checkpoints):
    totals = []
    for i, q in enumerate(base.QUANTILES):
        case_list = [checkpoint["cases"][i] for checkpoint in checkpoints]
        baseline = anchor_full["median_ms"] + sum(c["wall"]["full_total"]["median_ms"]
                                                  for c in case_list)
        t3_time = anchor_full["median_ms"] + sum(c["wall"]["staged_total"]["median_ms"]
                                                 + ch["t3_refresh_wall"]["median_ms"]
                                                 for c, ch in zip(case_list, checkpoints, strict=True))
        cached = {}
        for mode in MODES:
            build = build_wall[mode]["wall"]["median_ms"]
            updates = [c["wall"][mode + "_total"]["median_ms"]
                       + ch["drift_refresh_wall"]["median_ms"]
                       for c, ch in zip(case_list, checkpoints, strict=True)]
            cached[mode] = dict(anchor_cache_services_anchor_query_ms=build + sum(updates),
                                separate_cache_pass_after_anchor_query_ms=anchor_full["median_ms"]
                                                                         + build + sum(updates),
                                modeled_zero_fallback_cache_services_anchor_query_ms=build + sum(
                                    c["timing_limits"][mode]["zero_fallback_total_estimate_ms"]
                                    for c in case_list))
        totals.append(dict(q=q, baseline_full_ms=baseline, original_staged_t3_ms=t3_time,
                           cached_ms=cached))
    return totals


def run_fixture(data, seed, width, args, device):
    print(f"Training width={width} seed={seed}", flush=True)
    anchor_cpu, datasets, split_digests, training_seconds = fixture(data, seed, width)
    train, validation, pool = datasets
    anchor = drift.snapshot(anchor_cpu, device)
    anchor64 = drift.snapshot(anchor_cpu, "cpu", torch.float64)
    anchor_validation = health(anchor64, validation)
    if anchor_validation["accuracy"] < 0.9:
        raise AssertionError(f"anchor validation accuracy below 90%: {anchor_validation}")
    validation_scores = autograd_scores(anchor64, validation)
    cuts = [float(np.float32(np.quantile(validation_scores.numpy(), q))) for q in base.QUANTILES]
    if not (0 < cuts[0] < cuts[1] < cuts[2]):
        raise AssertionError(f"validation cutoffs degenerate: {cuts}")
    host_parts = base.batch_data(pool, args.batch)
    parts = base.batch_data(tuple(t.to(device) for t in pool), args.batch)
    old_states, old_scores, anchor_error = independent_reference(anchor64, host_parts, cuts)
    anchor_truth = [[s > cut for s in old_scores] for cut in cuts]

    prepared, prep_wall = {}, {}
    for mode in MODES:
        def build():
            gains = [None] + [drift.op_bound(w) for w in anchor[0][1:]]
            return gains, [gate.prepare(anchor, part, mode) for part in parts]

        (gains, caches), first = base.measure(build, device)
        _, wall = drift.wall(build, device, args.repeats)
        retained = [t for cache in caches for t in
                    (*cache.base.masks, cache.base.residual, *cache.base.norms, *cache.energy)]
        cache_bytes = drift.nbytes([*retained, *gains[1:]])
        for cut, truth in zip(cuts, anchor_truth, strict=True):
            base.audit_decisions([cache.anchor_squared > cut for cache in caches], truth)
        for cache in caches:
            cache.anchor_squared = None
        prepared[mode] = gains, caches
        previous_weight_bytes = drift.nbytes(anchor[0][1:])
        prep_wall[mode] = dict(first_ms=first, wall=wall, cache_bytes=cache_bytes,
                               retained_old_reverse_weights_bytes=previous_weight_bytes,
                               retained_drift_scalars_bytes=len(gains[1:]) * torch.float64.itemsize,
                               total_retained_bytes=cache_bytes + previous_weight_bytes
                                                    + len(gains[1:]) * torch.float64.itemsize)
    _, anchor_full = drift.wall(lambda: [drift.scores(anchor, p) for p in parts],
                                device, args.repeats)

    print(f"  anchor valid={anchor_validation['accuracy']:.3%} fit={training_seconds:.2f}s "
          f"cuts={cuts} cache bytes={[prep_wall[m]['total_retained_bytes'] for m in MODES]}", flush=True)
    results = []
    for step, current_cpu in drift.continuation(anchor_cpu, train, CHECKPOINT_STEPS,
                                               LEARNING_RATE, False):
        result = run_checkpoint(current_cpu, anchor, prepared, old_states, old_scores,
                                validation, host_parts, parts, step, cuts, args, device)
        if result["validation"]["accuracy"] < 0.9:
            raise AssertionError(f"continued checkpoint validation accuracy below 90%: {result['validation']}")
        results.append(result)
    return dict(width=width, seed=seed, layer_widths=[64, width, width, width, 10],
                split_rows=[len(x[0]) for x in datasets], split_row_indices_sha256=split_digests,
                pool_sha256=drift.digest(pool),
                anchor_sha256=drift.digest([*anchor_cpu[0], *anchor_cpu[1]]),
                anchor_validation=anchor_validation, anchor_training=health(anchor64, train),
                anchor_fit_seconds=training_seconds,
                anchor_independent_fp64_score_audit_rows=len(pool[0]),
                anchor_max_relative_score_error_fp64_independent=anchor_error,
                anchor_pool_accepted_rows=[sum(int(t.sum()) for t in truth) for truth in anchor_truth],
                anchor_validation_accepted_rows=[int(validation_scores.gt(cut).sum()) for cut in cuts],
                anchor_full_wall=anchor_full, anchor_cache=prep_wall,
                t3_retained_current_bound_scalar_payload_bytes=3 * 8,
                forward_macs_per_row=sum(w.numel() for w in anchor_cpu[0]),
                reverse_macs_per_row=sum(w.numel() for w in anchor_cpu[0][1:]),
                checkpoints=results, fixed_cutoff_trajectories=trajectories(anchor_full, prep_wall, results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--widths", type=int, nargs="+", choices=WIDTHS, default=WIDTHS,
                        help="choose subsets of the predeclared widths")
    parser.add_argument("--seeds", type=int, nargs="+", choices=SEEDS, default=SEEDS,
                        help="choose subsets of the predeclared seeds")
    parser.add_argument("--batch", type=int, default=512)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument("--warmup", type=int, default=3)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if min(args.threads, args.batch, args.repeats) < 1 or args.warmup < 0:
        parser.error("threads, batch, and repeats must be positive; warmup must be nonnegative")
    if sha256(args.digits.read_bytes()).hexdigest() != base.DIGITS_SHA256:
        parser.error("supply the pinned scikit-learn digits.csv.gz archive")
    data = np.loadtxt(args.digits, delimiter=",")
    torch.set_num_threads(args.threads)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    device = torch.device(args.device)
    if device.type == "cuda":
        torch.backends.cuda.matmul.allow_tf32 = False
    report = dict(schema=1, torch=torch.__version__, numpy=np.__version__, platform=platform.platform(),
                  device=str(device), cuda_name=torch.cuda.get_device_name(device) if device.type == "cuda" else None,
                  cuda_version=torch.version.cuda, cpu_threads=torch.get_num_threads(),
                  digits_sha256=base.DIGITS_SHA256, anchor_steps=ANCHOR_STEPS,
                  lr=LEARNING_RATE, continuation_steps=CHECKPOINT_STEPS,
                  widths_predeclared=WIDTHS, seeds_predeclared=SEEDS,
                  args={k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
                  fixtures=[])
    with torch.inference_mode():
        observed.gate_control(device)
        base.audit_ties(device)
        for width in args.widths:
            for seed in args.seeds:
                report["fixtures"].append(run_fixture(data, seed, width, args, device))
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
