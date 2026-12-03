#!/usr/bin/env python3
"""Build and audit a fixed-universe T3b cross-gradient table on CPU."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import torch

import audit_tc_t_cosine_real_intervals as directed
import verify_holdout as holdout


refresh = holdout.refresh
stock = holdout.replay
Box, down, up = directed.Box, directed.down, directed.up
HOLDOUT_SHA256 = "e5c15980f4eb8fb97842141fb3434b5d587c7e7db98af9c6a8b2c7342ed22be2"
UNSEEN_SEED = 20261202


def panel_rows(labels, seed, bootstraps, prefix=""):
    rng = np.random.default_rng(np.random.SeedSequence((seed, refresh.SEED)))
    n = len(labels)
    panels = [(f"{prefix}bootstrap_{i:02}", rng.integers(0, n, n)) for i in range(bootstraps)]
    for label in np.unique(labels):
        eligible = np.flatnonzero(labels == label)
        panels.append((f"{prefix}class_{label}", rng.choice(eligible, size=n, replace=True)))
    return panels


def gradient_boxes(model, rows, labels):
    weights = model[0]
    activations, gates, residual, trace = directed.forward(model, (rows, labels))
    residuals = []
    for layer in reversed(range(len(weights))):
        residuals.append(residual)
        if layer:
            residual = directed.gated(directed.matmul(residual, weights[layer]), gates[layer - 1])
    return activations, tuple(reversed(residuals)), trace


def real_table(model64, source, validation):
    """Enclose real pairwise gradient products divided by the candidate norm."""
    model = tuple(tuple(Box.point(t.numpy()) for t in group) for group in model64)
    ca, cr, ctrace = gradient_boxes(model, source[0].numpy(), source[1].numpy())
    va, vr, vtrace = gradient_boxes(model, validation[0].numpy(), validation[1].numpy())
    dot = Box.point(np.zeros((len(source[0]), len(validation[0]))))
    energy = Box.point(np.zeros(len(source[0])))
    one = Box.point(1.0)
    for a, r, b, s in reversed(list(zip(ca, cr, va, vr, strict=True))):
        activation_dot = directed.add(directed.matmul(a, b.transpose()), one)
        cotangent_dot = directed.matmul(r, s.transpose())
        dot = directed.add(dot, directed.product(activation_dot, cotangent_dot))
        activation_energy = directed.add(directed.total(directed.square(a), axis=1), one)
        cotangent_energy = directed.total(directed.square(r), axis=1)
        energy = directed.add(energy, directed.product(activation_energy, cotangent_energy))
    norm = directed.sqrt(energy)
    if not np.all(np.isfinite(norm.lo) & (norm.lo > 0) & np.isfinite(norm.hi)):
        raise ArithmeticError("candidate norm lacks a finite positive lower bound")
    table = directed.divide(dot, Box(norm.lo[:, None], norm.hi[:, None]))
    if not np.all(np.isfinite(table.lo) & np.isfinite(table.hi) & (table.lo <= table.hi)):
        raise ArithmeticError("invalid table endpoints")
    return table, float(norm.lo.min()), ctrace, vtrace


def native_table(model64, source64, validation64):
    """Run the independent native point-table arithmetic as a diagnostic."""
    c = stock.cache_candidates(model64, source64)
    v = stock.cache_candidates(model64, validation64)
    dots = c.norm_squares.new_zeros(len(source64[0]), len(validation64[0]))
    for a, r, b, s in reversed(list(zip(c.activations, c.cotangents, v.activations, v.cotangents,
                                         strict=True))):
        dots.add_((a @ b.T + 1) * (r @ s.T))
    return (dots / c.norm_squares.sqrt()[:, None]).numpy()


def endpoint_pad(table, width, panel_length):
    gamma, absolute = directed.round_bound(width)
    max_entry = np.maximum(np.abs(table.lo), np.abs(table.hi)).max()
    return up(up(gamma * up(panel_length * max_entry)) + absolute)


def sum_boxes(table, counts, pad):
    # Nonnegative exact integer counts allow one contraction per endpoint.
    return Box(down(table.lo @ counts.T - pad), up(table.hi @ counts.T + pad))


def proposal_and_gap(lower, upper):
    center = 0.5 * lower + 0.5 * upper
    k = refresh.K
    order = np.argsort(-center, kind="stable")
    selected, outsiders = order[:k], order[k:]
    adjacent = down(lower[selected[:-1]] - upper[selected[1:]])
    cutoff = down(lower[selected[-1]] - upper[outsiders].max())
    return selected, float(adjacent.min()), float(cutoff)


def audit_schedule(model, source, maps, directions, panel_length, bounds, point_sums, published, prior):
    native_orders = []
    records = dict(published=[], unseen=[])
    for step, state in enumerate(maps):
        pool = holdout.select_pool(source, state)
        prepared = stock.fused.fused_prepare(model, pool)
        step_orders = []
        for panel, (direction, norm) in enumerate(directions):
            reference = refresh.raw_scores(model, direction, prepared)
            order = refresh.ordered(reference)
            lower, upper = bounds.lo[state, panel], bounds.hi[state, panel]
            proposal, inside_gap, cutoff_gap = proposal_and_gap(lower, upper)
            if min(inside_gap, cutoff_gap) <= 0:
                raise ArithmeticError(f"the exact-real certificate refused step {step} panel {panel}")
            if not np.array_equal(proposal, order[:refresh.K]):
                raise ArithmeticError(f"exact-real and native orders differ at step {step} panel {panel}")
            native = reference.numpy()
            scaled_native = native * (panel_length * norm)
            point = point_sums[state, panel] / (panel_length * norm)
            gaps = native[order[:refresh.K]] - native[order[1:refresh.K + 1]]
            group = "published" if panel < published else "unseen"
            records[group].append(dict(adjacent=inside_gap, cutoff=cutoff_gap,
                                       native_gap=float(gaps.min()),
                                       point_score_error=float(np.max(np.abs(point - native))),
                                       scaled_native_inside=int(((lower <= scaled_native) &
                                                                 (scaled_native <= upper)).sum())))
            step_orders.append(order[:refresh.K])
        digest = holdout.index_digest(state[np.asarray(step_orders[:published])])
        if digest != prior["steps"][step]["ordered_sources_sha256"]:
            raise ArithmeticError("published native source-order digest diverged from the saved holdout")
        native_orders.append(step_orders)
    totals = {}
    for group, rows in records.items():
        totals[group] = dict(queries=len(rows), exact_real_certified=len(rows),
                             native_orders_equal=len(rows),
                             candidate_scores_checked=len(rows) * refresh.ACTIVE_ROWS,
                             min_real_adjacent_gap=float(min(row["adjacent"] for row in rows)),
                             min_real_cutoff_gap=float(min(row["cutoff"] for row in rows)),
                             min_native_top_six_gap=float(min(row["native_gap"] for row in rows)),
                             max_normalized_point_score_error=float(max(row["point_score_error"] for row in rows)),
                             scaled_native_scores_inside_real_boxes=sum(row["scaled_native_inside"] for row in rows))
    return np.asarray(native_orders), totals


def tie_control(model, source, validation, state, bounds, native_order, prior):
    original, duplicate = prior["original_slot"], prior["duplicate_slot"]
    expected = np.asarray(prior["expected_slots"])
    old_winners = native_order
    if original != old_winners[-1] or duplicate >= original or duplicate in old_winners:
        raise ArithmeticError("the directed duplicate must replace an outsider with the cutoff row")
    # As the original cutoff was certified, copying the very same source ID
    # proves an exact-real equality and places the lower physical slot fifth.
    if not np.array_equal(expected, np.append(old_winners[:-1], duplicate)):
        raise ArithmeticError("saved tie expectation disagrees with exact source equality")
    mapping = state.copy()
    mapping[duplicate] = mapping[original]
    proposal, inside, cutoff = proposal_and_gap(bounds.lo[mapping, 0], bounds.hi[mapping, 0])
    if inside <= 0 or cutoff > 0 or not np.array_equal(proposal, expected):
        raise ArithmeticError("the interval guard did not refuse the directed cutoff tie")
    pool = holdout.select_pool(source, mapping)
    direction, _ = stock.cosine.validation_direction(model, validation)
    scores = refresh.raw_scores(model, direction, stock.fused.fused_prepare(model, pool))
    returned = refresh.ordered(scores)[:refresh.K]
    if not np.array_equal(returned, expected) or scores[original] != scores[duplicate]:
        raise ArithmeticError("fresh native CPU64 fallback missed the stable cutoff tie")
    return mapping, returned, dict(original_slot=original, duplicate_slot=duplicate,
                                  source_id=int(mapping[original]), overlap_reason="cutoff",
                                  conservative_guard_refused=True, cutoff_gap=cutoff,
                                  fresh_native_fallback=returned.tolist())


def build_fixture(digits):
    held_path = Path(holdout.__file__).with_name("receipt.json")
    pins = ((digits, stock.t3.DIGITS_SHA256), (held_path, HOLDOUT_SHA256),
            (Path(refresh.__file__), holdout.REFRESH_SHA256), (Path(stock.__file__), refresh.PANEL_REPLAY))
    if any(refresh.digest(path) != digest for path, digest in pins):
        raise ArithmeticError("the public Digits data, source scripts, or independent holdout changed")
    prior = json.loads(held_path.read_bytes())
    frozen, parts, splits, _ = stock.cosine.wide_fixture(np.loadtxt(digits, delimiter=","),
                                                        refresh.SEED, refresh.WIDTH)
    fixture = stock.t3.Fixture("digits_37_w1024", *frozen, parts[1], parts[2], {})
    if tuple(splits) != refresh.SPLITS or stock.cosine.checkpoint_hash(fixture) != refresh.CHECKPOINT:
        raise ArithmeticError("checkpoint or data split changed")
    model64 = stock.cosine.moved_model(fixture, "cpu", torch.float64)
    source64, validation64 = (stock.cosine.moved(part, "cpu", torch.float64)
                              for part in (fixture.pool, fixture.validation))
    labels = validation64[1].numpy()
    published = panel_rows(labels, stock.PANEL_SEED, stock.BOOTSTRAPS)
    if {name: holdout.index_digest(ids) for name, ids in published} != prior["panel_hashes"]:
        raise ArithmeticError("published panel hashes did not reproduce")
    panels = published + panel_rows(labels, UNSEEN_SEED, 24, "unseen_")
    names = np.asarray([name for name, _ in panels])
    indices = np.asarray([ids for _, ids in panels], dtype=np.int64)
    counts = np.stack([np.bincount(ids, minlength=len(labels)) for ids in indices])
    if not np.all(counts.sum(axis=1) == len(labels)):
        raise ArithmeticError("the panel histogram does not sum to the frozen length")

    start = perf_counter()
    table, min_norm, ctrace, vtrace = real_table(model64, source64, validation64)
    outward_setup = 1000 * (perf_counter() - start)
    pad = endpoint_pad(table, table.lo.shape[1], len(labels))
    bounds = sum_boxes(table, counts.astype(np.float64), pad)
    start = perf_counter()
    point = native_table(model64, source64, validation64)
    point_setup = 1000 * (perf_counter() - start)
    if not np.all(np.isfinite(point)):
        raise ArithmeticError("the native point table contains nonfinite entries")
    point_sums = point @ counts.astype(np.float64).T

    directions = []
    for ids in indices:
        panel = holdout.select_pool(validation64, ids)
        direction, norm = stock.cosine.validation_direction(model64, panel)
        if not (torch.isfinite(norm) and norm > 0):
            raise ArithmeticError("native panel direction is zero or nonfinite")
        directions.append((direction, float(norm)))
    blind = np.stack(holdout.state_path(holdout.HELD_OUT))
    directed_map = np.stack(holdout.state_path(holdout.DIRECTED_TURNOVER))
    directed_order, directed_summary = audit_schedule(model64, source64, directed_map, directions, len(labels),
                                                       bounds, point_sums, len(published), prior["directed_turnover"])
    blind_order, blind_summary = audit_schedule(model64, source64, blind, directions, len(labels), bounds,
                                                point_sums, len(published), prior["held_out"])
    tie_map, tie_order, tie = tie_control(model64, source64, holdout.select_pool(validation64, indices[0]),
                                         blind[2], bounds, blind_order[2, 0], prior["directed_cutoff_tie"])
    arrays = dict(schema_version=np.asarray(1), table_lo=table.lo, table_hi=table.hi, gemv_abs_pad=pad,
                  panel_rows=indices, panel_counts=counts, panel_names=names,
                  directed_state_maps=directed_map, blind_state_maps=blind,
                  directed_native_orders=directed_order, blind_native_orders=blind_order,
                  tie_state_map=tie_map, tie_panel_index=np.asarray(0), tie_native_order=tie_order,
                  source_features=fixture.pool[0].numpy(), source_labels=fixture.pool[1].numpy(),
                  validation_features=fixture.validation[0].numpy(), validation_labels=fixture.validation[1].numpy(),
                  checkpoint_sha256=np.asarray(refresh.CHECKPOINT), split_sha256=np.asarray(splits),
                  digits_sha256=np.asarray(stock.t3.DIGITS_SHA256))
    arrays.update({f"weight_{i}": t.numpy() for i, t in enumerate(frozen[0])})
    arrays.update({f"bias_{i}": t.numpy() for i, t in enumerate(frozen[1])})
    report = dict(schema_version=1, device="cpu", torch=torch.__version__, numpy=np.__version__,
                  builder_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  arithmetic_source_sha256=refresh.digest(Path(directed.__file__)),
                  digits_sha256=stock.t3.DIGITS_SHA256, checkpoint_sha256=refresh.CHECKPOINT,
                  split_sha256=splits, previous_holdout_sha256=HOLDOUT_SHA256,
                  table_shape=list(table.lo.shape), table_endpoints_resident_bytes=table.lo.nbytes + table.hi.nbytes,
                  gemv_abs_pad=float(pad), max_table_entry_width=float(up(table.hi - table.lo).max()),
                  min_candidate_norm_lower=min_norm, source_gates=ctrace, validation_gates=vtrace,
                  unseen_seed=UNSEEN_SEED, panel_hashes={name: holdout.index_digest(ids) for name, ids in panels},
                  directed=directed_summary, blind=blind_summary, tie=tie)
    return arrays, report, dict(native_point_setup_ms=point_setup, outward_cpu_setup_ms=outward_setup)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="new JSON correctness receipt")
    parser.add_argument("--npz", type=Path, help="optional new archive for the device probe")
    args = parser.parse_args()
    if args.output.exists() or (args.npz is not None and args.npz.exists()):
        parser.error("refusing to replace an existing receipt or archive")
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    with torch.no_grad():
        arrays, report, timing = build_fixture(args.digits)
    if args.npz is not None:
        with args.npz.open("xb") as output:
            np.savez_compressed(output, **arrays)
        report["npz_sha256"] = refresh.digest(args.npz)
    with args.output.open("x") as output:
        json.dump(report, output, indent=2, allow_nan=False)
        output.write("\n")
    print(json.dumps(timing, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
