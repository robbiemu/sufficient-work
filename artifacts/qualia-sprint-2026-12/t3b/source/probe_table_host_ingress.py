"""Compare resident and pageable-host query ingress on the checked T3b fixture."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
from time import perf_counter

import numpy as np
import torch

import replay_refresh as refresh


stock = refresh.replay
ARM_NAMES = ("stock_retained", "factor_retained", "table")
INGRESS_MODES = ("resident", "pageable_host")
WARMUP_ROUNDS, MEASURED_ROUNDS = 1, 3


def table_inputs(lo, hi, rows):
    if not (lo.dtype == hi.dtype == np.float64 and lo.shape == hi.shape == (597, 300)):
        raise ValueError("expected two FP64 coefficient tables of the pinned universe size")
    if not np.all(np.isfinite(lo) & np.isfinite(hi) & (lo <= hi)):
        raise ValueError("invalid coefficient enclosures")
    # A panel contains 'rows' unit contributions, even with repeated IDs.
    # Every exact absolute endpoint dot is bounded by rows * max coefficient.
    row_abs = np.maximum(np.abs(lo).max(axis=1), np.abs(hi).max(axis=1))
    bound = np.nextafter(row_abs * rows, np.inf)
    operations = 2 * lo.shape[1] + 2
    total = operations * 2.0 ** -53
    gamma = np.nextafter(total / np.nextafter(1.0 - total, 0.0), np.inf)
    pad = np.nextafter(np.nextafter(gamma * bound, np.inf) + 2 * operations * np.finfo(np.float64).tiny, np.inf)
    return np.stack((lo, hi)), pad


def count_rows(panel_ids, ones, rows):
    histogram = torch.zeros(rows, dtype=torch.int64, device=panel_ids.device)
    return histogram.index_add_(0, panel_ids, ones)


def make_table_op(tables, pad, panel_ids, slots_map):
    positive_inf = torch.full_like(pad, torch.inf)
    negative_inf = torch.full_like(pad, -torch.inf)
    ones = torch.ones_like(panel_ids)
    physical_slots = torch.arange(len(slots_map), device=slots_map.device)

    def invoke():
        histogram = count_rows(panel_ids, ones, tables.shape[-1])
        sums = tables @ histogram.double()
        lower = torch.nextafter(sums[0] - pad, negative_inf).index_select(0, slots_map)
        upper = torch.nextafter(sums[1] + pad, positive_inf).index_select(0, slots_map)
        order = stock.topk.top_index(lower * .5 + upper * .5, refresh.K)
        chosen_lo = lower.index_select(0, order)
        chosen_hi = upper.index_select(0, order)
        adjacent = (chosen_lo[:-1] > chosen_hi[1:]).all()
        membership = (physical_slots[:, None] == order).any(dim=1)
        boundary = (membership | (chosen_lo[-1] > upper)).all()
        valid = (torch.isfinite(lower) & torch.isfinite(upper) & (lower <= upper)).all()
        return torch.cat(((valid & adjacent & boundary).reshape(1).long(), order))
    return invoke


def retained_frame(cache, direction, slots_map):
    dot = torch.zeros_like(cache.norm_squares)
    for a, r, w, b in reversed(list(zip(cache.activations, cache.cotangents, *direction, strict=True))):
        dot.add_(torch.addmm(b, a, w.T).mul_(r).sum(1))
    scores = stock.cosine.cosine_score(dot, cache.norm_squares).index_select(0, slots_map)
    order = stock.topk.top_index(scores, refresh.K)
    return torch.cat((order.new_ones(1), order))


def make_stock_op(model, validation, cache, panel_ids, slots_map):
    def invoke():
        panel = tuple(t.index_select(0, panel_ids) for t in validation)
        direction, _ = stock.cosine.validation_direction(model, panel)
        return retained_frame(cache, direction, slots_map)
    return invoke


def make_factor_op(validation_cache, cache, panel_ids, slots_map):
    ones = torch.ones_like(panel_ids)
    num_validation = len(validation_cache.norm_squares)

    def invoke():
        counts = count_rows(panel_ids, ones, num_validation)
        weights = counts[:, None].to(cache.norm_squares.dtype) / len(panel_ids)
        residuals = [r * weights for r in validation_cache.cotangents]
        dw = [r.T @ a for r, a in zip(residuals, validation_cache.activations, strict=True)]
        db = [r.sum(dim=0) for r in residuals]
        norm = torch.stack([w.square().sum() + b.square().sum()
                            for w, b in zip(dw, db, strict=True)]).sum().sqrt()
        denom = norm.clamp_min(torch.finfo(norm.dtype).tiny)
        direction = ([v / denom for v in dw], [v / denom for v in db])
        return retained_frame(cache, direction, slots_map)
    return invoke


def validate_inputs(lo, hi, panels, states, orders):
    if panels.ndim != 2 or panels.shape[1] != 300 or panels.dtype != np.int64:
        raise ValueError("expected ordered panel IDs with 300 entries per query")
    if states.ndim != 2 or states.shape[1] != 589 or states.dtype != np.int64:
        raise ValueError("expected physical-slot mappings with 589 entries per state")
    if orders.shape != (len(states), len(panels), refresh.K) or orders.dtype != np.int64:
        raise ValueError("expected independently checked native FP64 reference orders")
    for values, size in ((panels, lo.shape[1]), (states, lo.shape[0]), (orders, states.shape[1])):
        if values.size == 0 or (np.min(values) < 0 or np.max(values) >= size):
            raise ValueError("input IDs escape their frozen universe")
    return table_inputs(lo, hi, panels.shape[1])


def run(args):
    if refresh.digest(args.digits) != stock.t3.DIGITS_SHA256:
        raise ValueError("wrong public Digits archive")
    fixture_sha = refresh.digest(args.fixture)
    if fixture_sha != args.fixture_sha256:
        raise ValueError("unexpected frozen fixture hash")
    device = torch.device(args.device)
    if device.type == "cuda" and (os.environ.get("NVIDIA_TF32_OVERRIDE") != "0"
                                  or torch.cuda.device_count() != 1
                                  or torch.cuda.get_device_name(0) != "NVIDIA A100-SXM4-80GB"):
        raise ValueError("the ingress comparison requires one A100 with TF32 disabled")
    with np.load(args.fixture, allow_pickle=False) as fixture:
        lo, hi, panels = (fixture[n] for n in ("table_lo", "table_hi", "panel_rows"))
        states = np.concatenate((fixture["directed_state_maps"], fixture["blind_state_maps"]))
        orders = np.concatenate((fixture["directed_native_orders"], fixture["blind_native_orders"]))
        panel_names = fixture["panel_names"].tolist()
        tie_map, tie_panel_index, tie_expected = (fixture[n] for n in
                                                 ("tie_state_map", "tie_panel_index", "tie_native_order"))
        if fixture["checkpoint_sha256"].item() != refresh.CHECKPOINT:
            raise ValueError("unexpected frozen checkpoint")
        weights = tuple(torch.from_numpy(fixture[f"weight_{i}"]) for i in range(4))
        biases = tuple(torch.from_numpy(fixture[f"bias_{i}"]) for i in range(4))
        source, validation = [tuple(torch.from_numpy(fixture[f"{group}_{kind}"]) for kind in ("features", "labels"))
                              for group in ("source", "validation")]
    tables, pad = validate_inputs(lo, hi, panels, states, orders)
    broken = panels[:1].copy()
    broken[0, 0] = 300
    try:
        validate_inputs(lo, hi, broken, states, orders[:, :1])
    except ValueError as error:
        if str(error) != "input IDs escape their frozen universe":
            raise
    else:
        raise ArithmeticError("out-of-universe validation ID escaped")
    data = stock.t3.Fixture("digits_37_w1024", weights, biases, validation, source, {})
    if stock.cosine.checkpoint_hash(data) != refresh.CHECKPOINT:
        raise ValueError("stored checkpoint words changed")

    measure = stock.t3.measure
    model32 = stock.cosine.moved_model(data, device, torch.float32)
    model64 = stock.cosine.moved_model(data, "cpu", torch.float64)
    source32 = stock.cosine.moved(data.pool, device, torch.float32)
    source64 = stock.cosine.moved(data.pool, "cpu", torch.float64)
    validation32 = stock.cosine.moved(data.validation, device, torch.float32)
    validation64 = stock.cosine.moved(data.validation, "cpu", torch.float64)
    cache, cache_build = measure(lambda: stock.cache_candidates(model32, source32), device)
    validation_cache, val_build = measure(lambda: stock.cache_candidates(model32, validation32), device)
    (table_dev, pad_dev), table_upload = measure(
        lambda: tuple(torch.from_numpy(array).to(device) for array in (tables, pad)), device)
    old_panels, old_states = (torch.from_numpy(vals) for vals in (panels, states))
    if old_panels.is_pinned() or old_states.is_pinned():
        raise ValueError("expected pageable host query inputs")
    query_panels, query_states = (vals.to(device) for vals in (old_panels, old_states))
    panel_buf, map_buf = query_panels[0].clone(), query_states[0].clone()
    capture = {}
    # The eager callables own the static input tensors used during replay.
    eager_calls = [make_stock_op(model32, validation32, cache, panel_buf, map_buf),
                   make_factor_op(validation_cache, cache, panel_buf, map_buf),
                   make_table_op(table_dev, pad_dev, panel_buf, map_buf)]
    calls = eager_calls
    if device.type == "cuda":
        from update_rank_refresh import capture_rank

        graphs = [capture_rank(call, device, name) for name, call in zip(ARM_NAMES, calls, strict=True)]
        capture = {name: graph.timing() for name, graph in zip(ARM_NAMES, graphs, strict=True)}
        calls = [graph.replay for graph in graphs]

    def fallback(panel_ids, slots):
        pool = tuple(t.index_select(0, slots) for t in source64)
        panel = tuple(t.index_select(0, panel_ids) for t in validation64)
        direction, _ = stock.cosine.validation_direction(model64, panel)
        return refresh.ids(stock.fused.fused_rank(model64[0], direction, stock.fused.fused_prepare(model64, pool),
                                                  refresh.K))

    def fetch(arm, panel, state, host_panel, host_state, ingress):
        if ingress == "pageable_host":
            panel, state = host_panel, host_state
        start = perf_counter()
        panel_buf.copy_(panel)
        map_buf.copy_(state)
        passed, *rank = calls[arm]().cpu().tolist()
        if not passed:
            rank = fallback(host_panel, host_state)
        return rank, (perf_counter() - start) * 1000, not passed

    # The duplicate is an actual row at the existing exact physical cutoff.
    tie_slots = torch.from_numpy(tie_map)
    tie_panel = old_panels[int(tie_panel_index)]
    tie_reference = fallback(tie_panel, tie_slots)
    table_arm = ARM_NAMES.index("table")
    tie_panel_dev, tie_slots_dev = tie_panel.to(device), tie_slots.to(device)
    forced_controls = {}
    for ingress in INGRESS_MODES:
        tie_order, forced_ms, refused = fetch(table_arm, tie_panel_dev, tie_slots_dev, tie_panel, tie_slots, ingress)
        if tie_reference != tie_expected.tolist() or not refused or tie_order != tie_reference:
            raise ArithmeticError(f"{ingress}: duplicate cutoff control did not refuse to the physical-slot reference")
        forced_controls[ingress] = dict(returned=tie_order, elapsed_ms=forced_ms)
    print("FIXED_TABLE_CONTROL_PASS", tie_reference, flush=True)

    first_state = old_states[0]
    many_zeroes = torch.zeros(300, dtype=torch.int64)
    many_zeroes[-1] = 299
    many_299s = torch.full_like(many_zeroes, 299)
    many_299s[0] = 0
    controls = (("299 copies of ID 0", many_zeroes, [452, 409, 328, 256, 12]),
                ("same counts, reverse order", many_zeroes.flip((0,)), [452, 409, 328, 256, 12]),
                ("299 copies of ID 299", many_299s, [551, 579, 200, 384, 97]))
    permuted = []
    for name, raw_ids, expected in controls:
        exact = fallback(raw_ids, first_state)
        raw_ids_dev = raw_ids.to(device)
        for ingress in INGRESS_MODES:
            returned, _, fallback_used = fetch(table_arm, raw_ids_dev, query_states[0], raw_ids, first_state, ingress)
            if returned != exact or exact != expected or fallback_used:
                raise ArithmeticError(f"{ingress}: the validation multiplicity control did not certify its native order")
            permuted.append(dict(control=name, ingress=ingress, ordered_slots=returned))

    samples = []
    comparator_mismatches = []
    warmup_fallbacks = dict.fromkeys(INGRESS_MODES, 0)
    rng = np.random.default_rng(7038)
    for r in range(WARMUP_ROUNDS + (MEASURED_ROUNDS if device.type == "cuda" else 0)):
        for pos, p in enumerate(rng.permutation(len(panels))):
            for s in range(len(states)):
                wall = {ingress: {} for ingress in INGRESS_MODES}
                table_refused = dict.fromkeys(INGRESS_MODES, False)
                truth = orders[s, p].tolist()
                first = (r + pos + s) % len(calls)
                for offset in range(len(calls)):
                    arm = (first + offset) % len(calls)
                    modes = INGRESS_MODES if (r + pos + s + arm) % 2 == 0 else INGRESS_MODES[::-1]
                    for ingress in modes:
                        rank, elapsed, refused = fetch(
                            arm, query_panels[p], query_states[s], old_panels[p], old_states[s], ingress
                        )
                        if rank != truth:
                            if arm == table_arm:
                                raise ArithmeticError(f"{ingress} table: pinned CPU FP64 order mismatch at {(s, int(p))}")
                            comparator_mismatches.append(dict(arm=ARM_NAMES[arm], ingress=ingress,
                                                              round=r - WARMUP_ROUNDS, state=s, panel=int(p),
                                                              reference=truth, returned=rank))
                        wall[ingress][ARM_NAMES[arm]] = elapsed
                        table_refused[ingress] |= refused
                if r >= WARMUP_ROUNDS:
                    samples.append(dict(round=r - WARMUP_ROUNDS, panel=int(p), state=s, wall_ms=wall,
                                        fallback=table_refused))
                else:
                    for ingress in INGRESS_MODES:
                        warmup_fallbacks[ingress] += table_refused[ingress]
    verified = len(panels) * len(states)
    print("FIXED_TABLE_ORDERS_PASS", verified, "timed", len(samples), flush=True)
    return dict(source_sha256=refresh.digest(Path(__file__)), fixture_sha256=fixture_sha,
                device=args.device, gpu=torch.cuda.get_device_name(0) if device.type == "cuda" else None,
                torch=torch.__version__, numpy=np.__version__, cuda=torch.version.cuda,
                checked_panel_states=verified, shape=[len(panels), len(states)], samples=samples,
                ingress_modes=INGRESS_MODES, blocking_query_copies=True,
                panel_input_bytes=old_panels[0].nbytes, map_input_bytes=old_states[0].nbytes,
                comparator_mismatches=comparator_mismatches,
                panel_names=panel_names, warmup_fallbacks=warmup_fallbacks, ordered_permutation_control=permuted,
                coefficient_bytes=tables.nbytes, pad_bytes=pad.nbytes,
                stock_cache=stock.candidate_cache_bytes(cache, source32), stock_cache_build_ms=cache_build,
                validation_cache=stock.candidate_cache_bytes(validation_cache, validation32),
                validation_cache_build_ms=val_build,
                table_upload_ms=table_upload, graph_setup=capture,
                forced_fallback_control=forced_controls,
                out_of_universe_rejected=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, required=True)
    parser.add_argument("--fixture", type=Path, required=True)
    parser.add_argument("--fixture-sha256", required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    with torch.no_grad():
        report = run(args)
    print("FIXED_TABLE_RECEIPT", refresh.checkpoint(args.output, report), flush=True)
    if args.device == "cuda":
        os._exit(0)
