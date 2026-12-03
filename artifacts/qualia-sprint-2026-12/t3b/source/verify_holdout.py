#!/usr/bin/env python3
"""Check sequential candidate swaps and a stable cutoff tie on the pinned CPU fixture."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import torch

import replay_refresh as refresh


replay = refresh.replay
REFRESH_SHA256 = "f62d52b1dccfad1ad6cc29725f63510dac115d95c457a7df9da651d6e94b9c4d"
CPU_AUDIT_SHA256 = "bc1fe3cc2a6d0afc97de41722afaa7368b5ee9444fc15d3af1218ff518d744b6"
HELD_OUT = (
    (19, 83, 149, 212, 275, 338, 401, 464),
    (19, 27, 83, 91, 149, 157, 212, 220),
)
DIRECTED_TURNOVER = (
    (19, 83, 149, 212, 275, 338, 403, 464),
    (19, 27, 83, 91, 149, 157, 220, 403),
)


def index_digest(values):
    return sha256(np.asarray(values, dtype="<i8").tobytes()).hexdigest()


def select_pool(source, mapping):
    indices = torch.from_numpy(mapping)
    return tuple(tensor.index_select(0, indices) for tensor in source)


def state_path(slot_groups):
    first, second = slot_groups
    base = np.arange(refresh.ACTIVE_ROWS, dtype=np.int64)
    swapped = base.copy()
    swapped[list(first)] = np.arange(refresh.ACTIVE_ROWS, refresh.ACTIVE_ROWS + refresh.SWAP_ROWS)
    relocated = swapped.copy()
    relocated[list(second)] = list(reversed(first))
    return base, swapped, relocated, swapped, base


def install_transition(source32, prior, current, fresh, retained, cache, model32):
    changed = np.flatnonzero(prior != current)
    if len(changed) != refresh.SWAP_ROWS or set(current[changed]) & set(prior):
        raise ArithmeticError("expected eight previously inactive source rows")

    update = refresh.make_update(source32, torch.from_numpy(changed), torch.from_numpy(current[changed]))
    old_features = fresh[0].index_select(0, update[0])
    if not bool((old_features != update[1]).any(dim=1).all()):
        raise ArithmeticError("a replacement reused identical features")
    untouched = torch.from_numpy(np.flatnonzero(prior == current))
    before = [tensor.index_select(0, untouched) for tensor in refresh.cache_tensors(cache)]
    refresh.install(fresh, update)
    refresh.install(retained, update)
    refresh.refresh(cache, model32, update)
    after = refresh.cache_tensors(cache)
    if not all(torch.equal(saved, tensor.index_select(0, untouched))
               for saved, tensor in zip(before, after, strict=True)):
        raise ArithmeticError("a refresh updated a cache row outside the changed slots")


def audit_orders(model64, model32, source64, state, fresh, cache, rebuild, queries):
    prepared64 = replay.fused.fused_prepare(model64, select_pool(source64, state))
    prepared32 = replay.fused.fused_prepare(model32, fresh)
    orders = {}
    cutoff_gaps, included_gaps = {}, {}
    max_fresh_fp32_error = 0.
    k = refresh.K

    for panel, direction64, direction32 in queries:
        scores64 = refresh.raw_scores(model64, direction64, prepared64)
        scores32 = refresh.raw_scores(model32, direction32, prepared32)
        order = refresh.ordered(scores64)
        expected = order[:k].tolist()
        fresh_order = refresh.ids(replay.topk.top_index(scores32, k))
        retained_order = refresh.ids(replay.cached_exact_rank(cache, direction32, k))
        rebuilt_order = refresh.ids(replay.cached_exact_rank(rebuild, direction32, k))
        if expected != fresh_order:
            raise ArithmeticError(f"fresh FP32 fallback disagreed with FP64 on {panel.name}")
        if expected != retained_order or expected != rebuilt_order:
            raise ArithmeticError(f"retained FP32 needs fallback on {panel.name}")
        orders[panel.name] = state[expected].tolist()
        cutoff_gaps[panel.name] = float(scores64[order[k - 1]] - scores64[order[k]])
        included_gaps[panel.name] = min(float(scores64[a] - scores64[b])
                                        for a, b in zip(order[:k - 1], order[1:k], strict=True))
        max_fresh_fp32_error = max(max_fresh_fp32_error, float((scores64 - scores32.double()).abs().amax()))

    cutoff_panel = min(cutoff_gaps, key=cutoff_gaps.__getitem__)
    included_panel = min(included_gaps, key=included_gaps.__getitem__)
    return orders, dict(
        ordered_sources_sha256=index_digest(list(orders.values())),
        panel_orders_checked=len(orders),
        natural_fallbacks=0,
        min_fp64_cutoff_gap=dict(panel=cutoff_panel, gap=cutoff_gaps[cutoff_panel]),
        min_fp64_included_gap=dict(panel=included_panel, gap=included_gaps[included_panel]),
        max_fresh_fp32_score_error=max_fresh_fp32_error,
    )


def audit_schedule(model64, model32, source64, source32, queries, slot_groups):
    states = state_path(slot_groups)
    base = states[0]
    fresh, retained = select_pool(source32, base), select_pool(source32, base)
    cache = replay.cache_candidates(model32, retained)
    if cache.activations[0] is not retained[0]:
        raise ArithmeticError("the input activation no longer aliases the resident pool")

    prior, previous_orders = base, None
    steps = []
    for index, state in enumerate(states):
        if len(set(state)) != refresh.ACTIVE_ROWS:
            raise ArithmeticError("the active pool contains duplicate source IDs")
        if index:
            install_transition(source32, prior, state, fresh, retained, cache, model32)
        expected_pool = select_pool(source32, state)
        if not all(torch.equal(a, expected) and torch.equal(b, expected)
                   for a, b, expected in zip(fresh, retained, expected_pool, strict=True)):
            raise ArithmeticError("a working pool disagreed with the source mapping")
        rebuild = replay.cache_candidates(model32, expected_pool)
        actual, expected = refresh.cache_tensors(cache), refresh.cache_tensors(rebuild)
        if not all(torch.equal(a, b) for a, b in zip(actual, expected, strict=True)):
            raise ArithmeticError("incremental cache differed from a full CPU rebuild")
        orders, checked = audit_orders(model64, model32, source64, state, fresh, cache, rebuild, queries)
        changed = [] if previous_orders is None else [
            name for name in orders if orders[name] != previous_orders[name]
        ]
        steps.append(dict(
            step=index,
            pool_sha256=index_digest(state),
            cache_tensors_word_identical=len(actual),
            changed_panel_orders=changed,
            **checked,
        ))
        prior, previous_orders = state, orders

    for before, restored in ((steps[0], steps[4]), (steps[1], steps[3])):
        if any(before[key] != restored[key] for key in ("pool_sha256", "ordered_sources_sha256")):
            raise ArithmeticError("rolling back a transition changed its reference")
    return dict(slot_groups=slot_groups, steps=steps)


def audit_cutoff_tie(model64, model32, source64, source32, query, state):
    panel, direction64, direction32 = query
    reference = select_pool(source64, state)
    scores = refresh.raw_scores(model64, direction64, replay.fused.fused_prepare(model64, reference))
    order = refresh.ordered(scores).tolist()
    k = refresh.K
    cutoff = order[k - 1]
    if not float(scores[order[k - 2]]) > float(scores[cutoff]) > float(scores[order[k]]):
        raise ArithmeticError("the unmodified cutoff is not strict")
    # Identical feature and label words give identical real scores. Put the
    # new candidate in a lower slot below the old top six so it wins the tie.
    clone = min(slot for slot in order[k + 1:] if slot < cutoff)
    slots, original = torch.tensor([clone]), torch.tensor([cutoff])
    refresh.install(reference, refresh.make_update(reference, slots, original))
    scores64 = refresh.raw_scores(model64, direction64, replay.fused.fused_prepare(model64, reference))
    expected = order[:k - 1] + [clone]
    if refresh.ordered(scores64)[:k + 1].tolist() != expected + [cutoff]:
        raise ArithmeticError("the FP64 order did not place the tie at the cutoff")
    if scores64[clone] != scores64[cutoff]:
        raise ArithmeticError("the duplicate rows did not compute the same FP64 score")

    fresh, retained = select_pool(source32, state), select_pool(source32, state)
    update = refresh.make_update(fresh, slots, original)
    refresh.install(fresh, update)
    scores32 = refresh.raw_scores(model32, direction32, replay.fused.fused_prepare(model32, fresh))
    fresh_order = refresh.ids(replay.topk.top_index(scores32, k))
    call, _ = refresh.bind_operator(
        model32, retained, update, panel.device_inputs, torch.device("cpu"),
        cache=replay.cache_candidates(model32, retained),
    )
    retained_order = refresh.ids(call(update, panel.device_inputs))
    fallback_order = refresh.ids(call(update, panel.device_inputs, fallback=True))
    if any(order != expected for order in (fresh_order, retained_order, fallback_order)):
        raise ArithmeticError("the cutoff tie did not resolve by ascending physical slot")
    return dict(
        panel=panel.name,
        original_slot=cutoff,
        duplicate_slot=clone,
        original_fp64_cutoff_gap=float(scores[cutoff] - scores[order[k]]),
        fp64_tie_scores=[float(scores64[slot]) for slot in (clone, cutoff)],
        fresh_fp32_tie_scores=[float(scores32[slot]) for slot in (clone, cutoff)],
        expected_slots=expected,
        fresh_slots=fresh_order,
        retained_slots=retained_order,
        forced_fallback_slots=fallback_order,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, required=True)
    args = parser.parse_args()
    pinned_audit = Path(refresh.__file__).with_name("cpu-preflight") / "audit.json"
    if (refresh.digest(args.digits) != replay.t3.DIGITS_SHA256
            or refresh.digest(Path(refresh.__file__)) != REFRESH_SHA256
            or refresh.digest(Path(replay.__file__)) != refresh.PANEL_REPLAY
            or refresh.digest(pinned_audit) != CPU_AUDIT_SHA256):
        parser.error("Digits, the sealed replay, or the CPU audit did not match its pin")

    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    with torch.no_grad():
        frozen, parts, splits, _ = replay.cosine.wide_fixture(
            np.loadtxt(args.digits, delimiter=","), refresh.SEED, refresh.WIDTH)
        fixture = replay.t3.Fixture("digits_37_w1024", *frozen, parts[1], parts[2], {})
        if tuple(splits) != refresh.SPLITS or replay.cosine.checkpoint_hash(fixture) != refresh.CHECKPOINT:
            raise ArithmeticError("the checkpoint or split hashes did not reproduce")
        model64 = replay.cosine.moved_model(fixture, "cpu", torch.float64)
        model32 = replay.cosine.moved_model(fixture, "cpu", torch.float32)
        source64 = replay.cosine.moved(fixture.pool, "cpu", torch.float64)
        source32 = replay.cosine.moved(fixture.pool, "cpu", torch.float32)
        validation = replay.cosine.moved(fixture.validation, "cpu", torch.float64)
        panels = replay.make_panels(validation, replay.cosine.moved(validation, "cpu", torch.float32), refresh.SEED)
        pinned_rows = json.loads(pinned_audit.read_bytes())["reference"]["panels"]
        panel_hashes = {panel.name: panel.index_hash for panel in panels}
        if panel_hashes != {row["panel"]: row["panel_index_sha256"] for row in pinned_rows}:
            raise ArithmeticError("validation panel hashes did not reproduce")
        queries = [(panel, replay.cosine.validation_direction(model64, panel.host_inputs)[0],
                    replay.cosine.validation_direction(model32, panel.device_inputs)[0]) for panel in panels]
        held_out = audit_schedule(model64, model32, source64, source32, queries, HELD_OUT)
        directed = audit_schedule(model64, model32, source64, source32, queries, DIRECTED_TURNOVER)
        if not all(step["changed_panel_orders"] for step in directed["steps"][1:]):
            raise ArithmeticError("the directed sequence failed to change an ordered top five")
        tie = audit_cutoff_tie(model64, model32, source64, source32, queries[0], state_path(HELD_OUT)[2])

    result = dict(
        device="cpu", torch=torch.__version__, numpy=np.__version__,
        digits_sha256=replay.t3.DIGITS_SHA256, checkpoint_sha256=refresh.CHECKPOINT,
        split_sha256=splits, refresh_source_sha256=REFRESH_SHA256,
        panel_source_sha256=refresh.PANEL_REPLAY, source_audit_sha256=CPU_AUDIT_SHA256,
        panel_hashes=panel_hashes,
        held_out=held_out, directed_turnover=directed, directed_cutoff_tie=tie,
    )
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
