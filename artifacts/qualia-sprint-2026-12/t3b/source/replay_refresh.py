#!/usr/bin/env python3
"""Compare same-capacity fresh and retained cosine ranking after candidate swaps."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

import numpy as np
import torch

import replay_tc_t_cosine_validation_panels as replay


SEED, K, WIDTH = 37, 5, 1024
ACTIVE_ROWS, SWAP_ROWS = 589, 8
SLOTS = (11, 74, 137, 200, 263, 326, 389, 452)
WARMUP, REPEATS, CAPTURE_WARMUP = 3, 9, 3
CHECKPOINT = "ababa6d892284f06b0b90405957a1ae047282332b47ef03116eb5dc8d3591f74"
SPLITS = (
    "ffca77bd0f1c6e444b23a21b55cdb38c3063f97550ba4fec3040b2db02161ddb",
    "ffb69cc1229520cd6e9023c28f0e8377afd3facc34dfc28deb8d1e6d9ca18b68",
    "2e33470c3cd1497de3736e3f12d3fd3f9014f48d170b32ca5abd769837eb2e74",
)
PANEL_REPLAY = "6feb0e3a7f6655c53fa334010e769ffba7cfcfdd81710cd8f70e113a23cdb224"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def checkpoint(path, report):
    raw = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode()
    temporary = path.with_suffix(".tmp")
    with temporary.open("xb") as handle:
        handle.write(raw)
        handle.flush()
        os.fsync(handle.fileno())
    temporary.replace(path)
    return sha256(raw).hexdigest()


def copy_pool(pool):
    return tuple(t.clone() for t in pool)


def make_update(source, slots, ids):
    return (slots, *(t.index_select(0, ids) for t in source))


def install(pool, update):
    slots, features, labels = update
    pool[0].index_copy_(0, slots, features)
    pool[1].index_copy_(0, slots, labels)


def refresh(cache, model, update):
    slots = update[0]
    patch = replay.cache_candidates(model, update[1:])
    # Activation zero aliases the candidate features already written by install().
    for stored, incoming in zip(cache.activations[1:], patch.activations[1:], strict=True):
        stored.index_copy_(0, slots, incoming)
    for stored, incoming in zip(cache.cotangents, patch.cotangents, strict=True):
        stored.index_copy_(0, slots, incoming)
    cache.norm_squares.index_copy_(0, slots, patch.norm_squares)


def fresh_rank(model, pool, validation):
    direction, _ = replay.cosine.validation_direction(model, validation)
    return replay.fused.fused_rank(model[0], direction, replay.fused.fused_prepare(model, pool), K)


def raw_scores(model, direction, prepared):
    return replay.fused.fused_reverse_scores(model[0], direction, prepared)[0]


def ordered(scores):
    array = scores.cpu().numpy()
    if not np.isfinite(array).all():
        raise ArithmeticError("nonfinite rank score")
    return np.argsort(-array, kind="stable")


def ids(order):
    return order.cpu().tolist()


def cache_tensors(cache):
    return (*cache.activations, *cache.cotangents, cache.norm_squares)


def bind_operator(model, pool, initial, validation, device, cache=None):
    update_buffers = copy_pool(initial)
    validation_buffers = copy_pool(validation)

    def operation():
        install(pool, update_buffers)
        if cache is None:
            return fresh_rank(model, pool, validation_buffers)
        refresh(cache, model, update_buffers)
        direction, _ = replay.cosine.validation_direction(model, validation_buffers)
        return replay.cached_exact_rank(cache, direction, K)

    capture = (replay.shortlist.capture(operation, device, CAPTURE_WARMUP)
               if device.type == "cuda" else None)
    invoke = operation if capture is None else capture.replay

    def call(update, inputs, fallback=False):
        replay.copy_inputs(update_buffers, update)
        replay.copy_inputs(validation_buffers, inputs)
        order = invoke()
        if fallback:
            order = fresh_rank(model, pool, validation_buffers)
        return order

    return call, capture


def directed_control(model64, model32, source64, source32, panel):
    direction64, _ = replay.cosine.validation_direction(model64, panel.host_inputs)
    full64 = raw_scores(model64, direction64, replay.fused.fused_prepare(model64, source64))
    old = ordered(full64[:ACTIVE_ROWS])[:K].tolist()
    winner = old[0]
    reserve = ACTIVE_ROWS + int(full64[ACTIVE_ROWS:].argmin())
    base64 = copy_pool(tuple(t[:ACTIVE_ROWS] for t in source64))
    install(base64, make_update(source64, torch.tensor([winner]), torch.tensor([reserve])))
    changed64 = raw_scores(model64, direction64, replay.fused.fused_prepare(model64, base64))
    exact = ordered(changed64)[:K].tolist()
    if winner in exact or old == exact:
        raise ArithmeticError("the directed replacement did not displace the winning slot")

    pool = copy_pool(tuple(t[:ACTIVE_ROWS] for t in source32))
    device = pool[0].device
    change = make_update(source32, torch.tensor([winner], device=device),
                         torch.tensor([reserve], device=device))
    cache = replay.cache_candidates(model32, pool)
    install(pool, change)
    direction32, _ = replay.cosine.validation_direction(model32, panel.device_inputs)
    stale = ids(replay.cached_exact_rank(cache, direction32, K))
    refresh(cache, model32, change)
    changed = ids(replay.cached_exact_rank(cache, direction32, K))
    rebuilt = ids(replay.cached_exact_rank(replay.cache_candidates(model32, pool), direction32, K))
    fresh = ids(fresh_rank(model32, pool, panel.device_inputs))
    if fresh != exact or stale == exact:
        raise ArithmeticError("directed control failed fresh-order or stale-cache check")
    fallback = changed != exact or rebuilt != exact
    return dict(panel=panel.name, overwritten_winner_source=winner, inserted_source=reserve,
                old_winner_score=float(full64[winner]), new_row_score=float(changed64[winner]),
                before_slots=old, after_slots=exact, stale_slots=stale,
                refreshed_slots=changed, full_rebuild_slots=rebuilt, fresh_slots=fresh,
                fallback_used=fallback, returned_slots=fresh if fallback else changed)


def audit_cases(model64, model32, states64, states32, panels, calls, pools, updates, cache, untouched):
    fresh, retained = calls
    prepared64 = [replay.fused.fused_prepare(model64, pool) for pool in states64]
    prepared32 = [replay.fused.fused_prepare(model32, pool) for pool in states32]
    rebuilds = [replay.cache_candidates(model32, pool) for pool in states32]
    untouched_before = [t.index_select(0, untouched) for t in cache_tensors(cache)]
    rows, component_checks = [], {}
    for panel_number, panel in enumerate(panels):
        direction64, _ = replay.cosine.validation_direction(model64, panel.host_inputs)
        direction32, _ = replay.cosine.validation_direction(model32, panel.device_inputs)
        for state in (1, 0):
            exact_scores = raw_scores(model64, direction64, prepared64[state])
            full_scores = raw_scores(model32, direction32, prepared32[state])
            full_order = ordered(exact_scores)
            exact = full_order[:K].tolist()
            full32 = ordered(full_scores)[:K].tolist()
            rebuilt = ids(replay.cached_exact_rank(rebuilds[state], direction32, K))
            fresh_slots = ids(fresh(updates[state], panel.device_inputs))
            updated = ids(retained(updates[state], panel.device_inputs))
            if full32 != exact or fresh_slots != exact:
                raise ArithmeticError(f"fresh FP32 disagreed with FP64 for {panel.name}/{state}")
            fallback = rebuilt != exact or updated != exact
            fallback_control = panel_number == 0 and state == 1
            if ((fallback or fallback_control)
                    and ids(retained(updates[state], panel.device_inputs, True)) != exact):
                raise ArithmeticError(f"charged fallback disagreed for {panel.name}/{state}")
            if panel_number == 0:
                pool_words_match = all(torch.equal(actual, expected) for pool in pools
                                       for actual, expected in zip(pool, states32[state], strict=True))
                if not pool_words_match:
                    raise ArithmeticError("working pool did not install the requested candidate words")
                measured = cache_tensors(cache)
                full_cache = cache_tensors(rebuilds[state])
                untouched_exact = all(torch.equal(t.index_select(0, untouched), before)
                                      for t, before in zip(measured, untouched_before, strict=True))
                if not untouched_exact:
                    raise ArithmeticError("refresh mutated a row outside the eight changed slots")
                component_checks[state] = dict(installed_pool_words_match=True, unchanged_rows_word_identical=True,
                    full_rebuild_word_identical=[torch.equal(a, b) for a, b in
                                                  zip(measured, full_cache, strict=True)],
                    max_abs_fp32_delta=[float((a - b).abs().amax()) for a, b in
                                        zip(measured, full_cache, strict=True)])
            rows.append(dict(panel=panel.name, panel_index_sha256=panel.index_hash, state=state,
                fp64_slots=exact, fresh_fp32_slots=fresh_slots, rebuild_fp32_slots=rebuilt,
                refreshed_fp32_slots=updated, cutoff_gap_fp64=float(
                    exact_scores[full_order[K - 1]] - exact_scores[full_order[K]]),
                max_abs_fused_score_delta=float((full_scores.cpu() - exact_scores).abs().amax()),
                fallback=fallback, forced_fallback_control=fallback_control))
    return rows, component_checks


def reference_identity(rows, directed, active_sources):
    return dict(panels=[dict(panel=row["panel"], panel_index_sha256=row["panel_index_sha256"],
                             state=row["state"], slots=row["fp64_slots"],
                             sources=[active_sources[row["state"]][i] for i in row["fp64_slots"]])
                        for row in rows],
                directed={name: directed[name] for name in ("panel", "overwritten_winner_source",
                    "inserted_source", "before_slots", "after_slots")})


def measure(calls, panels, updates, rows, device):
    reference = {(row["panel"], row["state"]): row for row in rows}
    rng = np.random.default_rng(np.random.SeedSequence((replay.PANEL_SEED, SEED, SWAP_ROWS)))
    methods = ("fresh_fused", "retained_refresh")
    samples = []
    for step in range(WARMUP + REPEATS):
        for position, panel_number in enumerate(rng.permutation(len(panels))):
            panel = panels[int(panel_number)]
            for state in (1, 0):
                expected = reference[panel.name, state]
                wall = {}
                first = (step + position + state) % len(calls)
                for method in (first, 1 - first):
                    fallback = method == 1 and expected["fallback"]
                    result, ms = replay.t3.measure(lambda: calls[method](
                        updates[state], panel.device_inputs, fallback), device)
                    if ids(result) != expected["fp64_slots"]:
                        raise ArithmeticError(f"ordered rank drift after preflight: {panel.name}/{state}")
                    wall[methods[method]] = ms
                if step >= WARMUP:
                    samples.append(dict(round=step - WARMUP, panel=panel.name, state=state,
                                        fallback=expected["fallback"], wall_ms=wall))
    summary = {name: dict(zip(("p50_ms", "p95_ms"), np.quantile(
        [row["wall_ms"][name] for row in samples], (.50, .95)).tolist(), strict=True))
               for name in methods}
    return dict(samples=samples, summary=summary, fallback_invocations=sum(row["fallback"] for row in samples),
                rounds=REPEATS, warmup_rounds=WARMUP)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--cpu-audit", type=Path)
    parser.add_argument("--cpu-audit-sha256")
    args = parser.parse_args()
    if digest(args.digits) != replay.t3.DIGITS_SHA256 or digest(Path(replay.__file__)) != PANEL_REPLAY:
        parser.error("Digits or stock panel replay did not match its pin")
    source_sha = digest(Path(__file__))
    device = torch.device(args.device)
    cpu_gate = None
    if device.type == "cuda":
        if not args.cpu_audit or not args.cpu_audit_sha256 or digest(args.cpu_audit) != args.cpu_audit_sha256:
            parser.error("CUDA requires the pinned CPU audit file and its SHA-256")
        cpu_gate = json.loads(args.cpu_audit.read_bytes())
        if cpu_gate["device"] != "cpu" or cpu_gate["source_sha256"] != source_sha:
            parser.error("CPU gate uses a different source or device")
        if torch.cuda.device_count() != 1 or not torch.cuda.get_device_name(0).startswith("NVIDIA A100"):
            parser.error("expected one NVIDIA A100")

    args.output_dir.mkdir()
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    with torch.no_grad():
        frozen, parts, splits, train_seconds = replay.cosine.wide_fixture(
            np.loadtxt(args.digits, delimiter=","), SEED, WIDTH)
        fixture = replay.t3.Fixture(f"digits_{SEED}_w{WIDTH}", *frozen, parts[1], parts[2], {})
        if tuple(splits) != SPLITS or replay.cosine.checkpoint_hash(fixture) != CHECKPOINT:
            raise ArithmeticError("published checkpoint or data split did not reproduce")
        print("T3B_REFRESH_FIXTURE_PINNED", flush=True)
        model64 = replay.cosine.moved_model(fixture, "cpu", torch.float64)
        model32 = replay.cosine.moved_model(fixture, device, torch.float32)
        source64 = replay.cosine.moved(fixture.pool, "cpu", torch.float64)
        source32 = replay.cosine.moved(fixture.pool, device, torch.float32)
        if len(source64[0]) != ACTIVE_ROWS + SWAP_ROWS:
            raise ArithmeticError("unexpected candidate split size")
        validation64 = replay.cosine.moved(fixture.validation, "cpu", torch.float64)
        panels = replay.make_panels(validation64, replay.cosine.moved(validation64, device, torch.float32), SEED)
        if len(panels) != 22:
            raise ArithmeticError("unexpected resolution of the published validation panels")
        slots = torch.tensor(SLOTS)
        reserve = torch.arange(ACTIVE_ROWS, ACTIVE_ROWS + SWAP_ROWS)
        changes = (slots, reserve)
        updates = [make_update(source32, slots.to(device), ix.to(device)) for ix in changes]
        if not bool((updates[0][1] != updates[1][1]).any(dim=1).all()):
            raise ArithmeticError("a replacement reused an identical feature row")
        active = torch.arange(ACTIVE_ROWS)
        alternate = active.clone().index_copy_(0, slots, reserve)
        active_sources = [active.tolist(), alternate.tolist()]
        states64 = [tuple(t.index_select(0, ix) for t in source64) for ix in (active, alternate)]
        states32 = [replay.cosine.moved(pool, device, torch.float32) for pool in states64]
        untouched = active[~torch.isin(active, slots)].to(device)
        directed = directed_control(model64, model32, source64, source32, panels[0])
        print("T3B_REFRESH_DIRECTED_CONTROL_PASS", flush=True)

        fresh_pool, retained_pool = (copy_pool(states32[0]) for _ in range(2))
        cache, cache_setup_ms = replay.t3.measure(lambda: replay.cache_candidates(model32, retained_pool), device)
        if cache.activations[0] is not retained_pool[0]:
            raise ArithmeticError("stock cache does not alias the first activation as expected")
        spec = (updates[0], panels[0].device_inputs, device)
        fresh, fresh_graph = bind_operator(model32, fresh_pool, *spec)
        retained, retained_graph = bind_operator(model32, retained_pool, *spec, cache)
        calls = (fresh, retained)
        print("T3B_REFRESH_OPERATORS_READY", flush=True)
        rows, component_checks = audit_cases(model64, model32, states64, states32, panels,
                                              calls, (fresh_pool, retained_pool), updates, cache, untouched)
        identity = reference_identity(rows, directed, active_sources)
        if cpu_gate is not None and (cpu_gate["reference"] != identity or cpu_gate["checkpoint"] != CHECKPOINT):
            raise ArithmeticError("CPU gate and A100 fixture references differ")
        audit = dict(device=args.device, gpu=torch.cuda.get_device_name(0) if args.device == "cuda" else None,
                     python=sys.version, torch=torch.__version__, numpy=np.__version__, cuda=torch.version.cuda,
                     source_sha256=source_sha, cpu_audit_sha256=args.cpu_audit_sha256,
                     digit_sha256=replay.t3.DIGITS_SHA256, panel_replay_sha256=PANEL_REPLAY,
                     checkpoint=CHECKPOINT, split_sha256=splits, training_wall_seconds=train_seconds,
                     seed=SEED, width=WIDTH, k=K, dtype="float32", active_rows=ACTIVE_ROWS,
                     swap_slots=SLOTS, reserved_source_rows=reserve.tolist(),
                     replacement_copy_bytes=sum(t.numel() * t.element_size() for t in updates[0]),
                     pool_index_write_bytes=sum(t.numel() * t.element_size() for t in updates[0][1:]),
                     extra_cache_index_write_bytes=sum(SWAP_ROWS * t[0].numel() * t.element_size()
                                                       for t in cache_tensors(cache)[1:]),
                     validation_copy_bytes=sum(t.numel() * t.element_size() for t in panels[0].device_inputs),
                     cache=dict(build_ms=cache_setup_ms, **replay.candidate_cache_bytes(cache, retained_pool)),
                     graph_setup={name: graph.timing() for name, graph in
                                  (("fresh_fused", fresh_graph), ("retained_refresh", retained_graph))
                                  if graph is not None},
                     reference=identity, component_checks=component_checks, rows=rows, directed=directed)
        audit_sha = checkpoint(args.output_dir / "audit.json", audit)
        print(f"T3B_REFRESH_AUDIT_PASS sha256={audit_sha}", flush=True)
        if device.type == "cuda":
            timing = measure(calls, panels, updates, rows, device)
            timing_sha = checkpoint(args.output_dir / "timing.json", dict(audit_sha256=audit_sha, **timing))
            print(f"T3B_REFRESH_TIMING_PASS sha256={timing_sha}", flush=True)
            os._exit(0)


if __name__ == "__main__":
    main()
