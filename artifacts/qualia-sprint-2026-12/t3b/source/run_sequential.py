"""Check and time the frozen T3b sequential eight-row update holdout."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
from statistics import median
import sys

import numpy as np
import torch

import update_rank_refresh as base


BASE_SHA = "f7fc11bcc4860d73ad8a529bee6a1cf8174e9ffe4e41c23dd5f5e510c91149ff"
CPU_AUDIT_SHA = "bc1fe3cc2a6d0afc97de41722afaa7368b5ee9444fc15d3af1218ff518d744b6"
BLIND = ((19, 83, 149, 212, 275, 338, 401, 464), (19, 27, 83, 91, 149, 157, 212, 220))
DIRECTED = ((19, 83, 149, 212, 275, 338, 403, 464), (19, 27, 83, 91, 149, 157, 220, 403))
BLIND_POOL = (
    "ab496070ba3856e3db5e199d2f061d08fa9974f464b904a129b152c2a113f742",
    "9e7777ea7840de2dc8bd9b34fe981fa75a3df0775590ca1024ab7ea8a1f139ce",
    "805564d295d053dfd828919641e256ee977beaf0dbdeab13755f9534d2f8caee",
)
BLIND_ORDER = "6ff674b916ede666bd7f45e4ed44f207ba5368c11b2fad3076ef4a1be1d2086a"
TURNED_ORDER = "df6a90ae5392b517e93644c4f13661cedf0356b2b84a83bf42bec39367e91f04"
WARM, ROUNDS = 1, 3
ARMS = ("fresh_fused", "retained_refresh")


def order_sha(values):
    return sha256(np.asarray(values, dtype="<i8").tobytes()).hexdigest()


def mapping_path(slot_groups):
    first, second = slot_groups
    a = np.arange(base.ACTIVE_ROWS)
    b = a.copy()
    b[list(first)] = np.arange(base.ACTIVE_ROWS, base.ACTIVE_ROWS + base.SWAP_ROWS)
    c = b.copy()
    c[list(second)] = list(reversed(first))
    return (a, b, c, b, a)


def selection(source, ids):
    indices = torch.as_tensor(ids, device=source[0].device)
    return tuple(t.index_select(0, indices) for t in source)


def update_for(source, slots, ids):
    device = source[0].device
    return base.make_update(source, torch.as_tensor(slots, device=device), torch.as_tensor(ids, device=device))


def transition(source, before, after):
    slots = np.flatnonzero(before != after)
    if len(slots) != base.SWAP_ROWS or set(after[slots]) & set(before):
        raise ArithmeticError("a transition must install eight previously inactive rows")
    if not bool((selection(source, before[slots])[0] != selection(source, after[slots])[0]).any(dim=1).all()):
        raise ArithmeticError("replacement words did not change")
    return update_for(source, slots, after[slots])


def reference_orders(model64, source64, states, panels):
    directions = [base.replay.cosine.validation_direction(model64, p.host_inputs)[0] for p in panels]
    orders = []
    for state in states[:3]:
        prepared = base.replay.fused.fused_prepare(model64, selection(source64, state))
        orders.append([base.ordered(base.raw_scores(model64, direction, prepared))[:base.K].tolist()
                       for direction in directions])
    return (*orders, orders[1], orders[0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, required=True)
    parser.add_argument("--cpu-audit", type=Path, required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    for path, digest in ((Path(base.__file__), BASE_SHA), (args.cpu_audit, CPU_AUDIT_SHA),
                         (args.digits, base.replay.t3.DIGITS_SHA256),
                         (Path(base.replay.__file__), base.PANEL_REPLAY)):
        if base.digest(path) != digest:
            raise ValueError(f"unexpected input digest: {path}")
    device = torch.device(args.device)
    cuda = device.type == "cuda"
    if cuda and (torch.cuda.device_count() != 1 or torch.cuda.get_device_name(0) != "NVIDIA A100-SXM4-80GB"):
        raise RuntimeError("expected one A100-SXM4-80GB")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    with torch.no_grad():
        frozen, parts, splits, _ = base.replay.cosine.wide_fixture(
            np.loadtxt(args.digits, delimiter=","), base.SEED, base.WIDTH)
        fixture = base.replay.t3.Fixture("digits_37_w1024", *frozen, parts[1], parts[2], {})
        if tuple(splits) != base.SPLITS or base.replay.cosine.checkpoint_hash(fixture) != base.CHECKPOINT:
            raise ArithmeticError("checkpoint or split mismatch")
        move = base.replay.cosine.moved
        val64 = move(fixture.validation, "cpu", torch.float64)
        panels = base.replay.make_panels(val64, move(val64, device, torch.float32), base.SEED)
        panel_hashes = {p.name: p.index_hash for p in panels}
        pinned = json.loads(args.cpu_audit.read_bytes())["reference"]["panels"]
        if panel_hashes != {r["panel"]: r["panel_index_sha256"] for r in pinned}:
            raise ArithmeticError("validation panel digest mismatch")
        model64 = base.replay.cosine.moved_model(fixture, "cpu", torch.float64)
        model32 = base.replay.cosine.moved_model(fixture, device, torch.float32)
        source64, source32 = move(fixture.pool, "cpu", torch.float64), move(fixture.pool, device, torch.float32)

        states = mapping_path(BLIND)
        orders = reference_orders(model64, source64, states, panels)
        if len(panels) != 22 or tuple(map(order_sha, states[:3])) != BLIND_POOL:
            raise ArithmeticError("held-out state mismatch")
        if any(order_sha(state[expected]) != BLIND_ORDER for state, expected in zip(states, orders, strict=True)):
            raise ArithmeticError("held-out FP64 orders did not match the independent CPU receipt")
        updates = [transition(source32, a, b) for a, b in zip(states[:-1], states[1:], strict=True)]
        noop = update_for(source32, np.asarray(BLIND[0]), np.asarray(BLIND[0]))
        fresh, retained = (selection(source32, states[0]) for _ in ARMS)
        measure = base.replay.t3.measure
        cache, setup_ms = measure(lambda: base.replay.cache_candidates(model32, retained), device)
        if cache.activations[0] is not retained[0]:
            raise ArithmeticError("unexpected cache aliasing")
        execution = "update-rank-graph" if cuda else "eager"
        bound = [base.bind_operator(model32, pool, noop, panels[0].device_inputs, device, cached,
                                    execution=execution, arm=arm)
                 for pool, cached, arm in zip((fresh, retained), (None, cache), ARMS, strict=True)]
        calls = [call for call, _ in bound]

        def check_state(state, untouched=None):
            expected = selection(source32, state)
            if not all(torch.equal(word, target) for pool in (fresh, retained)
                       for word, target in zip(pool, expected, strict=True)):
                raise ArithmeticError("resident pool words do not match the scheduled state")
            if untouched is not None:
                slots, saved = untouched
                if not all(torch.equal(t.index_select(0, slots), old)
                           for t, old in zip(base.cache_tensors(cache), saved, strict=True)):
                    raise ArithmeticError("changed cache words outside the update slots")

        def check_calls(update, panel, expected, fallback=False):
            found = [base.ids(call(update, panel.device_inputs, fallback and i == 1))
                     for i, call in enumerate(calls)]
            if found != [expected, expected]:
                raise ArithmeticError(f"ordered top-k mismatch on {panel.name}: {found}, expected {expected}")
            return found

        for i, panel in enumerate(panels):
            check_calls(noop, panel, orders[0][i])
            for step, update in enumerate(updates, 1):
                indices = torch.as_tensor(np.flatnonzero(states[step - 1] == states[step]), device=device)
                untouched = (indices, [t.index_select(0, indices) for t in base.cache_tensors(cache)])
                check_calls(update, panel, orders[step][i])
                check_state(states[step], untouched)

        turned = mapping_path(DIRECTED)
        directed = reference_orders(model64, source64, turned, panels)
        directed_sources = [state[order[0]].tolist() for state, order in zip(turned, directed, strict=True)]
        digests = [order_sha(state[order]) for state, order in zip(turned, directed, strict=True)]
        if digests != [BLIND_ORDER, TURNED_ORDER, BLIND_ORDER, TURNED_ORDER, BLIND_ORDER]:
            raise ArithmeticError("directed CPU orders did not reproduce")
        if any(a == b for a, b in zip(directed_sources[:-1], directed_sources[1:], strict=True)):
            raise ArithmeticError("directed control failed to change the rank")

        def check_full_rebuild(expected):
            rebuilt = base.replay.cache_candidates(model32, retained)
            direction, _ = base.replay.cosine.validation_direction(model32, panels[0].device_inputs)
            if base.ids(base.replay.cached_exact_rank(rebuilt, direction, base.K)) != expected:
                raise ArithmeticError("same-device rebuild disagreed with the frozen order")
            return [float((a - b).abs().amax()) for a, b in
                    zip(base.cache_tensors(cache), base.cache_tensors(rebuilt), strict=True)]

        rebuild_deltas = []
        for i, (before, after) in enumerate(zip(turned[:-1], turned[1:], strict=True), 1):
            check_calls(transition(source32, before, after), panels[0], directed[i][0])
            check_state(after)
            rebuild_deltas.append(check_full_rebuild(directed[i][0]))

        for step in (1, 2):
            check_calls(updates[step - 1], panels[0], orders[step][0])
        slots = np.arange(8)
        before_tie = states[2][slots].copy()
        during_tie = before_tie.copy()
        during_tie[0] = states[2][403]
        tie = update_for(source32, slots, during_tie)
        expected_tie = [137, 348, 69, 207, 0]
        check_calls(tie, panels[0], expected_tie)
        check_calls(tie, panels[0], expected_tie, fallback=True)
        rebuild_deltas.append(check_full_rebuild(expected_tie))
        check_calls(update_for(source32, slots, before_tie), panels[0], orders[2][0])
        for step in (3, 4):
            check_calls(updates[step - 1], panels[0], orders[step][0])
        check_state(states[0])
        print("SEQUENTIAL_AUDIT_PASS blind=110 directed_transitions=4 cutoff_tie=pass", flush=True)

        samples = []
        rng = np.random.default_rng(7037)
        for run in range(WARM + ROUNDS if cuda else 0):
            for pos, i in enumerate(rng.permutation(len(panels))):
                panel = panels[int(i)]
                for step, update in enumerate(updates, 1):
                    wall = {}
                    first = (run + pos + step) % len(ARMS)
                    for arm in (first, 1 - first):
                        result, ms = measure(lambda: calls[arm](update, panel.device_inputs), device)
                        if base.ids(result) != orders[step][i]:
                            raise ArithmeticError("timed order disagreed with the pinned reference")
                        wall[ARMS[arm]] = ms
                    if run >= WARM:
                        samples.append(dict(round=run - WARM, panel=panel.name, step=step, wall_ms=wall))
        check_state(states[0])
        report = dict(device=args.device, gpu=torch.cuda.get_device_name(0) if cuda else None,
                      torch=torch.__version__, cuda=torch.version.cuda, python=sys.version, numpy=np.__version__,
                      source_sha256=base.digest(Path(__file__)), base_sha256=BASE_SHA,
                      digits_sha256=base.replay.t3.DIGITS_SHA256, checkpoint=base.CHECKPOINT, split_sha256=splits,
                      panel_hashes=panel_hashes,
                      cpu_audit_sha256=CPU_AUDIT_SHA, blind_orders=110, pool_sha256=[order_sha(s) for s in states],
                      blind_order_sha256=BLIND_ORDER, directed_sources=directed_sources, forced_tie=expected_tie,
                      same_device_rebuild_max_abs_deltas=rebuild_deltas,
                      cache_build_ms=setup_ms, cache=base.replay.candidate_cache_bytes(cache, retained),
                      graph_setup={arm: graph.timing() for arm, (_, graph) in zip(ARMS, bound, strict=True)
                                   if graph is not None}, samples=samples)
        if samples:
            report["paired_median_delta_ms"] = median(s["wall_ms"][ARMS[1]] - s["wall_ms"][ARMS[0]] for s in samples)
        print("SEQUENTIAL_REPORT_SHA", base.checkpoint(args.output, report), flush=True)
        if cuda:
            # The graph runtime is deliberately isolated to this benchmark process.
            os._exit(0)


if __name__ == "__main__":
    main()
