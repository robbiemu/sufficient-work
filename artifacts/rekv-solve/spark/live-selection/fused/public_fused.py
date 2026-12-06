#!/usr/bin/env python3
"""Fuse the last checkpoint of a GPU-replayed public K8/V4 prefix with selection."""
from __future__ import annotations

import argparse
from dataclasses import dataclass, replace
from hashlib import sha256
import json
import math
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
from live_terminal import Candidate, Fixture, HEADS, PRICE, WIDTH, byte_bill, fixture_suite, make_image, make_tape, validate_fixture
from fused_device import FusedDevice, Tail


PUBLIC = {
    "pg19-L0-g1.npz": "f1206df1b18b48b566069e448739403df678a21606ccbed9f78397f7b2540e48",
    "pg19-L27-g0.npz": "851fda8bec48172824e4a5d201b0c31ac0fe93b5eea3b9a9f4bc03d676765ed8",
    "ruler-L0-g1.npz": "614971d41c0748dda762e92d517a34255acf49fd65ba288c20640b773e0484c7",
    "ruler-L27-g0.npz": "ed45a3f02d57f5024cf7b267bf461e47209576c9bd156c453f2f3be3061c599b",
}
BIDS = np.array([10880, 12800, 16384, 16384, 16384])
PAGE = 32


@dataclass
class Prefix:
    fixture: Fixture
    waves: list
    states: list
    guarded: tuple
    geometry: np.ndarray
    observation_rows: int
    observed_cpu: np.ndarray
    pivot: np.ndarray
    source: tuple


def checkpoint(cs, opened, state, waves, scale):
    if len(waves) == 0:
        raise ValueError("an issued wave must contain an action")
    ids, old, new = np.asarray(waves, dtype=np.int32).T
    candidate, keys, observed = opened(ids, old, new, state)
    z, n, a, b, e, d = candidate
    z, n, e, wide = cs.compact_checkpoint(z, n, e, scale)
    if wide:
        raise ArithmeticError("this probe requires the ordinary compact prefix")
    return (z, n, a, b, e, d), keys, observed


def estimate_alternates(k, c, snap, now, frozen_risk):
    active = frozen_risk >= min(.045, frozen_risk.max())
    k, c, snap = k[active], c[active], snap[active]
    normal = np.maximum.reduce([k / BIDS[0], c / BIDS[1], (k + c) / BIDS[2]]).max(0)
    return np.select((now == 0, now == 1, now == 2),
                     (normal, snap.max(0) / BIDS[3], k.max(0) / BIDS[4]), default=-np.inf)


def prepare(path, cs, plan, args):
    if sha256(path.read_bytes()).hexdigest() != PUBLIC[path.name]:
        raise ValueError(f"unexpected bytes for the pinned public input {path.name}")
    with np.load(path, allow_pickle=False) as capture:
        raw = tuple(np.ascontiguousarray(capture[key]) for key in ("q", "k", "v"))
        sealed = int(capture["sealed"])
    if any(x.dtype != np.uint16 for x in raw):
        raise ValueError("unsupported public capture representation")
    q, k, v = [((x.astype(np.uint32) << 16).view(np.float32)).astype(np.float64) for x in raw]
    hdr = cs.J.seal(k, v, sealed, 8, 4)
    pages, vscale, upper, base, a, b, c, opened, _, ds, snap, _ = cs.prep(
        q, k, v, sealed, hdr, 8, 4, False,
    )
    _, t, first_pressure, failed = cs.issue(base, vscale, upper)
    info = {"capture": path.name, "pinned_sha256": PUBLIC[path.name],
            "initial_max_pressure": float(first_pressure.max())}
    if not failed.any():
        return None, info | {"skip": "directed initial check passed"}

    norm = vscale * base[0][:, None]
    k0, c0, sn0 = (a + t[:, None]*b) / norm, c / norm, snap / norm
    now = np.zeros(pages, dtype=np.uint8)
    order = plan(k0, c0, first_pressure, BIDS, now, "a", 50e-6, True)
    if len(order) < 2:
        return None, info | {"skip": "initial forecast has no distinct prefix and tail",
                             "initial_order_actions": int(len(order))}
    reserve = min(2, len(order) - 1)
    initial_prefix, fixed_tail = order[:-reserve], order[-reserve:]
    estimate = first_pressure.copy()
    states, waves = [base], []
    peak = args.prefix_block
    observed_cpu = np.zeros((math.ceil(len(initial_prefix)/peak)*peak, HEADS))
    measurement_slots = {}
    for row in range(0, len(initial_prefix), peak):
        ids, act = initial_prefix[row:row + peak].T
        wave = np.column_stack([ids, now[ids], act | now[ids]]).astype(np.int32)
        state, keys, ce = checkpoint(cs, opened, states[-1], wave, upper)
        for page, coeff in zip(keys, ce.T):
            lane = int(np.flatnonzero(ids == page)[0])
            observation_slot = len(waves)*peak + lane
            observed_cpu[observation_slot] = coeff
            measurement_slots[int(page)] = observation_slot
        now[ids] |= act.astype(np.uint8)
        estimate -= k0[:, ids[act & 1 != 0]].sum(1) + c0[:, ids[act & 2 != 0]].sum(1)
        states.append(state)
        waves.append(wave)
        _, _, pressure, failed = cs.issue(state, vscale, upper)
        if not failed.any():
            return None, info | {"skip": "directed prefix check already passed",
                                 "prefix_actions": sum(len(w) for w in waves),
                                 "prefix_max_pressure": float(pressure.max())}

    fixed = tuple((int(page), int(now[page]), int(now[page] | action)) for page, action in fixed_tail)
    priority = estimate_alternates(k0, c0, sn0, now, estimate)
    already = [page for page, _, _ in fixed]
    priority[already] = -np.inf
    reserve_pool = [int(p) for p in np.argsort(-priority, kind="stable") if np.isfinite(priority[p])]
    pool = already + reserve_pool[:args.pool - len(already)]
    candidates = [
        Candidate(page, int(now[page]), tuple(a[:, page]), tuple(b[:, page]), tuple(c[:, page]),
                  tuple(snap[:, page]), tuple(ds[:, page]*base[0]), measurement_slots.get(page, -1))
        for page in pool
    ]
    final = states[-1]
    fixture = Fixture(path.name, make_image(*final), make_tape(candidates, fixed), tuple(map(tuple, observed_cpu)),
                      (vscale, upper), fixed, None)
    geometry = np.zeros((pages, 16), dtype=np.float64)
    geometry[:, 0], geometry[:, 1] = hdr[4:6]
    pivot = cs.scores(q, k[pages*PAGE:])[1].max(axis=1)
    info.update({
        "initial_order_actions": len(order), "prefix_actions": sum(len(w) for w in waves),
        "prefix_exact_operand_bytes": sum(PRICE[int(old), int(new)] for w in waves for _, old, new in w),
        "prefix_max_pressure": float(pressure.max()), "fixed_initial_only_tail": fixed,
        "staged_candidate_page_ids": pool,
        "staged_candidate_pages_with_device_replacement_C": [p.page for p in candidates if p.observation >= 0],
        "coefficient_oracle": "A/B/C from the original proxy and seal; Cs and delta from snapped proxy, independent of future exact actions",
    })
    return Prefix(fixture, waves, states, (cs, opened, final), geometry, len(observed_cpu), observed_cpu,
                  pivot, raw), info


def state_words(state):
    mass, numerator, *guard = state
    primary = np.column_stack((mass, numerator)).astype("<f4")
    side = np.stack(guard).astype("<f8").reshape(-1).view("<i4")
    return primary, side


def run_prefix(prefix, args, torch, triton, split_device, kernels):
    initial_parts, split_delta, initialize, checkpoint_kernel, _, _ = kernels
    b64 = dict(device="cuda", dtype=torch.float64)
    i32 = dict(device="cuda", dtype=torch.int32)
    npages = len(prefix.geometry)
    end = npages*PAGE
    rows = len(prefix.source[1])
    total_pages = math.ceil(rows/PAGE)
    upload = lambda a: torch.from_numpy(np.ascontiguousarray(a)).to("cuda")
    word_tensor = lambda a: upload(a.view(np.int16)).view(torch.bfloat16)
    q, k, v = map(word_tensor, prefix.source)
    pk, pv = [split_device.encode(x[:end].reshape(npages, PAGE, WIDTH), bits)
              for x, bits in zip(prefix.source[1:], (8, 4))]
    pack_tensor = lambda p: (upload(p.codes), word_tensor(p.lo), word_tensor(p.hi))
    source = (q, k, v, *pack_tensor(pk), *pack_tensor(pv), upload(prefix.pivot))
    geometry = upload(prefix.geometry)
    seed = np.frombuffer(prefix.fixture.image, dtype="<i4").copy()
    seed[:822] = 0
    image = upload(seed)
    out = torch.empty_like(image)
    parts = torch.empty((total_pages, HEADS*(WIDTH+1)), **b64)
    initial_primary, initial_aux = state_words(prefix.states[0])
    aux = upload(initial_aux)
    initial_parts[(total_pages, HEADS)](*source, parts, rows, npages, WIDTH**-.5,
                                       num_warps=8, enable_fp_fusion=False)
    for step, start in enumerate(range(0, npages, 32)):
        initialize[(4,)](parts, image, out, aux, npages, total_pages, triton.next_power_of_2(total_pages-npages),
                          start, step == 0, num_warps=4, enable_fp_fusion=False)
        image, out = out, image

    raw_v = split_device.widen(prefix.source[2])
    vscale = np.linalg.norm(raw_v, axis=1).max()
    replay_shape = SimpleNamespace(vscale=vscale)
    narrow_audit = {"initial": split_device.analyze_image(replay_shape, image.cpu().numpy(), initial_primary,
                                                            initial_aux.view(np.uint32), seed)}
    waves = prefix.waves
    peak = args.prefix_block
    payout = np.full((len(waves), peak, 3), -1, dtype=np.int32)
    aux_host = []
    for i, wave in enumerate(waves):
        payout[i, :len(wave)] = wave
        aux_host.append(state_words(prefix.states[i + 1])[1])
    actions = upload(payout)
    aux = upload(np.stack(aux_host))
    obs = torch.zeros((prefix.observation_rows, HEADS), **b64)
    delta = torch.empty((peak, HEADS*(WIDTH+1)), **b64)

    for step, wave in enumerate(waves):
        active = len(wave)
        split_delta[(active, HEADS)](*source, actions, geometry, delta, obs, rows, peak, step,
                                     WIDTH**-.5, num_warps=8, enable_fp_fusion=False)
        checkpoint_kernel[(4,)](delta, image, out, aux, active, triton.next_power_of_2(active),
                                  step, num_warps=4, enable_fp_fusion=False)
        if step == len(waves) - 1:
            previous, staged = image, out
        image, out = out, image

    computed = obs.cpu().numpy()
    cpu_mask = prefix.observed_cpu > 0.
    relative = np.max(np.abs(computed[cpu_mask] - prefix.observed_cpu[cpu_mask])
                      / prefix.observed_cpu[cpu_mask], initial=0.)
    if not math.isfinite(relative) or relative > 2.**-9:
        raise ArithmeticError("device-observed V correction deviates from the directed coefficient")
    final_primary, final_aux = state_words(prefix.states[-1])
    host_image = image.cpu().numpy()
    narrow_audit["terminal"] = split_device.analyze_image(replay_shape, host_image, final_primary,
                                                         final_aux.view(np.uint32), seed)
    narrow_audit["max_relative_observed_C_vs_directed_CPU"] = float(relative)
    fixture = replace(prefix.fixture, image=host_image.astype("<i4").tobytes(),
                      observations=tuple(map(tuple, computed)))
    aux_tail = aux[step]

    def prepare_staged():
        return checkpoint_kernel[(4,)](delta, previous, staged, aux, active, triton.next_power_of_2(active),
                                      step, num_warps=4, enable_fp_fusion=False)

    def compute_delta():
        return split_delta[(active, HEADS)](*source, actions, geometry, delta, obs, rows, peak, step,
                                           WIDTH**-.5, num_warps=8, enable_fp_fusion=False)

    tail = Tail(delta, previous, aux_tail, active, staged, prepare_staged, compute_delta)
    return fixture, tail, obs, narrow_audit


def guard(prefix, actions):
    cs, opened, state = prefix.guarded
    scale, upper = prefix.fixture.caps
    if actions:
        state, _, _ = checkpoint(cs, opened, state, actions, upper)
    _, _, pressure, failed = cs.issue(state, scale, upper)
    return {"actions": actions, "next_operand_bytes": sum(PRICE[old, new] for _, old, new in actions),
            "all_heads_directed_guard_pass": not bool(failed.any()), "max_checked_pressure": float(pressure.max())}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("project", type=Path)
    ap.add_argument("captures", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--row", action="append", choices=sorted(PUBLIC))
    ap.add_argument("--library", type=Path)
    ap.add_argument("--controls", action="store_true")
    ap.add_argument("--real-delta-timing", action="store_true")
    ap.add_argument("--short-timing", action="store_true")
    ap.add_argument("--pool", type=int, choices=range(2, 13), default=8)
    ap.add_argument("--prefix-block", type=int, choices=(8, 16, 32, 64, 128), default=8)
    ap.add_argument("--warmup", type=int, default=3)
    ap.add_argument("--repeats", type=int, default=20)
    ap.add_argument("--inner", type=int, default=128)
    args = ap.parse_args()
    if min(args.warmup, args.repeats, args.inner) < 1:
        ap.error("timing counts must be positive")
    root = args.project.resolve()
    source = root / "artifacts" / "rekv-solve"
    sys.path[:0] = [str(source / "split"), str(source / "spark"), str(root / "scripts")]
    import compact_state as cs
    from choose_lp import plan
    cs.SHORT = "trio"
    report = {
        "python_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "timing_scope": "resident last checkpoint from a real K/V delta, followed by matched fixed/live terminal selection",
        "issue_scope": "raw K/V delta production, exact terminal actions, and directed issuance all run outside these measurements",
        "prefix_scope": "initial-only cheapest forecast cover minus up to two reserved terminal actions",
        "device_auxiliary_fields": "directed CPU aux fields are staged, GPU computes compact numerator and mass and measured replacement C",
        "output_safety": "separate directed CPU issuance replay checks each proposed next batch; one-batch failure requires further reads",
        "rows": [],
    }
    device = None
    if args.library:
        import torch
        import triton
        import triton.language as tl
        from triton.language.extra.cuda import libdevice
        import split_device
        if not torch.cuda.is_available():
            ap.error("CUDA is unavailable")
        torch.cuda.init()
        device = FusedDevice(torch, args.library)
        kernels = split_device.make_kernels(triton, tl, libdevice)
        report.update(torch=str(torch.__version__), triton=triton.__version__, cuda=torch.version.cuda,
                      device=torch.cuda.get_device_name(), library_sha256=sha256(args.library.read_bytes()).hexdigest())
    if args.controls:
        controls = []
        for f in fixture_suite():
            choice, gap = validate_fixture(f)
            control = {"name": f.name, "expected_live": choice, "forecast_excess": gap}
            if device:
                tail = device.synthetic_tail(f, kernels[3], triton)
                launch, check = device.stage_fused(f, tail, prepare_short=args.short_timing)
                arms = ("staged_fixed", "staged_live", "fused_fixed", "fused_live")
                if args.short_timing:
                    arms += ("short_fixed", "short_live")
                for arm in arms:
                    launch(arm)
                    check(arm, choice if arm.endswith("_live") else f.fixed)
                control["all_device_arms_matched_checkpoint_and_action_words"] = True
            controls.append(control)
        report["controls"] = controls
    for name in args.row or sorted(PUBLIC):
        prefix, info = prepare(args.captures/name, cs, plan, args)
        report["rows"].append(info)
        if prefix is not None:
            f = prefix.fixture
            directed_choice, g = validate_fixture(f)
            info["directed_CPU_input_forecast"] = {"actions": directed_choice, "predicted_max_excess": g}
            info["bytes_each_arm"] = byte_bill(f)
            selected = directed_choice
            if device:
                f, tail, obs, numeric = run_prefix(prefix, args, torch, triton, split_device, kernels)
                selected, gap = validate_fixture(f)
                info["ordinary_GPU_input_forecast"] = {"actions": selected, "predicted_max_excess": gap}
                info["prefix_numeric_agreement"] = numeric
                info["timing"] = device.benchmark_fused(f, selected, tail, obs, args.warmup, args.repeats, args.inner)
                if args.real_delta_timing:
                    info["timing_with_real_delta"] = device.benchmark_fused(
                        f, selected, tail, obs, args.warmup, args.repeats, args.inner, real_delta=True,
                    )
                if args.short_timing:
                    info["timing_precomputed_projection"] = device.benchmark_short(
                        f, selected, tail, obs, args.warmup, args.repeats, args.inner,
                    )
            info["fixed_directed_after_next_batch"] = guard(prefix, prefix.fixture.fixed)
            info["live_directed_after_next_batch"] = guard(prefix, selected)
        print(name, json.dumps(info.get("skip", info.get("live_directed_after_next_batch"))), flush=True)
    args.output.write_text(json.dumps(report, allow_nan=False, indent=2)+"\n")


if __name__ == "__main__":
    main()
