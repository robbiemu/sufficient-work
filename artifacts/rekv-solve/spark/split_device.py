#!/usr/bin/env python3
"""Replay fixed CPU split KV actions with GPU FP64 mixed-state arithmetic.

python -B split_device.py INPUT_DIR PLAN_DIR OUTPUT.json --raw-dir RAW
"""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import statistics
from time import perf_counter_ns
from typing import NamedTuple

import numpy as np

WIDTH, HEADS, PAGE = 128, 6, 32
LIVE_WORDS = HEADS * (WIDTH + 1)
AUX_WORDS = 48
IMAGE_WORDS = 1024
SCALE = WIDTH ** -.5
ACTION_BITS = {(0, 1): 10880, (0, 2): 12800, (0, 3): 16384,
               (1, 3): 16384, (2, 3): 16384}


def widen(words):
    return ((words.astype(np.uint32) << 16).view(np.float32)).astype(np.float64)


def bf16_words(values):
    a = np.asarray(values, dtype=np.float32).view(np.uint32)
    return ((a + np.uint32(0x7fff) + ((a >> 16) & 1)) >> 16).astype(np.uint16)


class Pack(NamedTuple):
    codes: np.ndarray
    lo: np.ndarray
    hi: np.ndarray
    decoded: np.ndarray


def encode(words, bits):
    exact = widen(words)
    lo, hi = exact.min(axis=1), exact.max(axis=1)
    step = (hi - lo) / ((1 << bits) - 1)
    code = np.rint((exact - lo[:, None, :]) / np.where(step == 0., 1., step)[:, None, :])
    if np.any((code < 0) | (code >= (1 << bits))):
        raise ArithmeticError("affine codec produced invalid unsigned codes")
    decoded = (code * step[:, None, :] + lo[:, None, :]).astype(np.float32)
    code = code.astype(np.uint8)
    if bits == 4:
        code = code[..., ::2] | code[..., 1::2] << 4
    return Pack(code, bf16_words(lo), bf16_words(hi), decoded)


class Trial:
    def __init__(self, actions, checkpoints, aux, late, output, role, n_packed):
        self.actions = actions
        self.shape = tuple(np.sum(actions[:, :, 0] >= 0, axis=1).tolist())
        self.checkpoints = checkpoints
        self.aux = aux
        self.late = late
        self.output = output
        self.role = role
        if actions.ndim != 3 or actions.shape[-1] != 3 or aux.shape != (len(actions), AUX_WORDS):
            raise ValueError("unexpected action or auxiliary image shape")
        if late.shape != (*actions.shape[:2], HEADS):
            raise ValueError("unexpected value residual coefficient shape")
        if checkpoints.shape != (len(actions), HEADS, WIDTH + 1) or output.shape != (HEADS, WIDTH):
            raise ValueError("unexpected checkpoint or return shape")
        if actions.dtype != np.int32 or aux.dtype != np.uint32 or checkpoints.dtype != np.float32:
            raise ValueError("unexpected plan dtype")
        state = np.zeros(n_packed, dtype=np.int32)
        bytes_by_action = {f"{old}->{next}": 0 for old, next in ACTION_BITS}
        for group, count in zip(actions, self.shape):
            if not 0 < count <= actions.shape[1] or np.any(group[count:] != -1):
                raise ValueError("action group is not a nonempty padded prefix")
            for page, old, next in group[:count]:
                if not (0 <= page < n_packed) or state[page] != old or (old, next) not in ACTION_BITS:
                    raise ValueError("invalid or stale mixed-state transition")
                state[page] = next
                bytes_by_action[f"{old}->{next}"] += ACTION_BITS[old, next]
        self.action_bytes = bytes_by_action
        if sum(bytes_by_action.values()) != role["traffic"] or sum(self.shape) != role["logical_actions"]:
            raise ValueError("planned operand charge differs from replay")
        if "ids" in role and sha256(state.astype(np.uint8).tobytes()).hexdigest() != role["ids"]:
            raise ValueError("CPU final selection digest differs from replay")


class Capture:
    def __init__(self, path, plan_dir, entry, modes):
        self.path = path
        if sha256(path.read_bytes()).hexdigest() != entry["input_sha256"]:
            raise ValueError(f"capture hash differs from the plan for {path}")
        with np.load(path, allow_pickle=False) as data:
            self.q, self.k, self.v = [np.ascontiguousarray(data[key]) for key in ("q", "k", "v")]
            self.sealed = int(data["sealed"])
        self.rows = len(self.k)
        self.packed = self.sealed // PAGE
        self.end = self.packed * PAGE
        self.pages = (self.rows + PAGE - 1) // PAGE
        if not (PAGE <= self.sealed < self.rows <= 65_536 and self.q.shape == (HEADS, WIDTH)
                and self.k.shape == self.v.shape == (self.rows, WIDTH)
                and all(x.dtype == np.uint16 for x in (self.q, self.k, self.v))):
            raise ValueError("unsupported capture")
        if self.packed != entry["packed_pages"]:
            raise ValueError("sealed page count differs from the CPU plan")
        self.q64, self.k64, self.v64 = map(widen, (self.q, self.k, self.v))
        self.packed_k = encode(self.k[:self.end].reshape(-1, PAGE, WIDTH), 8)
        self.packed_v = encode(self.v[:self.end].reshape(-1, PAGE, WIDTH), 4)
        self.vscale = np.linalg.norm(self.v64, axis=1).max()
        plan_file = plan_dir / f"{path.stem}.plan.npz"
        if sha256(plan_file.read_bytes()).hexdigest() != entry["plan_sha256"]:
            raise ValueError("checkpoint/action tape digest differs")
        with np.load(plan_file, allow_pickle=False) as data:
            self.geometry = data["geometry"]
            self.initial = data["initial_checkpoint"]
            self.initial_aux = data["initial_aux_words"]
            self.initial_output = data["initial_output_bf16"]
            self.pivot = data["pivot"]
            self.trials = {
                name: Trial(*(data[name + "_" + suffix] for suffix in (
                    "actions", "checkpoints", "aux_words", "late_value", "output_bf16")), entry["roles"][name],
                            self.packed)
                for name in modes
            }
        if self.initial.shape != (HEADS, WIDTH + 1) or self.initial_aux.shape != (AUX_WORDS,):
            raise ValueError("invalid initial compact checkpoint")
        self.entry = entry


def make_kernels(triton, tl, libdevice):
    @triton.jit
    def div64(x, y):
        return tl.inline_asm_elementwise(
            "div.rn.f64 $0, $1, $2;", "=d,d,d", [x, y], dtype=tl.float64, is_pure=True, pack=1,
        )

    @triton.jit
    def dense_page(Data, page, N: tl.constexpr):
        row = page * 32 + tl.arange(0, 32)
        channel = tl.arange(0, 128)
        return tl.load(Data + row[:, None] * 128 + channel[None, :],
                       (row < N)[:, None], 0).to(tl.float64)

    @triton.jit
    def proxy_page(Code, Lo, Hi, page, BITS: tl.constexpr):
        row = page * 32 + tl.arange(0, 32)
        d = tl.arange(0, 128)
        lo = tl.load(Lo + page * 128 + d).to(tl.float64)
        hi = tl.load(Hi + page * 128 + d).to(tl.float64)
        step = div64(hi - lo, tl.full((128,), (1 << BITS) - 1, tl.float64))
        if BITS == 4:
            half = tl.arange(0, 64)
            pair = tl.load(Code + row[:, None] * 64 + half[None, :])
            code = tl.interleave(pair & 15, pair >> 4)
        else:
            code = tl.load(Code + row[:, None] * 128 + d[None, :])
        result = lo[None, :] + code.to(tl.float64) * step[None, :]
        return result.to(tl.float32).to(tl.float64)

    @triton.jit
    def rebuild(data, BITS: tl.constexpr):
        lo, hi = tl.min(data, 0), tl.max(data, 0)
        step = div64(hi - lo, tl.full((128,), (1 << BITS) - 1, tl.float64))
        target = div64(data - lo[None, :], tl.where(step == 0., 1., step)[None, :])
        code = libdevice.rint(target)
        proxy = lo[None, :] + code * step[None, :]
        return proxy.to(tl.float32).to(tl.float64)

    @triton.jit
    def weights(q, k, pivot, live, S: tl.constexpr):
        score = tl.sum(q[None, :] * k, 1) * S
        return libdevice.exp(tl.where(live, score - pivot, -float("inf")))

    @triton.jit
    def initial_parts(
        Q, K, V, KC, KL, KH, VC, VL, VH, Pivot, Parts,
        N: tl.constexpr, P: tl.constexpr, S: tl.constexpr,
    ):
        page, h = tl.program_id(0), tl.program_id(1)
        d = tl.arange(0, 128)
        q = tl.load(Q + h * 128 + d).to(tl.float64)
        pivot = tl.load(Pivot + h)
        if page < P:
            k = proxy_page(KC, KL, KH, page, 8)
            v = proxy_page(VC, VL, VH, page, 4)
        else:
            k = dense_page(K, page, N)
            v = dense_page(V, page, N)
        live = page * 32 + tl.arange(0, 32) < N
        w = weights(q, k, pivot, live, S)
        z = tl.sum(w, 0)
        n = tl.sum(w[:, None] * v, 0)
        base = page * 774 + h * 129
        tl.store(Parts + base, z)
        tl.store(Parts + base + 1 + d, n)

    @triton.jit
    def split_delta(
        Q, K, V, KC, KL, KH, VC, VL, VH, Pivot, Actions, Geo, Delta, LateValue,
        N: tl.constexpr, MAX: tl.constexpr, STEP: tl.constexpr, S: tl.constexpr,
    ):
        lane, h = tl.program_id(0), tl.program_id(1)
        slot = STEP * MAX + lane
        page = tl.load(Actions + slot * 3)
        old = tl.load(Actions + slot * 3 + 1)
        new = tl.load(Actions + slot * 3 + 2)
        d = tl.arange(0, 128)
        q = tl.load(Q + h * 128 + d).to(tl.float64)
        pivot = tl.load(Pivot + h)
        live = tl.full((32,), True, tl.int1)
        ce = tl.full((), 0., tl.float64)
        if new == 1:
            ke = dense_page(K, page, N)
            w_new = weights(q, ke, pivot, live, S)
            w_old = weights(q, rebuild(ke, 8), pivot, live, S)
            diff = w_new - w_old
            vp = proxy_page(VC, VL, VH, page, 4)
            dn = tl.sum(diff[:, None] * vp, 0)
            dz = tl.sum(diff, 0)
            # Read the modeled residual-line counter operand for the measured
            # exact-key, approximate-value geometry replacement.
            line = tl.load(Geo + page * 16 + tl.arange(0, 16), volatile=True)
            rv = tl.sum(tl.where(tl.arange(0, 16) == 0, line, 0.), 0)
            ov = tl.sum(tl.where(tl.arange(0, 16) == 1, line, 0.), 0)
            ce = tl.minimum(tl.sum(w_new, 0) * rv, libdevice.sqrt(tl.sum(w_new * w_new, 0)) * ov)
        elif new == 2:
            kp = proxy_page(KC, KL, KH, page, 8)
            w = weights(q, kp, pivot, live, S)
            ve = dense_page(V, page, N)
            dn = tl.sum(w[:, None] * (ve - rebuild(ve, 4)), 0)
            dz = tl.full((), 0., tl.float64)
        elif old == 1:
            ke = dense_page(K, page, N)
            w = weights(q, ke, pivot, live, S)
            ve = dense_page(V, page, N)
            dn = tl.sum(w[:, None] * (ve - rebuild(ve, 4)), 0)
            dz = tl.full((), 0., tl.float64)
        elif old == 2:
            ke = dense_page(K, page, N)
            w_new = weights(q, ke, pivot, live, S)
            w_old = weights(q, rebuild(ke, 8), pivot, live, S)
            ve = dense_page(V, page, N)
            diff = w_new - w_old
            dn = tl.sum(diff[:, None] * ve, 0)
            dz = tl.sum(diff, 0)
        else:
            ke = dense_page(K, page, N)
            w_new = weights(q, ke, pivot, live, S)
            w_old = weights(q, rebuild(ke, 8), pivot, live, S)
            ve = dense_page(V, page, N)
            vp = rebuild(ve, 4)
            dn = tl.sum(w_new[:, None] * ve - w_old[:, None] * vp, 0)
            dz = tl.sum(w_new - w_old, 0)
        base = lane * 774 + h * 129
        tl.store(Delta + base, dz)
        tl.store(Delta + base + 1 + d, dn)
        tl.store(LateValue + slot * 6 + h, ce)

    @triton.jit
    def initialize_checkpoint(
        Parts, Incoming, Outgoing, Aux,
        P: tl.constexpr, TAP: tl.constexpr, R: tl.constexpr,
        START: tl.constexpr, FIRST: tl.constexpr,
    ):
        idx = tl.program_id(0) * 256 + tl.arange(0, 256)
        bits = tl.load(Incoming + idx, volatile=True)
        g = START + tl.arange(0, 32)
        loaded = tl.load(Parts + g[:, None] * 774 + idx[None, :],
                         (g[:, None] < P) & (idx[None, :] < 774), 0.)
        delta = tl.sum(loaded, 0)
        if FIRST:
            tail_page = P + tl.arange(0, R)
            tail = tl.load(Parts + tail_page[:, None] * 774 + idx[None, :],
                           (tail_page[:, None] < TAP) & (idx[None, :] < 774), 0.)
            delta = delta + tl.sum(tail, 0)
        number = bits.to(tl.float32, bitcast=True).to(tl.float64) + delta
        refreshed = number.to(tl.float32).to(tl.int32, bitcast=True)
        staged = tl.load(Aux + idx - 774, (idx >= 774) & (idx < 822), 0)
        bits = tl.where(idx < 774, refreshed, tl.where(idx < 822, staged, bits))
        tl.store(Outgoing + idx, bits)

    @triton.jit
    def checkpoint(
        Delta, Incoming, Outgoing, Aux,
        ACTIONS: tl.constexpr, LANES: tl.constexpr, STEP: tl.constexpr,
    ):
        idx = tl.program_id(0) * 256 + tl.arange(0, 256)
        lane = tl.arange(0, LANES)
        old_bits = tl.load(Incoming + idx, volatile=True)
        changed = tl.load(Delta + lane[:, None] * 774 + idx[None, :],
                          (lane[:, None] < ACTIONS) & (idx[None, :] < 774), 0.)
        result = old_bits.to(tl.float32, bitcast=True).to(tl.float64) + tl.sum(changed, 0)
        words = result.to(tl.float32).to(tl.int32, bitcast=True)
        staged = tl.load(Aux + STEP * 48 + idx - 774, (idx >= 774) & (idx < 822), 0)
        bits = tl.where(idx < 774, words, tl.where(idx < 822, staged, old_bits))
        tl.store(Outgoing + idx, bits)

    @triton.jit
    def round_return(Image, Output):
        h = tl.program_id(0)
        d = tl.arange(0, 128)
        addr = Image + h * 129
        dz = tl.load(addr).to(tl.float32, bitcast=True).to(tl.float64)
        dn = tl.load(addr + 1 + d).to(tl.float32, bitcast=True).to(tl.float64)
        y = div64(dn, dz).to(tl.float32).to(tl.bfloat16, fp_downcast_rounding="rtne")
        tl.store(Output + h * 128 + d, y)

    @triton.jit
    def inspect_operands(
        K, V, KC, KL, KH, VC, VL, VH, KDecoded, VDecoded, KRebuilt, VRebuilt, N: tl.constexpr,
    ):
        page = tl.program_id(0)
        row = page * 32 + tl.arange(0, 32)
        d = tl.arange(0, 128)
        off = row[:, None] * 128 + d[None, :]
        pk = proxy_page(KC, KL, KH, page, 8)
        pv = proxy_page(VC, VL, VH, page, 4)
        rk = rebuild(dense_page(K, page, N), 8)
        rv = rebuild(dense_page(V, page, N), 4)
        tl.store(KDecoded + off, pk.to(tl.float32))
        tl.store(VDecoded + off, pv.to(tl.float32))
        tl.store(KRebuilt + off, rk.to(tl.float32))
        tl.store(VRebuilt + off, rv.to(tl.float32))

    return initial_parts, split_delta, initialize_checkpoint, checkpoint, round_return, inspect_operands


def stats(samples):
    return {
        "p50": statistics.median(samples),
        "p95": sorted(samples)[math.ceil(.95 * len(samples)) - 1],
        "samples": samples,
    }


def analyze_image(a, got, value, aux, seed):
    array = np.asarray(got, dtype=np.int32)
    if array.shape != (IMAGE_WORDS,):
        raise ArithmeticError("invalid GPU checkpoint image length")
    payload = array[:LIVE_WORDS].view(np.float32).reshape(HEADS, WIDTH + 1)
    if not np.isfinite(payload).all() or not (payload[:, 0] > 0).all():
        raise ArithmeticError("unusable GPU checkpoint payload")
    if not np.array_equal(array[LIVE_WORDS:LIVE_WORDS + AUX_WORDS].view(np.uint32), aux):
        raise ArithmeticError("staged coefficient/radius words did not survive the checkpoint")
    if not np.array_equal(array[LIVE_WORDS + AUX_WORDS:], seed[LIVE_WORDS + AUX_WORDS:]):
        raise ArithmeticError("4 KiB checkpoint padding did not survive the write")
    mass_error = np.abs(payload[:, 0].astype(float) - value[:, 0]) / value[:, 0]
    delta = payload[:, 1:].astype(float) - value[:, 1:]
    num_error = np.linalg.norm(delta, axis=1) / (value[:, 0] * a.vscale)
    if np.max(mass_error) > 2. ** -15 or np.max(num_error) > 2. ** -15:
        raise ArithmeticError("GPU checkpoint differs from independent CPU mixed-state replay")
    return {
        "payload_word_differences_vs_cpu": int(np.count_nonzero(payload.view(np.uint32) != value.view(np.uint32))),
        "max_relative_mass_difference_vs_cpu": float(np.max(mass_error)),
        "max_normalized_numerator_difference_vs_cpu": float(np.max(num_error)),
        "all_staged_auxiliary_words_bitwise_equal": True,
        "all_padding_words_bitwise_equal": True,
        "image_bytes_verified": array.nbytes,
    }


def independent_audit(a, candidates):
    from audit_raw_output import error_upper, reference
    dense = reference(a.q64, a.k64, a.v64)
    result = {}
    for name, (words, cpu) in candidates.items():
        upper = error_upper(dense, widen(words))
        item = {
            "exact_dense_per_head_normalized_l2_upper": upper.tolist(),
            "within_exact_dense_target": bool(np.all(upper <= .05)),
            "output_words_sha256_le_u16": sha256(words.astype("<u2").tobytes()).hexdigest(),
        }
        if cpu is not None:
            item["output_words_differing_from_cpu"] = int(np.count_nonzero(words != cpu))
            delta = np.linalg.norm(widen(words) - widen(cpu), axis=1) / a.vscale
            item["max_normalized_l2_difference_from_cpu"] = float(np.max(delta))
            if np.max(delta) > .004:
                raise ArithmeticError(f"{a.path.name}: GPU/CPU output discrepancy on {name}")
        result[name] = item
    return result


def floating_replay_reference(a):
    """Independent CPU model of the device's ordinary FP64 mixed contributions."""
    k0 = a.packed_k.decoded.astype(np.float64)
    v0 = a.packed_v.decoded.astype(np.float64)
    k1 = a.k64[:a.end].reshape(a.packed, PAGE, WIDTH)
    v1 = a.v64[:a.end].reshape(a.packed, PAGE, WIDTH)
    wp = np.exp((a.q64 @ k0.reshape(-1, WIDTH).T) * SCALE - a.pivot[:, None])
    we = np.exp((a.q64 @ k1.reshape(-1, WIDTH).T) * SCALE - a.pivot[:, None])
    wp, we = [x.reshape(HEADS, a.packed, PAGE) for x in (wp, we)]
    tail = np.exp((a.q64 @ a.k64[a.end:].T) * SCALE - a.pivot[:, None])
    z = tail.sum(axis=1)
    n = tail @ a.v64[a.end:]
    masses = wp.sum(axis=-1)
    numerators = np.einsum("hpr,prd->hpd", wp, v0)
    for group in range(0, a.packed, 32):
        z = (z + masses[:, group:group + 32].sum(1)).astype(np.float32).astype(float)
        n = (n + numerators[:, group:group + 32].sum(1)).astype(np.float32).astype(float)

    def checked(z, n, expected, aux):
        image = np.zeros(IMAGE_WORDS, np.int32)
        image[:LIVE_WORDS] = np.concatenate((z[:, None], n), axis=1).astype(np.float32).view(np.int32).reshape(-1)
        image[LIVE_WORDS:LIVE_WORDS + AUX_WORDS] = aux.view(np.int32)
        return analyze_image(a, image, expected, aux, image)

    start = checked(z, n, a.initial, a.initial_aux)
    states = {"initial": start}
    returns = {"initial": (bf16_words(n / z[:, None]), a.initial_output)}
    for name, trial in a.trials.items():
        zm, nm = z.copy(), n.copy()
        stage_audits = []
        for j, (actions, live) in enumerate(zip(trial.actions, trial.shape)):
            dz = np.zeros(HEADS)
            dn = np.zeros((HEADS, WIDTH))
            for pid, old, new in actions[:live]:
                wo = we[:, pid] if old & 1 else wp[:, pid]
                wn = we[:, pid] if new & 1 else wp[:, pid]
                vo = v1[pid] if old & 2 else v0[pid]
                vn = v1[pid] if new & 2 else v0[pid]
                dz += wn.sum(1) - wo.sum(1)
                dn += wn @ vn - wo @ vo
            zm = (zm + dz).astype(np.float32).astype(float)
            nm = (nm + dn).astype(np.float32).astype(float)
            stage_audits.append(checked(zm, nm, trial.checkpoints[j], trial.aux[j]))
        states[name] = stage_audits
        returns[name] = (bf16_words(nm / zm[:, None]), trial.output)
    return states, returns


def run_resident(a, modes, probes, args, torch, triton, kernels):
    from torch.nn.functional import scaled_dot_product_attention
    device = torch.device("cuda")
    partial, opened, init_move, step_move, round_return, operand_check = kernels
    b64 = dict(device=device, dtype=torch.float64)
    i32 = dict(device=device, dtype=torch.int32)

    def word_tensor(a):
        return torch.from_numpy(a.view(np.int16)).view(torch.bfloat16).to(device)

    def payload(x):
        return torch.from_numpy(np.ascontiguousarray(x)).to(device)

    def packed_tensor(p):
        return payload(p.codes), word_tensor(p.lo), word_tensor(p.hi)

    q, k, v = map(word_tensor, (a.q, a.k, a.v))
    kc, kl, kh = packed_tensor(a.packed_k)
    vc, vl, vh = packed_tensor(a.packed_v)
    pivot = payload(a.pivot)
    geo = payload(a.geometry)
    initial_aux = payload(a.initial_aux.view(np.int32))
    source = (q, k, v, kc, kl, kh, vc, vl, vh, pivot)
    base = np.zeros(IMAGE_WORDS, np.int32)
    base[LIVE_WORDS + AUX_WORDS:] = np.arange(IMAGE_WORDS - LIVE_WORDS - AUX_WORDS, dtype=np.int32) - 524288
    seed = payload(base)
    parts = torch.empty((a.pages, LIVE_WORDS), **b64)
    initial_steps = math.ceil(a.packed / 32)
    head_tail = triton.next_power_of_2(a.pages - a.packed)
    images = [seed] + [torch.empty(IMAGE_WORDS, **i32) for _ in range(initial_steps)]
    answer = torch.empty((HEADS, WIDTH), device=device, dtype=torch.bfloat16)
    expected_coeffs = {}
    schedule = {}
    for name, plan in a.trials.items():
        aux = payload(plan.aux.view(np.int32))
        actions = payload(plan.actions)
        nsteps, max_slots = plan.actions.shape[:2]
        computed = [torch.empty((max_slots, LIVE_WORDS), **b64) for _ in range(nsteps)]
        checkpoints = [images[-1]] + [torch.empty(IMAGE_WORDS, **i32) for _ in range(nsteps)]
        coeff = torch.empty((nsteps, max_slots, HEADS), **b64)
        expected_coeffs[name] = coeff
        schedule[name] = actions, aux, computed, checkpoints, coeff

    def start_state():
        partial[(a.pages, HEADS)](
            *source, parts, a.rows, a.packed, SCALE, num_warps=args.warps, enable_fp_fusion=False,
        )
        for step in range(initial_steps):
            init_move[(4,)](
                parts, images[step], images[step + 1], initial_aux, a.packed, a.pages,
                head_tail, step * 32, step == 0, num_warps=4, enable_fp_fusion=False,
            )

    def stage(name, step, need_read=True, need_move=True):
        plan = a.trials[name]
        actions, aux, computed, checkpoints, coeff = schedule[name]
        active = plan.shape[step]
        if need_read:
            opened[(active, HEADS)](
                *source, actions, geo, computed[step], coeff, a.rows, plan.actions.shape[1], step,
                SCALE, num_warps=args.warps, enable_fp_fusion=False,
            )
        if need_move:
            step_move[(4,)](
                computed[step], checkpoints[step], checkpoints[step + 1], aux,
                active, triton.next_power_of_2(active), step, num_warps=4, enable_fp_fusion=False,
            )

    def get_return(state):
        round_return[(HEADS,)](state, answer, num_warps=4, enable_fp_fusion=False)
        return answer

    def replay(name, initialize, need_read=True, need_move=True, emit=True):
        if initialize:
            start_state()
        for step in range(len(a.trials[name].shape)):
            stage(name, step, need_read, need_move)
        if emit:
            return get_return(schedule[name][3][-1])
        return None

    def flash():
        return scaled_dot_product_attention(q[None, :, None, :], k[None, None, :, :],
                                            v[None, None, :, :], dropout_p=0.,
                                            is_causal=False, enable_gqa=True)

    def host_words(output):
        return output.reshape(HEADS, WIDTH).view(torch.int16).cpu().numpy().view(np.uint16).copy()

    codec_results = {}
    if args.verify_operands:
        shape = (a.packed, PAGE, WIDTH)
        f32 = dict(device=device, dtype=torch.float32)
        buffers = [torch.empty(shape, **f32) for _ in range(4)]
        operand_check[(a.packed,)](
            k, v, kc, kl, kh, vc, vl, vh, *buffers, a.rows,
            num_warps=args.warps, enable_fp_fusion=False,
        )
        for name, got, wanted in zip(("K_proxy", "V_proxy", "K_rebuilt", "V_rebuilt"),
                                     buffers, (a.packed_k.decoded, a.packed_v.decoded) * 2):
            x = got.cpu().numpy()
            numeric = np.count_nonzero(x != wanted)
            if numeric:
                raise ArithmeticError(f"{a.path.name}: GPU {name} changed an affine operand")
            codec_results[name] = {
                "decoded_words": int(x.size),
                "bitwise_differences": int(np.count_nonzero(x.view(np.uint32) != wanted.view(np.uint32))),
                "numeric_differences": int(numeric),
            }
        for name, live, host in (("K", k, a.k), ("V", v, a.v)):
            received = live.view(torch.int16).cpu().numpy().view(np.uint16)
            if not np.array_equal(received, host):
                raise ArithmeticError(f"resident exact BF16 operand {name} differs")

    start_state()
    initial_checkpoint = analyze_image(a, images[-1].cpu().numpy(), a.initial, a.initial_aux, base)
    outputs = {"initial": (host_words(get_return(images[-1])), a.initial_output),
               "flash": (host_words(flash()), None)}
    state_audit = {}
    for name, trial in a.trials.items():
        y = host_words(replay(name, False))
        outputs[name] = (y, trial.output)
        states = [analyze_image(a, gpu.cpu().numpy(), numerators, aux, base)
                  for gpu, numerators, aux in zip(schedule[name][3][1:], trial.checkpoints, trial.aux)]
        coeff = expected_coeffs[name].cpu().numpy()
        visible = np.arange(trial.actions.shape[1])[None, :, None] < np.asarray(trial.shape)[:, None, None]
        touched = visible & ((trial.actions[:, :, 1] == 0) & (trial.actions[:, :, 2] == 1))[:, :, None]
        if np.any(touched) and not np.isfinite(coeff[np.broadcast_to(touched, coeff.shape)]).all():
            raise ArithmeticError("nonfinite device replacement value coefficient")
        denom = np.where(trial.late > 0, trial.late, 1.)
        ce = float(np.max(np.where(touched, np.abs(coeff - trial.late) / denom, 0.), initial=0.))
        # Trio stores the upper endpoint with ten retained fraction bits.
        if ce > 2. ** -9:
            raise ArithmeticError("GPU value coefficient differs from the offline directed counterpart")
        state_audit[name] = {
            "checkpoints": states,
            "max_relative_K_only_value_coefficient_difference": ce,
            "logical_action_bytes_by_transition": trial.action_bytes,
            "checkpoint_bytes_read": len(states) * IMAGE_WORDS * 4,
            "checkpoint_bytes_written": len(states) * IMAGE_WORDS * 4,
            "cpu_plan": trial.role,
        }

    exact = independent_audit(a, outputs)
    for name in modes:
        if not a.trials[name].role["checked_dense_fallback"] and not exact[name]["within_exact_dense_target"]:
            raise ArithmeticError("GPU replay return exceeded the exact dense error target")
    if args.raw_dir:
        np.savez(args.raw_dir / f"{a.path.stem}.raw.npz",
                 **{name + "_output_bf16": item[0] for name, item in outputs.items()})

    def initial():
        start_state()
        return get_return(images[-1])

    arms = {"flash": flash, "initial": initial}
    for name in modes:
        arms["full_" + name] = lambda name=name: replay(name, True)
        arms["phase_" + name] = lambda name=name: replay(name, False)
        if a.trials[name].shape:
            arms["release_" + name] = lambda name=name: replay(name, False, need_move=False, emit=False)
            arms["checkpoints_" + name] = lambda name=name: replay(name, False, need_read=False, emit=False)
    for name in probes:
        for index in range(2):
            old, new = a.trials[name].actions[index, 0, 1:]
            arms[f"{name}_{old}to{new}"] = lambda name=name, index=index: stage(name, index)

    timings = {name: [] for name in arms}
    wall = {name: [] for name in arms}
    begin, end = [torch.cuda.Event(enable_timing=True) for _ in range(2)]
    order = list(arms)
    for rep in range(-args.warmup, args.repeats):
        start = rep % len(order)
        selected = order[start:] + order[:start]
        if (rep // len(order)) % 2:
            selected.reverse()
        for name in selected:
            torch.cuda.synchronize()
            t0 = perf_counter_ns()
            begin.record()
            value = arms[name]()
            end.record()
            end.synchronize()
            t1 = perf_counter_ns()
            if rep >= 0:
                timings[name].append(begin.elapsed_time(end))
                wall[name].append((t1 - t0) * 1.0e-6)
            del value

    start_state()
    if not np.array_equal(host_words(get_return(images[-1])), outputs["initial"][0]):
        raise ArithmeticError("initial return varied across timed replay")
    for name in a.trials:
        if not np.array_equal(host_words(replay(name, False)), outputs[name][0]):
            raise ArithmeticError("split return varied across timed replay")
    if not np.array_equal(host_words(flash()), outputs["flash"][0]):
        raise ArithmeticError("Flash return varied across timed replay")

    def paired(samples):
        comparisons = {}
        if len(modes) > 1:
            for fixed in modes[1:]:
                for prefix in ("full_", "phase_", "release_", "checkpoints_"):
                    left, right = prefix + modes[0], prefix + fixed
                    if left in samples and right in samples:
                        comparisons[f"{left}/{right}"] = stats([x / y for x, y in zip(samples[left], samples[right])])
        for mode in modes:
            comparisons["full_" + mode + "/flash"] = stats(
                [x / y for x, y in zip(samples["full_" + mode], samples["flash"])]
            )
        return comparisons

    return {
        **a.entry,
        "operands": codec_results,
        "initial_checkpoint": initial_checkpoint,
        "initial_checkpoint_count": initial_steps,
        "initial_checkpoint_bytes_read": initial_steps * IMAGE_WORDS * 4,
        "initial_checkpoint_bytes_written": initial_steps * IMAGE_WORDS * 4,
        "initial_partials_scratch_bytes": a.pages * LIVE_WORDS * 8,
        "validated_states": state_audit,
        "validated_outputs": exact,
        "paired_event_ratio": paired(timings),
        "paired_wall_ratio": paired(wall),
        "event_ms": {name: stats(x) for name, x in timings.items()},
        "synchronized_wall_ms": {name: stats(x) for name, x in wall.items()},
        "bitwise_repeat_after_timing": True,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("plans", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--raw-dir", type=Path)
    p.add_argument("--repeats", type=int, default=12)
    p.add_argument("--warmup", type=int, default=3)
    p.add_argument("--warps", choices=(4, 8), type=int, default=8)
    p.add_argument("--no-operand-check", dest="verify_operands", action="store_false")
    p.add_argument("--reference-only", action="store_true")
    args = p.parse_args()
    if args.repeats < 1 or args.warmup < 1:
        p.error("warmup and repeats must be positive")
    if args.raw_dir:
        args.raw_dir.mkdir(parents=True, exist_ok=True)
    plan_file = args.plans / "manifest.json"
    manifest = json.loads(plan_file.read_text())
    if manifest["codec"] != [8, 4]:
        p.error("the measured operand layout requires 8-bit K and 4-bit V")
    entries = {row["file"]: row for row in manifest["rows"]}
    names = list(entries) if args.inputs.is_dir() else [args.inputs.name]
    modes, probes = manifest["modes"], manifest.get("operation_probes", [])
    report = {
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "plan_manifest_sha256": sha256(plan_file.read_bytes()).hexdigest(),
        "planned_policies": modes,
        "operation_probes": probes,
        "repeats": args.repeats,
        "warmup": args.warmup,
        "gpu_execution_scope": ("resident replay of offline chosen action IDs; GPU decoded FP32 affine values "
                                "and FP64 scalar score, exponential and contributions; CPU outward weights "
                                "and planner arithmetic are independently compared, not implemented here"),
        "initial_pivot": "CPU-directed exact suffix pivot provided as replay metadata",
        "auxiliary_words": ("four six-head FP64 plan-supplied guard fields staged inside each physical 4 KiB image; "
                            "device measures K-only value coefficient but uses the CPU bound for policy"),
        "traffic": "logical distinct page and counter-operand bytes, not hardware DRAM transactions",
        "phase_arm": "read validated resident initial compact image; timed exact release, state transfers and BF16 return",
        "full_arm": "includes packed/raw initial contribution kernels and initial compact checkpoints with uploaded pivot",
        "release_arm": "only split actions and device signed contribution outputs",
        "checkpoint_arm": "use prepared GPU deltas to measure physical 4 KiB updates",
        "timing_exclusions": "host planner and proof, encoding, sidecar construction, transfer, and allocation",
        "rows": [],
    }

    def path_for(name):
        return args.inputs / name if args.inputs.is_dir() else args.inputs

    if args.reference_only:
        for name in names:
            a = Capture(path_for(name), args.plans, entries[name], modes + probes)
            states, candidates = floating_replay_reference(a)
            report["rows"].append({
                **a.entry,
                "ordinary_FP64_vs_directed_CPU_checkpoint_audit": states,
                "independent_cpu_word_audit": independent_audit(a, candidates),
            })
            print(name, {key: len(plan.shape) for key, plan in a.trials.items()}, flush=True)
    else:
        import torch
        import triton
        import triton.language as tl
        from torch.nn.attention import SDPBackend, sdpa_kernel
        from triton.language.extra.cuda import libdevice

        if not torch.cuda.is_available():
            p.error("CUDA is unavailable")
        report.update(cuda=torch.version.cuda, torch=torch.__version__, triton=triton.__version__,
                      device=torch.cuda.get_device_name())
        kernels = make_kernels(triton, tl, libdevice)
        with torch.inference_mode(), sdpa_kernel(SDPBackend.FLASH_ATTENTION):
            for name in names:
                a = Capture(path_for(name), args.plans, entries[name], modes + probes)
                result = run_resident(a, modes, probes, args, torch, triton, kernels)
                report["rows"].append(result)
                print(name, {arm: round(value["p50"], 6) for arm, value in result["event_ms"].items()}, flush=True)
    args.output.write_text(json.dumps(report, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
