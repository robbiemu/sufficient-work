#!/usr/bin/env python3
"""Paired resident integer-affine K/V reader timing on verified BF16 captures.

Run python -B integer_timing.py INPUTS RECEIPT.json --raw-dir RAW
"""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import statistics
from time import perf_counter_ns

import numpy as np

WIDTH = 128
TILE = 128
PAGE = 32
PER_TILE = TILE // PAGE
HEADS = 6
SCALE = 128. ** -.5
EXPSCALE = math.log2(math.e)
TARGET = .05
PASS = float(np.nextafter(np.float32(TARGET), np.float32(-np.inf))) if np.float32(TARGET) > TARGET else float(np.float32(TARGET))


def make_kernels(triton, tl):
    @triton.jit
    def pair_even_odd(x, M: tl.constexpr, Half: tl.constexpr):
        even, odd = tl.split(x.reshape((M, Half, 2)))
        return even + odd

    @triton.jit
    def pairwise64(x, M: tl.constexpr):
        x32 = pair_even_odd(x, M, 32)
        x16 = pair_even_odd(x32, M, 16)
        x8 = pair_even_odd(x16, M, 8)
        x4 = pair_even_odd(x8, M, 4)
        x2 = pair_even_odd(x4, M, 2)
        x1 = pair_even_odd(x2, M, 1)
        return x1.reshape((M,))

    @triton.jit
    def pairs_to_mma_rows(lo, hi, D: tl.constexpr):
        return tl.permute(tl.join(lo, hi), (0, 2, 1)).reshape((16, D))

    @triton.jit
    def from_mma_rows(acc, D: tl.constexpr):
        separated = tl.permute(acc.reshape((8, 2, D)), (0, 2, 1))
        low, high = tl.split(separated)
        return low + 256 * high

    @triton.jit
    def signed_planes(x, D: tl.constexpr):
        hi = (x + 128) >> 8
        lo = x - 256 * hi
        return pairs_to_mma_rows(lo.to(tl.int8), hi.to(tl.int8), D)

    @triton.jit
    def round_i32(x):
        return tl.inline_asm_elementwise(
            "cvt.rni.s32.f32 $0, $1;", "=r,f", [x], dtype=tl.int32, is_pure=True, pack=1,
        )

    @triton.jit
    def exp_weight(delta, EXP: tl.constexpr):
        argument = delta * EXP
        result = tl.inline_asm_elementwise(
            "ex2.approx.f32 $0, $1;", "=f,f", [argument], dtype=tl.float32, is_pure=True, pack=1,
        )
        return tl.minimum(tl.maximum(result, 0.), 1.)

    @triton.jit
    def query_radius(squared, SCALE: tl.constexpr):
        return (1. + 0.00006103515625) * tl.sqrt_rn(squared + 7.703719777548943e-34) * SCALE

    @triton.jit
    def page_guard(Geometry, tile, q_factor, residual_factor, w, ideal_w,
                   H: tl.constexpr, G: tl.constexpr, RAW: tl.constexpr, OP: tl.constexpr):
        page = tile * 4 + tl.arange(0, 4)
        if RAW:
            key_max = tl.load(Geometry + G + page)
            rk_row = tl.full((4,), 0., tl.float32)
            rk_op = tl.full((4,), 0., tl.float32)
            rv_row = tl.full((4,), 0., tl.float32)
            rv_op = tl.full((4,), 0., tl.float32)
            code_row = tl.full((4,), 0., tl.float32)
            code_op = tl.full((4,), 0., tl.float32)
        else:
            key_max = tl.load(Geometry + page)
            rk_row = tl.load(Geometry + 4 * G + page)
            rk_op = tl.load(Geometry + 5 * G + page)
            rv_row = tl.load(Geometry + 6 * G + page)
            rv_op = tl.load(Geometry + 7 * G + page)
            code_row = tl.load(Geometry + 8 * G + page)
            code_op = tl.load(Geometry + 9 * G + page)
        value_row = tl.load(Geometry + 2 * G + page)
        score = 0.00000095367431640625 * q_factor[:, None] * key_max[None, :]
        d = (1. + 0.00006103515625) * (
            q_factor[:, None] * rk_row[None, :] + residual_factor[:, None] * code_row[None, :]
            + score + 8.271806125530277e-25
        )
        dh = tl.minimum(d, 1.)
        f = 1. + dh * (.5 + .25 * dh)
        F = dh * f
        weights = w.reshape((H, 4, 32))
        differences = tl.abs(w - ideal_w).reshape((H, 4, 32))
        m = tl.sum(weights, 2)
        er = (1. + F) * (
            (1. + 0.0001220703125) * tl.sum(differences, 2) + 0.0001220703125 * m
            + 2.710505431213761e-20
        )
        bb = m * F
        av = m * rv_row[None, :]
        ak = bb * value_row[None, :]
        if OP:
            d2 = (1. + 0.00006103515625) * (
                q_factor[:, None] * rk_op[None, :] + residual_factor[:, None] * code_op[None, :]
                + 5.656854249492381 * score + 8.271806125530277e-25
            )
            value_op = tl.load(Geometry + 3 * G + page)
            moment = tl.sqrt_rn(tl.sum(weights * weights, 2) + 1.504632769052528e-36)
            high_weight = tl.max(weights, 2)
            bb = tl.minimum(bb, f * d2 * moment)
            av = tl.minimum(av, moment * rv_op[None, :])
            ak = tl.minimum(
                bb * value_row[None, :],
                tl.minimum(value_op[None, :] * F * moment,
                           value_op[None, :] * f * d2 * high_weight),
            )
        aa = ((av + ak + value_row[None, :] * er) + 2.7755575615628914e-17) * (1. + 0.00048828125)
        bb = ((bb + er) + 2.7755575615628914e-17) * (1. + 0.00048828125)
        uncertain = tl.sum((d > 1.).to(tl.int32), 1) > 0
        return (tl.where(uncertain, float("inf"), tl.sum(aa, 1)),
                tl.where(uncertain, float("inf"), tl.sum(bb, 1)))

    @triton.jit
    def packed_partial(
        Q, KHigh, Shared, KeyMid, KeyStep, ValMid, ValStep, Geometry,
        Pivots, Mass, Num, NumNorm, BoundA, BoundB, Opened, DotTape, WeightTape, NumTape,
        TS: tl.constexpr, G: tl.constexpr, FINE: tl.constexpr, SH: tl.constexpr,
        SCALE: tl.constexpr, ES: tl.constexpr, GUARD: tl.constexpr, OP: tl.constexpr,
        TAPE: tl.constexpr,
    ):
        tile = tl.program_id(0)
        i = tl.arange(0, 128)
        j = tl.arange(0, 128)
        h = tl.arange(0, 8)
        mask = h < 6
        q = tl.load(Q + h[:, None] * 128 + j[None, :], mask[:, None], 0).to(tl.float32)
        km = tl.load(KeyMid + tile * 128 + j).to(tl.float32)
        ks = tl.load(KeyStep + tile * 128 + j).to(tl.float32)
        effective_q = q * ks[None, :]
        scale = tl.maximum(tl.max(tl.abs(effective_q), 1) * (1. / 32512.), 8.271806125530277e-25)
        q_div = tl.div_rn(effective_q, scale[:, None])
        qi = round_i32(tl.minimum(tl.maximum(q_div, -32512.), 32512.))
        qrows = signed_planes(qi, 128)
        cell = (tile * 128 + i[:, None]) * 128 + j[None, :]
        kh = tl.load(KHigh + cell)
        shared = tl.load(Shared + cell)
        high = tl.dot(qrows, tl.trans(kh), out_dtype=tl.int32)
        if FINE > 1:
            kl = (shared & (FINE - 1)).to(tl.int8)
            low = tl.dot(qrows, tl.trans(kl), out_dtype=tl.int32)
            dots = from_mma_rows(FINE * high + low, 128)
        else:
            dots = from_mma_rows(high, 128)
        bias = pairwise64(pair_even_odd(q * km[None, :], 8, 64), 8)
        scores = tl.fma(scale[:, None], dots.to(tl.float32), bias[:, None]) * SCALE
        mx = tl.max(scores, 1)
        ideal_w = exp_weight(scores - mx[:, None], ES) * 32512.
        wi = round_i32(tl.minimum(tl.maximum(ideal_w, 0.), 32512.))
        mass = tl.sum(wi, 1).to(tl.float32)
        wrows = signed_planes(wi, 128)
        vc = (shared.to(tl.int16) >> SH).to(tl.int8)
        int_num = from_mma_rows(tl.dot(wrows, vc, out_dtype=tl.int32), 128)
        vm = tl.load(ValMid + tile * 128 + j).to(tl.float32)
        vs = tl.load(ValStep + tile * 128 + j).to(tl.float32)
        num = tl.fma(int_num.to(tl.float32), vs[None, :], mass[:, None] * vm[None, :])
        offsets = h * TS + tile
        tl.store(Pivots + offsets, mx, mask)
        tl.store(Mass + offsets, mass, mask)
        tl.store(Num + offsets[:, None] * 128 + j[None, :], num, mask[:, None])
        if GUARD:
            q_factor = query_radius(tl.sum(q * q, 1), SCALE)
            residual = tl.fma(-scale[:, None], qi.to(tl.float32), effective_q)
            residual_factor = query_radius(tl.sum(residual * residual, 1), SCALE)
            aa, bb = page_guard(Geometry, tile, q_factor, residual_factor, wi.to(tl.float32),
                                ideal_w, 8, G, False, OP)
            nn = tl.sqrt_rn(tl.sum(num * num, 1) + 7.703719777548943e-34) * (1. + 0.00048828125)
            tl.store(NumNorm + offsets, nn, mask)
            tl.store(BoundA + offsets, aa, mask)
            tl.store(BoundB + offsets, bb, mask)
            tl.store(Opened + tile, 0)
        if TAPE:
            row_at = offsets[:, None] * 128 + i[None, :]
            tl.store(DotTape + row_at, dots, mask[:, None])
            tl.store(WeightTape + row_at, wi, mask[:, None])
            tl.store(NumTape + offsets[:, None] * 128 + j[None, :], int_num, mask[:, None])

    @triton.jit
    def raw_step(Q, K, V, Geometry, Pivots, Mass, Num, NumNorm, BoundA, BoundB, Opened,
                 h, tile, N: tl.constexpr, TS: tl.constexpr, G: tl.constexpr,
                 SCALE: tl.constexpr, ES: tl.constexpr, GUARD: tl.constexpr, OP: tl.constexpr):
        row = tile * 128 + tl.arange(0, 128)
        half = tl.arange(0, 64)
        i = row < N
        q0 = tl.load(Q + h * 128 + half).to(tl.float32)
        k0 = tl.load(K + row[:, None] * 128 + half[None, :], i[:, None], 0).to(tl.float32)
        a = pairwise64(k0 * q0[None, :], 128)
        q1 = tl.load(Q + h * 128 + half + 64).to(tl.float32)
        k1 = tl.load(K + row[:, None] * 128 + half[None, :] + 64, i[:, None], 0).to(tl.float32)
        b = pairwise64(k1 * q1[None, :], 128)
        scores = tl.where(i, (a + b) * SCALE, -float("inf"))
        mx = tl.max(scores, 0)
        w = exp_weight(scores - mx, ES) * 32512.
        z = tl.sum(w, 0)
        offset = h * TS + tile
        tl.store(Pivots + offset, mx)
        tl.store(Mass + offset, z)
        n2 = tl.full((), 0., tl.float32)
        for part in tl.static_range(2):
            coord = half + part * 64
            values = tl.load(V + row[:, None] * 128 + coord[None, :], i[:, None], 0).to(tl.float32)
            numerator = tl.sum(w[:, None] * values, 0)
            tl.store(Num + offset * 128 + coord, numerator)
            if GUARD:
                n2 += tl.sum(numerator * numerator, 0)
        if GUARD:
            q2 = tl.sum(q0 * q0, 0) + tl.sum(q1 * q1, 0)
            q_factor = tl.expand_dims(query_radius(q2, SCALE), 0)
            rf = tl.full((1,), 0., tl.float32)
            ww = tl.expand_dims(w, 0)
            aa, bb = page_guard(Geometry, tile, q_factor, rf, ww, ww, 1, G, True, OP)
            nn = tl.sqrt_rn(n2 + 7.703719777548943e-34) * (1. + 0.00048828125)
            tl.store(NumNorm + offset, nn)
            tl.store(BoundA + offset, aa.reshape(()))
            tl.store(BoundB + offset, bb.reshape(()))
            if h == 0:
                tl.store(Opened + tile, 1)

    @triton.jit
    def raw_partial(
        Q, K, V, Geometry, Pivots, Mass, Num, NumNorm, BoundA, BoundB, Opened, Picks,
        N: tl.constexpr, SEAL: tl.constexpr, TS: tl.constexpr, G: tl.constexpr,
        SCALE: tl.constexpr, ES: tl.constexpr, GUARD: tl.constexpr, OP: tl.constexpr,
        REPAIR: tl.constexpr, STEP: tl.constexpr,
    ):
        head = tl.program_id(0)
        if REPAIR:
            tile = tl.load(Picks + STEP)
            if tile >= 0:
                raw_step(Q, K, V, Geometry, Pivots, Mass, Num, NumNorm, BoundA, BoundB,
                         Opened, head, tile, N, TS, G, SCALE, ES, GUARD, OP)
        else:
            tile = SEAL + tl.program_id(1)
            raw_step(Q, K, V, Geometry, Pivots, Mass, Num, NumNorm, BoundA, BoundB,
                     Opened, head, tile, N, TS, G, SCALE, ES, GUARD, OP)

    @triton.jit
    def guard_pressure(A, B, Zoom, Z, NumNorm,
                       AXIS: tl.constexpr, U: tl.constexpr, VS: tl.constexpr, TAU: tl.constexpr):
        bad_a = A == float("inf")
        bad_b = B == float("inf")
        wa = tl.sum(Zoom * tl.where(bad_a, 0., A), AXIS)
        wb = tl.sum(Zoom * tl.where(bad_b, 0., B), AXIS)
        z = tl.sum(Zoom * Z, AXIS)
        n = (1. + 0.001953125) * tl.sum(Zoom * NumNorm, AXIS)
        ratio = tl.div_rn(n, tl.where(z > 0., z, 1.))
        coefficient = (1. + 0.0078125) * ratio + TAU
        if U == 0.:
            pressure = tl.full(z.shape, 0., tl.float32)
        elif VS < 5.820766091346741e-11:
            pressure = tl.full(z.shape, 1.0e30, tl.float32)
        else:
            bad = (tl.sum((bad_a | bad_b).to(tl.int32), AXIS) > 0) | (z <= 0.)
            a = (1. + 0.001953125) * wa + 0.0009765625 * U * z + (0.00390625 * (1. + 0.0078125)) * n
            b = (1. + 0.001953125) * wb + 0.0009765625 * z
            a += 6.462348535570529e-27
            b += 2.524354896707238e-29
            bound = tl.div_rn(a + coefficient * b, VS * z) * (1. + 0.00048828125)
            pressure = tl.where(bad, 1.0e30, bound)
        return pressure, z, coefficient

    @triton.jit
    def select_tile(
        Pivots, Mass, NumNorm, BoundA, BoundB, Opened, Picks, Order,
        TS: tl.constexpr, BT: tl.constexpr, SEALED: tl.constexpr, ES: tl.constexpr,
        U: tl.constexpr, VS: tl.constexpr, TAU: tl.constexpr, PASS: tl.constexpr,
        MODE: tl.constexpr, STEP: tl.constexpr, BUDGET: tl.constexpr,
    ):
        h = tl.arange(0, 8)
        t = tl.arange(0, BT)
        offset = h[:, None] * TS + t[None, :]
        valid = (h[:, None] < 6) & (t[None, :] < TS)
        mx = tl.where(valid, tl.load(Pivots + offset, valid, 0.), -float("inf"))
        shift = tl.where(valid, mx - tl.max(mx, 1)[:, None], -float("inf"))
        zoom = exp_weight(shift, ES)
        z = tl.load(Mass + offset, valid, 0.)
        norm = tl.load(NumNorm + offset, valid, 0.)
        aa = tl.load(BoundA + offset, valid, 0.)
        bb = tl.load(BoundB + offset, valid, 0.)
        pressure, total, coeff = guard_pressure(aa, bb, zoom, z, norm, 1, U, VS, TAU)
        fail = (h < 6) & (~(pressure <= PASS))
        has_failure = tl.sum(fail.to(tl.int32), 0) > 0
        closed = (t < SEALED) & (tl.load(Opened + t, t < TS, 1) == 0)
        total = tl.where(h < 6, total, 1.)
        if MODE == 0 or STEP == 0:
            if MODE == 2:
                rank = tl.max(tl.where(valid, zoom * z / total[:, None], 0.), 0)
            else:
                finite = aa != float("inf")
                per_head = zoom * tl.where(finite, aa + coeff[:, None] * bb, 0.) / total[:, None]
                per_head = tl.where(finite, per_head, 1.0e30)
                rank = tl.max(tl.where(valid & fail[:, None], per_head, 0.), 0)
            if MODE == 0:
                best = tl.argmax(tl.where(closed, rank, -1.), 0)
                available = tl.sum(closed.to(tl.int32), 0) > 0
                tl.store(Picks + STEP, tl.where(has_failure & available, best, -1))
            else:
                for j in tl.static_range(BUDGET):
                    best = tl.argmax(tl.where(closed, rank, -1.), 0)
                    available = tl.sum(closed.to(tl.int32), 0) > 0
                    elected = tl.where(has_failure & available, best, -1)
                    tl.store(Order + j, elected)
                    if j == 0:
                        tl.store(Picks, elected)
                    closed = closed & (t != best)
        else:
            planned = tl.load(Order + STEP)
            tl.store(Picks + STEP, tl.where(has_failure, planned, -1))

    @triton.jit
    def finish(
        Pivots, Mass, Num, NumNorm, BoundA, BoundB, Pressure, Out,
        TS: tl.constexpr, BT: tl.constexpr, ES: tl.constexpr,
        U: tl.constexpr, VS: tl.constexpr, TAU: tl.constexpr, GUARD: tl.constexpr,
    ):
        h = tl.program_id(0)
        t = tl.arange(0, BT)
        c = tl.program_id(1) * 8 + tl.arange(0, 8)
        off = h * TS + t
        mx = tl.load(Pivots + off, t < TS, -float("inf"))
        zoom = exp_weight(mx - tl.max(mx, 0), ES)
        z = tl.load(Mass + off, t < TS, 0.)
        n = tl.load(Num + off[:, None] * 128 + c[None, :], t[:, None] < TS, 0.)
        y = tl.div_rn(tl.sum(zoom[:, None] * n, 0), tl.sum(zoom * z, 0))
        tl.store(Out + h * 128 + c, y.to(tl.bfloat16, fp_downcast_rounding="rtne"))
        if GUARD:
            if tl.program_id(1) == 0:
                nn = tl.load(NumNorm + off, t < TS, 0.)
                a = tl.load(BoundA + off, t < TS, 0.)
                b = tl.load(BoundB + off, t < TS, 0.)
                pressure, _, _ = guard_pressure(a, b, zoom, z, nn, 0, U, VS, TAU)
                tl.store(Pressure + h, pressure)

    return packed_partial, raw_partial, select_tile, finish


def summary(samples):
    return {
        "p50": statistics.median(samples),
        "p95": sorted(samples)[math.ceil(len(samples) * .95) - 1],
        "samples": samples,
    }


def integer_tape_audit(a, tape, oracle):
    """Compare exact signed accumulators with the CPU operands."""
    observed_dot, observed_weight, observed_num = tape
    f32 = np.float32
    q = a.q64.astype(f32)
    km, ks = [oracle.common.widen(words).astype(f32)[None, :, :] for words in (a.km, a.ks)]
    effective = q[:, None, :] * ks
    scale = np.maximum(abs(effective).max(axis=2, keepdims=True) * f32(1. / 32512), f32(2. ** -80))
    q_int = np.clip(np.rint(effective / scale), -32512, 32512).astype(np.int32)
    kh = a.key_high.transpose(0, 2, 1)
    dot = a.radix * oracle.intdot(q_int, kh)
    if a.radix > 1:
        low = (a.shared & (a.radix - 1)).transpose(0, 2, 1)
        dot += oracle.intdot(q_int, low)
    if not np.array_equal(dot, observed_dot):
        fail = np.abs(dot.astype(np.int64) - observed_dot)
        raise ArithmeticError(f"{a.path.name}: {np.count_nonzero(fail)} integer score mismatches, max {fail.max()}")
    bias = oracle.tree(q[:, None, :] * km)
    scores = oracle.fma(scale, dot.astype(f32), bias[:, :, None]) * f32(SCALE)
    pivot = scores.max(2, keepdims=True)
    exact_shift = scores.astype(np.float64) - pivot.astype(np.float64)
    expected_weight = np.exp(exact_shift) * 32512.
    distance = np.abs(observed_weight.astype(np.float64) - expected_weight)
    weight_radius = .5 + expected_weight * 2. ** -15 + 2. ** -90
    if np.any((observed_weight < 0) | (observed_weight > 32512) | (distance > weight_radius)):
        raise ArithmeticError(f"{a.path.name}: integer weight outside forward envelope")
    want_num = oracle.intdot(observed_weight, a.shared // a.radix)
    if not np.array_equal(want_num, observed_num):
        fail = np.abs(want_num.astype(np.int64) - observed_num)
        raise ArithmeticError(f"{a.path.name}: {np.count_nonzero(fail)} integer value mismatches, max {fail.max()}")
    return {
        "signed_score_integer_dots_checked": int(dot.size),
        "integer_weight_codes_checked": int(observed_weight.size),
        "signed_value_integer_dots_checked": int(want_num.size),
        "integer_weight_max_distance_from_scaled_real_exp": float(distance.max()),
        "integer_weight_max_radius_utilization": float((distance / weight_radius).max()),
    }


def string_audit(kernel):
    ptx = kernel.asm.get("ptx", "")
    return {
        "ptx_sha256": sha256(ptx.encode()).hexdigest(),
        "integer_mma_instruction_lines": sum(
            "mma" in line and (".s32.s8.s8.s32" in line or ".kind::i8" in line)
            for line in ptx.splitlines()
        ),
        "floating_mma_instruction_lines": sum(
            "mma" in line and any(sig in line for sig in (".bf16", ".tf32", ".f16", ".f64"))
            for line in ptx.splitlines()
        ),
        "unflushed_ex2_instructions": ptx.count("ex2.approx.f32"),
        "ftz_modifier_lines": sum(".ftz" in line for line in ptx.splitlines()),
    }


def resident(a, args, oracle, torch, triton, kernels, raw_root):
    from torch.nn.functional import scaled_dot_product_attention

    d = torch.device("cuda")
    pack, raw, choose, finish = kernels
    f32 = dict(device=d, dtype=torch.float32)
    i32 = dict(device=d, dtype=torch.int32)

    def source(w):
        return torch.from_numpy(w.view(np.int16)).view(torch.bfloat16).to(d)

    q, k, v = [source(w) for w in (a.q, a.k, a.v)]
    km, ks, vm, vs = [source(w) for w in (a.km, a.ks, a.vm, a.vs)]
    kh, share = [torch.from_numpy(w).to(d) for w in (a.key_high, a.shared)]
    geom = torch.from_numpy(a.metadata).to(d)
    p, t = a.sealed_tiles, a.tiles
    bt = triton.next_power_of_2(t)
    sh = a.bits - 8
    f = 1 << sh
    mx, z, norm, aa, bb = [torch.empty((HEADS, t), **f32) for _ in range(5)]
    n = torch.empty((HEADS, t, WIDTH), **f32)
    flags = torch.empty(t, **i32)
    picks = torch.empty(max(1, args.repairs), **i32)
    order = torch.empty_like(picks)
    pressure = torch.empty(HEADS, **f32)
    out = torch.empty((HEADS, WIDTH), device=d, dtype=torch.bfloat16)
    placeholder = torch.empty(1, **i32)
    pair = (HEADS, t, TILE)
    qk_words, weight_words, wv_words = [
        torch.empty(pair, **i32) if args.integer_tape else placeholder for _ in range(3)
    ]
    common = oracle.common

    def producer(guard, record=False):
        return pack[(p,)](
            q, kh, share, km, ks, vm, vs, geom, mx, z, n, norm, aa, bb, flags,
            qk_words, weight_words, wv_words, t, a.total_pages, f, sh, SCALE, EXPSCALE,
            guard, args.operator, record, num_warps=args.warps, num_stages=args.stages,
            enable_fp_fusion=False,
        )

    def exact_tiles(guard, repair=False, step=0):
        return raw[(HEADS, 1 if repair else t - p)](
            q, k, v, geom, mx, z, n, norm, aa, bb, flags, picks,
            a.rows, p, t, a.total_pages, SCALE, EXPSCALE, guard, args.operator, repair, step,
            num_warps=args.raw_warps, num_stages=1, enable_fp_fusion=False,
        )

    def select(mode, step):
        return choose[(1,)](
            mx, z, norm, aa, bb, flags, picks, order, t, bt, p, EXPSCALE, a.uscale, a.vscale,
            a.tol, PASS, mode, step, args.repairs, num_warps=4, enable_fp_fusion=False,
        )

    def combine(guard):
        return finish[(HEADS, WIDTH // 8)](
            mx, z, n, norm, aa, bb, pressure, out, t, bt, EXPSCALE, a.uscale, a.vscale,
            a.tol, guard, num_warps=4, enable_fp_fusion=False,
        )

    def reader(guard, mode=None):
        producer(guard)
        if t > p:
            exact_tiles(guard)
        if mode is not None:
            for step in range(args.repairs):
                select(mode, step)
                exact_tiles(guard, True, step)
        combine(guard)
        return out

    def flash():
        return scaled_dot_product_attention(
            q[None, :, None, :], k[None, None, :, :], v[None, None, :, :],
            dropout_p=0., is_causal=False, enable_gqa=True,
        )

    arms = {
        "flash": (flash, False, False),
        "integer_proxy": (lambda: reader(False), False, False),
        "integer_guard": (lambda: reader(True), True, False),
        "feedback": (lambda: reader(True, 0), True, True),
        "fixed_certificate": (lambda: reader(True, 1), True, True),
        "fixed_mass": (lambda: reader(True, 2), True, True),
    }
    if args.repairs == 0:
        arms = {name: arm for name, arm in arms.items() if not arm[2]}

    def observe(name):
        call, has_pressure, has_repair = arms[name]
        returned = call().reshape(HEADS, WIDTH).view(torch.int16).cpu().numpy().view(np.uint16)
        y = common.widen(returned)
        pr = pressure.cpu().numpy().copy() if has_pressure else None
        ids = picks[:args.repairs].cpu().numpy().tolist() if has_repair else []
        if not np.isfinite(y).all() or (has_pressure and not np.isfinite(pr).all()):
            raise ArithmeticError(f"{a.path.name}: non-finite {name} result")
        return y, pr, ids

    packed_kernel = producer(True)
    ptx = {"packed": string_audit(packed_kernel)}
    if t > p:
        ptx["raw"] = string_audit(exact_tiles(True))
    ptx["finish"] = string_audit(combine(True))
    if ptx["packed"]["integer_mma_instruction_lines"] == 0:
        raise ArithmeticError("compiled packed kernel did not expose integer MMA in PTX")
    if any(art["floating_mma_instruction_lines"] for art in ptx.values()):
        raise ArithmeticError("compiled reader contains a floating matrix instruction")
    if any(art["ftz_modifier_lines"] for art in ptx.values()):
        raise ArithmeticError("compiled reader contains PTX flush-to-zero modifiers")
    if raw_root and args.ptx:
        for name, kernel in (("packed", packed_kernel),):
            (raw_root / f"{a.path.stem}.{name}.ptx").write_text(kernel.asm["ptx"])

    int_audit = {}
    if args.integer_tape:
        producer(True, True)
        tape = [x.cpu().numpy()[:, :p] for x in (qk_words, weight_words, wv_words)]
        int_audit = integer_tape_audit(a, tape, oracle)

    candidates = {name: observe(name) for name in arms}
    raw_path = raw_root / f"{a.path.stem}.raw.npz" if raw_root else None
    verified = common.write_arm_audits(a, candidates, raw_path)
    for name, item in verified.items():
        upper = np.array(item["directed_dense_normalized_l2_upper"])
        pr = item["prototype_pressure"]
        if pr is not None:
            p_array = np.asarray(pr)
            if np.any((p_array <= PASS) & (upper > p_array)):
                raise ArithmeticError(f"{a.path.name}: quantified pressure underbounds observed error for {name}")

    events = {name: [] for name in arms}
    wall = {name: [] for name in arms}
    start, stop = [torch.cuda.Event(enable_timing=True) for _ in range(2)]
    schedule = list(arms)
    for rep in range(-args.warmup, args.repeats):
        first = rep % len(schedule)
        rotation = schedule[first:] + schedule[:first]
        if (rep // len(schedule)) % 2:
            rotation.reverse()
        for name in rotation:
            torch.cuda.synchronize()
            t0 = perf_counter_ns()
            start.record()
            ret = arms[name][0]()
            stop.record()
            stop.synchronize()
            t1 = perf_counter_ns()
            if rep >= 0:
                events[name].append(start.elapsed_time(stop))
                wall[name].append((t1 - t0) * 1.0e-6)
            del ret

    def ratios(data, reference):
        return {name: summary([x / y for x, y in zip(values, data[reference])])
                for name, values in data.items() if name != reference}

    for name, before in candidates.items():
        after = observe(name)
        if not np.array_equal(before[0], after[0]) or not np.array_equal(before[1], after[1]) or before[2] != after[2]:
            raise ArithmeticError(f"{a.path.name}: {name} varied across timing")

    result = {
        "validation": verified,
        "observed_integer_arithmetic": int_audit,
        "compiled_instruction_audit": ptx,
        "event_ms": {name: summary(values) for name, values in events.items()},
        "synchronized_wall_ms": {name: summary(values) for name, values in wall.items()},
        "paired_event_ratio_to_flash": ratios(events, "flash"),
        "paired_wall_ratio_to_flash": ratios(wall, "flash"),
        "audit_outputs_bitwise_reproduced_after_timing": True,
    }
    for name in ("fixed_certificate", "fixed_mass"):
        if name in arms:
            result["paired_event_ratio_to_" + name] = ratios(events, name)
            result["paired_wall_ratio_to_" + name] = ratios(wall, name)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--raw-dir", type=Path)
    p.add_argument("--bits", type=int, choices=(8, 9, 10), default=9)
    p.add_argument("--repairs", type=int, choices=range(0, 17), default=4)
    p.add_argument("--repeats", type=int, default=48)
    p.add_argument("--warmup", type=int, default=12)
    p.add_argument("--warps", type=int, choices=(4, 8), default=4)
    p.add_argument("--raw-warps", type=int, choices=(4, 8), default=8)
    p.add_argument("--stages", type=int, choices=(1, 2, 3), default=1)
    p.add_argument("--no-integer-tape", action="store_false", dest="integer_tape")
    p.add_argument("--row-only", action="store_false", dest="operator")
    p.add_argument("--ptx", action="store_true")
    p.add_argument("--reference-only", action="store_true")
    args = p.parse_args()
    if min(args.repeats, args.warmup) < 1:
        p.error("repeats and warmup must be positive")
    files = sorted(args.inputs.glob("*.npz")) if args.inputs.is_dir() else [args.inputs]
    if not files:
        p.error("no matching input files")
    if args.raw_dir:
        args.raw_dir.mkdir(exist_ok=True, parents=True)
    import integer_oracle as oracle
    from kv_cert_intervals import __file__ as interval_source

    report = {
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "oracle_sha256": sha256(Path(oracle.__file__).read_bytes()).hexdigest(),
        "oracle_common_sha256": sha256(Path(oracle.common.__file__).read_bytes()).hexdigest(),
        "intervals_sha256": sha256(Path(interval_source).read_bytes()).hexdigest(),
        "per_head_normalized_l2_target": TARGET,
        "key_bits": args.bits,
        "value_bits": 16 - args.bits,
        "tile_rows": TILE,
        "repeats": args.repeats,
        "warmup": args.warmup,
        "fixed_certificate": "frozen initial guard coefficient ranking, stop on pass",
        "fixed_mass": "frozen initial maximum per-head mass ranking, stop on pass",
        "repair_attempt_budget": args.repairs,
        "operator_bound": args.operator,
        "proxy_arithmetic": "exact integer s8/s8 MMA with int32 accumulators, directed-checkable FP32 scalars",
        "raw_tile_arithmetic": "scalar FP32, explicit balanced score reduction, ordinary numerator sum",
        "runtime_guard_scope": "prototype arithmetic constants pending separate proof review",
        "fallback": "no dense fallback implemented or priced",
        "timing_scope": "resident operands, initial proxy and exact suffix, fixed number of feedback and repair launches if requested, final output and guard",
        "rows": [],
    }

    if args.reference_only:
        for path in files:
            a = oracle.Capture(path, args.bits)
            picked = oracle.compare(a, steps=args.repairs, audit=True, checks=True)
            report["rows"].append(picked)
            print(path.name, flush=True)
    else:
        global tl
        import torch
        import triton
        import triton.language as tl
        from torch.nn.attention import SDPBackend, sdpa_kernel

        if not torch.cuda.is_available():
            p.error("CUDA is unavailable")
        report.update(cuda=torch.version.cuda, torch=torch.__version__, triton=triton.__version__,
                      device=torch.cuda.get_device_name(), device_capability=torch.cuda.get_device_capability())
        kernels = make_kernels(triton, tl)
        with torch.inference_mode(), sdpa_kernel(SDPBackend.FLASH_ATTENTION):
            for path in files:
                a = oracle.Capture(path, args.bits)
                trial = resident(a, args, oracle, torch, triton, kernels, args.raw_dir)
                report["rows"].append({**a.ledger(), **trial})
                print(path.name, {name: round(values["p50"], 5)
                                  for name, values in trial["event_ms"].items()}, flush=True)
    args.output.write_text(json.dumps(report, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
