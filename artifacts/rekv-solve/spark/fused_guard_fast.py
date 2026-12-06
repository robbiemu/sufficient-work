#!/usr/bin/env python3
"""Resident grouped-query BF16 proxy and conditional error guard.

python -B fused_guard_fast.py CAPTURES RECEIPT.json [--raw-dir RAW]
Add --reference-only for an independent directed CPU audit without CUDA.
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

from kv_cert_intervals import (
    down, exp_bounds, norm_bounds, positive_sum_bounds, scores_shifted_exact,
    sqrt_upper, sum_bounds, up,
)

HEADS = 6
WIDTH = 128
PAGE = 32
SCALE = 1.0 / math.sqrt(WIDTH)
LOG2_E = math.log2(math.e)
SCORE_REL = 2.0**-20
SCORE_ABS = 2.0**-104
WEIGHT_REL = 2.0**-13
WEIGHT_ABS = 2.0**-110
LOCAL_SLACK = 1.0 + 2.0**-11
COMBINE_SLACK = 1.0 + 2.0**-9
MASS_REL = 2.0**-10
OUTPUT_REL = 2.0**-8
OUTPUT_NORM = 1.0 + 2.0**-7
UNSUPPORTED_PRESSURE = 1.0e30
TARGET = 0.05


class Packed(NamedTuple):
    coarse: np.ndarray
    fine: np.ndarray
    lower: np.ndarray
    upper: np.ndarray


def widen(words):
    return (words.astype(np.uint32) << 16).view(np.float32).astype(np.float64)


def bf16_words(values):
    return (values.astype(np.float32).view(np.uint32) >> 16).astype(np.uint16)


def round_bf16(values):
    bits = np.asarray(values, dtype=np.float32).view(np.uint32)
    high = (bits + np.uint32(0x7FFF) + ((bits >> 16) & 1)) >> 16
    return widen(high)


def encode(pages, bits):
    lo, hi = pages.min(axis=1), pages.max(axis=1)
    levels = (1 << bits) - 1
    step = (hi - lo) / levels
    codes = np.rint((pages - lo[:, None, :]) / np.where(step == 0, 1., step)[:, None, :])
    if np.any((codes < 0) | (codes > levels)):
        raise ArithmeticError("invalid affine code")
    words = codes.astype(np.uint16)
    fine = np.empty(0, dtype=np.uint8)
    if bits == 10:
        two = (words & 3).astype(np.uint8)
        fine = two[..., ::4] | (two[..., 1::4] << 2) | (two[..., 2::4] << 4) | (two[..., 3::4] << 6)
        coarse = (words >> 2).astype(np.uint8)
    elif bits == 4:
        nibbles = words.astype(np.uint8)
        coarse = nibbles[..., ::2] | (nibbles[..., 1::2] << 4)
    else:
        coarse = words.astype(np.uint8)
    return Packed(coarse, fine, bf16_words(lo), bf16_words(hi))


def fma_f32(endpoint, product):
    # A binary32 step times a 10-bit unsigned integer fits in binary64.
    # TwoSum resolves a possible double-rounding tie in the endpoint addition.
    total = endpoint + product
    recovered = total - endpoint
    remainder = (endpoint - (total - recovered)) + (product - recovered)
    rounded = total.astype(np.float32)
    other = np.nextafter(rounded, np.where(total > rounded, np.float32(np.inf), np.float32(-np.inf)))
    middle = (rounded.astype(np.float64) + other.astype(np.float64)) * .5
    change = (total == middle) & ((total > rounded) == (remainder > 0)) & (remainder != 0)
    return np.where(change, other, rounded)


def decode(packed, bits):
    coarse, fine = packed.coarse, packed.fine
    if bits == 4:
        code = np.stack((coarse & 15, coarse >> 4), axis=-1).reshape(-1, PAGE, WIDTH)
    elif bits == 10:
        low = np.stack((fine & 3, (fine >> 2) & 3, (fine >> 4) & 3, fine >> 6), axis=-1)
        code = (coarse.astype(np.uint16) << 2) | low.reshape(-1, PAGE, WIDTH)
    else:
        code = coarse
    lo, hi = (widen(x)[:, None, :] for x in (packed.lower, packed.upper))
    step = (hi.astype(np.float32) - lo.astype(np.float32)) * np.float32(1. / ((1 << bits) - 1))
    return round_bf16(fma_f32(lo, step.astype(np.float64) * code))


def frobenius_norm(x):
    return norm_bounds(x.reshape(len(x), -1))[1]


def spectral_upper(pages):
    # Enclose ||X||_op by successively squaring Gram matrices and applying
    # ||G||_op <= ||G||_F to the last one. Scale by an exact power of two.
    row_count = pages.shape[1]
    exponent = np.frexp(np.max(np.abs(pages), axis=(1, 2)))[1]
    x = np.ldexp(pages, -exponent[:, None, None])
    allowance = []
    for _ in range(4):
        peak = np.max(np.abs(x), axis=(1, 2))
        # Inner dimension <=128, round-to-nearest binary64, arbitrary order
        # of ordinary products and sums. Cover underflow after powering.
        allowance.append(up(up(np.square(peak)) * (2.0**-43 * row_count * x.shape[2]) + 2.0**-900))
        x = x @ x.transpose(0, 2, 1)
    bound = frobenius_norm(x)
    for radius in reversed(allowance):
        bound = sqrt_upper(up(bound + radius))
    upper = up(np.ldexp(bound, exponent))
    return np.where(np.all(pages == 0, axis=(1, 2)), 0., upper)


def upper32(values):
    values = np.asarray(values, dtype=np.float64)
    rounded = values.astype(np.float32)
    return np.where(rounded < values, np.nextafter(rounded, np.float32(np.inf)), rounded)


def lower32(values):
    values = np.asarray(values, dtype=np.float64)
    rounded = values.astype(np.float32)
    return np.where(rounded > values, np.nextafter(rounded, np.float32(-np.inf)), rounded)


def page_rows(values, pages):
    missing = pages * PAGE - len(values)
    return np.pad(values, ((0, missing), (0, 0))).reshape(pages, PAGE, WIDTH)


def row_norm_upper(pages):
    return norm_bounds(pages)[1].max(axis=-1)


class Capture:
    def __init__(self, path, pages_per_tile, bits):
        self.path = path
        self.bits = bits
        self.pages_per_tile = pages_per_tile
        with np.load(path, allow_pickle=False) as data:
            self.q, self.k, self.v = [np.ascontiguousarray(data[key]) for key in ("q", "k", "v")]
            self.sealed = int(data["sealed"].item())
        self.rows = len(self.k)
        if not (
            PAGE <= self.sealed < self.rows <= 65_536
            and self.q.shape == (HEADS, WIDTH)
            and self.k.shape == self.v.shape == (self.rows, WIDTH)
            and all(x.dtype == np.uint16 for x in (self.q, self.k, self.v))
        ):
            raise ValueError(f"{path}: wrong BF16 operand shapes or sealed length")
        self.q64, self.k64, self.v64 = map(widen, (self.q, self.k, self.v))
        if any(not np.all(np.isfinite(x) & (np.abs(x) <= 2**16))
               for x in (self.q64, self.k64, self.v64)):
            raise ValueError(f"{path}: operand outside the finite ABS <= 2**16 domain")
        self.pages = self.sealed // PAGE
        self.end = self.pages * PAGE
        self.tile_rows = pages_per_tile * PAGE
        self.tiles = (self.rows + self.tile_rows - 1) // self.tile_rows
        self.total_pages = (self.rows + PAGE - 1) // PAGE
        self.k_paged = page_rows(self.k64, self.total_pages)
        self.v_paged = page_rows(self.v64, self.total_pages)
        self.packed_k = encode(self.k_paged[:self.pages], self.bits)
        self.packed_v = encode(self.v_paged[:self.pages], 4)
        self.key_proxy = self.k_paged.copy()
        self.val_proxy = self.v_paged.copy()
        self.key_proxy[:self.pages] = decode(self.packed_k, self.bits)
        self.val_proxy[:self.pages] = decode(self.packed_v, 4)
        rk = self.k_paged[:self.pages] - self.key_proxy[:self.pages]
        rv = self.v_paged[:self.pages] - self.val_proxy[:self.pages]
        # BF16 differences are finite normal binary64 whenever nonzero.
        # This inflation covers their subtraction error and FP64 products.
        residual_slack = 1. + 2.**-47
        kp, ke, ve = map(row_norm_upper, (self.key_proxy, self.k_paged, self.v_paged))
        k_row, k_op = row_norm_upper(rk), spectral_upper(rk)
        v_row, v_op = row_norm_upper(rv), spectral_upper(rv)
        residuals = [np.pad(up(x * residual_slack), (0, self.total_pages - self.pages))
                     for x in (k_row, k_op, v_row, v_op)]
        self.metadata = upper32(np.stack((kp, ke, ve, spectral_upper(self.v_paged), *residuals)))
        v_lower = norm_bounds(self.v64)[0].max()
        self.vscale = float(lower32(v_lower))
        self.uscale = float(upper32(max(ve.max(), row_norm_upper(self.val_proxy).max())))
        self.tol = float(lower32(down(TARGET * self.vscale)))

    def ledger(self):
        return {
            "file": self.path.name,
            "input_sha256": sha256(self.path.read_bytes()).hexdigest(),
            "rows": self.rows,
            "sealed_input_rows": self.sealed,
            "packed_pages": self.pages,
            "raw_suffix_rows": self.rows - self.end,
            "dense_kv_bytes": self.k.nbytes + self.v.nbytes,
            "packed_k_payload_bytes": self.packed_k.coarse.nbytes + self.packed_k.fine.nbytes,
            "packed_v_payload_bytes": self.packed_v.coarse.nbytes,
            "packed_extrema_bytes": sum(p.lower.nbytes + p.upper.nbytes
                                        for p in (self.packed_k, self.packed_v)),
            "seal_header_bytes": self.metadata.nbytes,
            "raw_suffix_bytes": (self.rows - self.end) * WIDTH * 4,
            "pages_per_tile": self.pages_per_tile,
            "tiles": self.tiles,
            "empty_repair_sentinel": -1,
            "paired_native_output_bytes": HEADS * WIDTH * 2,
            "partial_output_bytes": HEADS * self.tiles * (WIDTH + 5) * 4,
            "vmax_lower": self.vscale,
            "proxy_and_exact_value_row_norm_upper": self.uscale,
        }


def coefficients(weight, exp32, q_norm, key_norm, value_norm, value_op, rk_row, rk_op, rv_row, rv_op,
                 real_page, mode):
    q_factor = q_norm * SCALE
    score_error = np.float32(SCORE_REL) * q_factor * key_norm + np.float32(SCORE_ABS)
    logit_inf = q_factor * rk_row + score_error
    logit_l2 = q_factor * rk_op + np.float32(math.sqrt(PAGE)) * score_error
    polynomial_at = np.minimum(logit_inf, np.float32(1.))
    ratio = np.float32(1.) + polynomial_at * (np.float32(.5) + np.float32(.25) * polynomial_at)
    expm1 = polynomial_at * ratio
    mass = weight.sum(axis=-1)
    moment = np.sqrt((weight * weight).sum(axis=-1) + np.float32(2.0**-119))
    max_weight = weight.max(axis=-1)
    exp_round = np.float32(1. + WEIGHT_REL) * np.abs(weight - exp32).sum(axis=-1)
    exp_round = (np.float32(1.) + expm1) * (
        exp_round + np.float32(WEIGHT_REL) * mass + np.float32(PAGE * WEIGHT_ABS)
    )
    delta_mass = mass * expm1
    delta_value = mass * rv_row
    delta_key = delta_mass * value_norm
    if mode == "operator":
        delta_mass = np.minimum(delta_mass, moment * ratio * logit_l2)
        delta_value = np.minimum(delta_value, moment * rv_op)
        delta_key = np.minimum.reduce((delta_mass * value_norm,
                                       value_op * expm1 * moment,
                                       value_op * ratio * max_weight * logit_l2))
    aa = ((delta_value + delta_key) + exp_round * value_norm) * np.float32(LOCAL_SLACK)
    bb = (delta_mass + exp_round) * np.float32(LOCAL_SLACK)
    return (np.where(real_page, aa, 0.), np.where(real_page, bb, 0.), real_page & (logit_inf > 1.))


class Partials(NamedTuple):
    mx: np.ndarray
    z: np.ndarray
    n: np.ndarray
    n_norm: np.ndarray
    aa: np.ndarray
    bb: np.ndarray


def strict_audit(a, outputs):
    """Directed exact-input softmax norm bound for each emitted BF16 row."""
    slo, shi = scores_shifted_exact(a.q64, a.k64)
    wl, wu = exp_bounds(slo, shi)
    zl = positive_sum_bounds(wl)[0]
    vs = norm_bounds(a.v64)[0].max()
    checks = {}
    for name, candidate in outputs.items():
        upper = []
        for h, y in enumerate(candidate):
            lo, hi = down(a.v64 - y), up(a.v64 - y)
            lo_w = np.where(lo < 0., wu[h, :, None], wl[h, :, None])
            hi_w = np.where(hi < 0., wl[h, :, None], wu[h, :, None])
            nl = sum_bounds(down(lo * lo_w).T)[0]
            nh = sum_bounds(up(hi * hi_w).T)[1]
            radius = norm_bounds(np.maximum(np.abs(nl), np.abs(nh)))[1]
            if vs == 0:
                upper.append(0. if not np.any(y) else float(UNSUPPORTED_PRESSURE))
            else:
                upper.append(float(up(up(radius / zl[h]) / vs)))
        checks[name] = upper
    return checks


def cpu_partials(a, operator=True, expanded=()):
    change = np.zeros(a.total_pages, dtype=bool)
    for tile in expanded:
        change[tile * a.pages_per_tile:(tile + 1) * a.pages_per_tile] = True
    use_exact = change[:, None, None]
    k = np.where(use_exact, a.k_paged, a.key_proxy).reshape(-1, WIDTH)[:a.rows]
    v = np.where(use_exact, a.v_paged, a.val_proxy).reshape(-1, WIDTH)[:a.rows]
    pad = a.tiles * a.tile_rows - a.rows
    score = ((a.q64 @ k.T) * SCALE).astype(np.float32)
    score = np.pad(score, ((0, 0), (0, pad)), constant_values=-np.inf).reshape(HEADS, a.tiles, -1)
    mx = score.max(axis=-1)
    exp32 = np.exp2((score - mx[:, :, None]) * np.float32(LOG2_E))
    b = round_bf16(exp32).astype(np.float32)
    z = b.sum(axis=-1)
    vt = np.pad(v.astype(np.float32), ((0, pad), (0, 0))).reshape(a.tiles, a.tile_rows, WIDTH)
    n = np.einsum("htr,trd->htd", b, vt)
    k_norm, ke_norm, v_norm, v_op, *residual = a.metadata
    k_norm = np.where(change, ke_norm, k_norm)
    residual = [np.where(change, 0., x) for x in residual]
    headers = np.pad(np.stack((k_norm, v_norm, v_op, *residual)),
                     ((0, 0), (0, a.tiles * a.pages_per_tile - a.total_pages)))
    bp, ep = (x.reshape(HEADS, -1, PAGE) for x in (b, exp32))
    qn = np.sqrt(np.square(a.q64.astype(np.float32)).sum(1) + np.float32(2.0**-112)) * np.float32(LOCAL_SLACK)
    real = np.arange(a.tiles * a.pages_per_tile)[None, :] < a.total_pages
    aa, bb, bad = coefficients(bp, ep, qn[:, None], *headers, real,
                               "operator" if operator else "row")
    aa = aa.reshape(HEADS, a.tiles, a.pages_per_tile).sum(axis=-1)
    bb = bb.reshape(HEADS, a.tiles, a.pages_per_tile).sum(axis=-1)
    bad = bad.reshape(HEADS, a.tiles, a.pages_per_tile).any(axis=-1)
    n_norm = np.sqrt(np.square(n).sum(2) + np.float32(2.0**-112)) * np.float32(LOCAL_SLACK)
    return Partials(mx, z, n, n_norm, np.where(bad, np.inf, aa), np.where(bad, np.inf, bb))


def cpu_summary(a, partials):
    mx, z, n, n_norm, aa, bb = partials
    zoom = np.exp2((mx - mx.max(axis=1, keepdims=True)) * np.float32(LOG2_E))
    tz = (zoom * z).sum(axis=-1)
    num = (zoom[:, :, None] * n).sum(axis=1)
    av = (zoom * np.where(np.isfinite(aa), aa, 0.)).sum(axis=-1)
    bv = (zoom * np.where(np.isfinite(bb), bb, 0.)).sum(axis=-1)
    u = np.float32(a.uscale)
    t = np.float32(a.tol)
    n_mag = np.float32(COMBINE_SLACK) * (zoom * n_norm).sum(axis=-1)
    a_upper = (np.float32(COMBINE_SLACK) * av + np.float32(MASS_REL) * u * tz
               + np.float32(OUTPUT_REL) * n_mag + np.float32(2.0**-87))
    b_upper = np.float32(COMBINE_SLACK) * bv + np.float32(MASS_REL) * tz + np.float32(2.0**-95)
    coefficient = np.float32(OUTPUT_NORM) * n_mag / tz + t
    if a.uscale == 0:
        pressure = np.zeros(HEADS, dtype=np.float32)
    elif a.vscale < 2.0**-80:
        pressure = np.full(HEADS, UNSUPPORTED_PRESSURE, dtype=np.float32)
    else:
        pressure = (a_upper + coefficient * b_upper) / (np.float32(a.vscale) * tz)
        pressure *= np.float32(LOCAL_SLACK)
        pressure = np.where(np.isfinite(aa).all(axis=-1), pressure, UNSUPPORTED_PRESSURE)
    y = round_bf16(num / tz[:, None])
    return y, pressure, zoom, tz, coefficient


def cpu_pick(a, partials, expanded):
    _, pressure, zoom, tz, coefficient = cpu_summary(a, partials)
    if np.all(pressure <= float(lower32(TARGET))):
        return -1
    eligible = np.arange(a.tiles) * a.pages_per_tile < a.pages
    eligible[list(expanded)] = False
    if not eligible.any():
        return -1
    finite = np.isfinite(partials.aa)
    prioritized = np.where(finite, partials.aa + coefficient[:, None] * partials.bb, 0.)
    weighted = np.where(finite, zoom * prioritized / tz[:, None], np.float32(1.0e30))
    priorities = np.where(pressure[:, None] > float(lower32(TARGET)), weighted, -1.).max(axis=0)
    return int(np.where(eligible, priorities, -1.).argmax())


def cpu_reader(a, op, repairs, fixed=False):
    expanded = []
    partials = cpu_partials(a, op, expanded)
    if fixed and repairs:
        _, pressure, zoom, tz, _ = cpu_summary(a, partials)
        if np.any(pressure > float(lower32(TARGET))):
            rank = (zoom * partials.z / tz[:, None]).max(axis=0)
            eligible = np.flatnonzero(np.arange(a.tiles) * a.pages_per_tile < a.pages)
            expanded = eligible[np.argsort(-rank[eligible], kind="stable")[:repairs]].tolist()
            partials = cpu_partials(a, op, expanded)
    else:
        for _ in range(repairs):
            selected = cpu_pick(a, partials, expanded)
            if selected < 0:
                break
            expanded.append(selected)
            partials = cpu_partials(a, op, expanded)
    output, pressure, *_ = cpu_summary(a, partials)
    return output, pressure, expanded


def repair_ledger(a, picks):
    live = [int(pick) for pick in picks if pick >= 0]
    raw = sum(min(a.tile_rows, a.rows - tile * a.tile_rows) * WIDTH * 4 for tile in live)
    newly_restored = sum(min(a.pages_per_tile, a.pages - tile * a.pages_per_tile) for tile in live)
    return {
        "selected_tiles": live,
        "newly_restored_sealed_pages": newly_restored,
        "exact_restore_raw_read_bytes": raw,
    }


def write_arm_audits(a, candidates, raw_path):
    checks = strict_audit(a, {name: y for name, (y, _, _) in candidates.items()})
    result = {}
    tape = {}
    for name, (y, pressure, picks) in candidates.items():
        err = np.array(checks[name])
        passes = pressure <= float(lower32(TARGET)) if pressure is not None else None
        result[name] = {
            **repair_ledger(a, picks),
            "directed_dense_normalized_l2_upper": err.tolist(),
            "directed_dense_pass_all_heads": bool(np.all(err <= TARGET)),
            "prototype_pressure": pressure.tolist() if pressure is not None else None,
            "prototype_pass_all_heads": bool(np.all(passes)) if pressure is not None else None,
        }
        if pressure is not None and np.any(passes & (err > TARGET)):
            raise ArithmeticError(f"unsafe observed pass on {a.path.name}, arm {name}")
        tape[name + "_output_bf16"] = bf16_words(y)
        if pressure is not None:
            tape[name + "_pressure"] = pressure
        tape[name + "_selected_tiles"] = np.array(picks, dtype=np.int32)
    if raw_path:
        np.savez(raw_path, **tape)
    return result


def cpu_run(a, repairs, raw_path):
    candidates = {
        "guard_row": cpu_reader(a, False, 0),
        "guard_operator": cpu_reader(a, True, 0),
        "adaptive_row": cpu_reader(a, False, repairs),
        "fixed_mass_row": cpu_reader(a, False, repairs, True),
        "adaptive_operator": cpu_reader(a, True, repairs),
        "fixed_mass": cpu_reader(a, True, repairs, True),
    }
    return {"validation": write_arm_audits(a, candidates, raw_path)}


def make_kernels(triton, tl):
    @triton.jit
    def affine_rows(Code, Low, High, page, channel,
                    P: tl.constexpr, C: tl.constexpr, R: tl.constexpr, D: tl.constexpr,
                    INVERSE_LEVELS: tl.constexpr):
        base = page[:, None] * D + channel[None, :]
        lo = tl.load(Low + base, (page < P)[:, None], 0).to(tl.float32)
        hi = tl.load(High + base, (page < P)[:, None], 0).to(tl.float32)
        step = (hi - lo) * INVERSE_LEVELS
        row_lo = tl.broadcast_to(lo[:, None, :], (C, R, D)).reshape((C * R, D))
        row_step = tl.broadcast_to(step[:, None, :], (C, R, D)).reshape((C * R, D))
        return tl.fma(Code.to(tl.float32), row_step, row_lo).to(tl.bfloat16, fp_downcast_rounding="rtne")

    @triton.jit
    def page_guard(Geometry, q, page, weights, pre_round,
                   G: tl.constexpr, C: tl.constexpr, R: tl.constexpr, SS: tl.constexpr,
                   REPAIR: tl.constexpr, OPERATOR: tl.constexpr):
        real_page = page < G
        if REPAIR:
            key_norm = tl.load(Geometry + G + page, real_page, 0.)
            rk_max = tl.full((C,), 0., tl.float32)
            rk_op = tl.full((C,), 0., tl.float32)
            rv_max = tl.full((C,), 0., tl.float32)
            rv_op = tl.full((C,), 0., tl.float32)
        else:
            key_norm = tl.load(Geometry + page, real_page, 0.)
            rk_max = tl.load(Geometry + 4 * G + page, real_page, 0.)
            rk_op = tl.load(Geometry + 5 * G + page, real_page, 0.)
            rv_max = tl.load(Geometry + 6 * G + page, real_page, 0.)
            rv_op = tl.load(Geometry + 7 * G + page, real_page, 0.)
        value_norm = tl.load(Geometry + 2 * G + page, real_page, 0.)
        qf = q.to(tl.float32)
        qnorm = (tl.sqrt(tl.sum(qf * qf, 1) + 1.925929944387236e-34) * (1.0 + 0.00048828125)) * SS
        score_err = 9.5367431640625e-07 * qnorm[:, None] * key_norm[None, :] + 4.930380657631324e-32
        d = qnorm[:, None] * rk_max[None, :] + score_err
        d_eval = tl.minimum(d, 1.)
        ratio = 1. + d_eval * (0.5 + 0.25 * d_eval)
        f = d_eval * ratio
        b = weights.reshape((16, C, R))
        difference = tl.abs(weights - pre_round).reshape((16, C, R))
        m = tl.sum(b, 2)
        rnd = (1. + f) * ((1. + 0.0001220703125) * tl.sum(difference, 2)
                         + 0.0001220703125 * m + R * 7.703719777548943e-34)
        delta_mass = m * f
        delta_value = m * rv_max[None, :]
        delta_key = delta_mass * value_norm[None, :]
        if OPERATOR:
            value_op = tl.load(Geometry + 3 * G + page, real_page, 0.)
            d2 = qnorm[:, None] * rk_op[None, :] + 5.656854249492381 * score_err
            br = tl.sqrt(tl.sum(b * b, 2) + 1.504632769052528e-36)
            bm = tl.max(b, 2)
            delta_mass = tl.minimum(delta_mass, br * ratio * d2)
            delta_value = tl.minimum(delta_value, br * rv_op[None, :])
            delta_key = tl.minimum(delta_mass * value_norm[None, :],
                                   tl.minimum(value_op[None, :] * f * br,
                                              value_op[None, :] * ratio * bm * d2))
        aa = ((delta_value + delta_key) + rnd * value_norm[None, :]) * (1. + 0.00048828125)
        bb = (delta_mass + rnd) * (1. + 0.00048828125)
        bad = tl.sum((real_page[None, :] & (d > 1.)).to(tl.int32), 1) > 0
        return (tl.where(bad, float("inf"), tl.sum(tl.where(real_page[None, :], aa, 0.), 1)),
                tl.where(bad, float("inf"), tl.sum(tl.where(real_page[None, :], bb, 0.), 1)))

    @triton.jit
    def chunk_step(Q, K, V, KC, KF, KL, KU, VC, VL, VU, Geometry, MaxLogit, Mass,
                   Num, NumNorm, BoundA, BoundB, Opened, chunk,
                   N: tl.constexpr, P: tl.constexpr, T: tl.constexpr, G: tl.constexpr,
                   R: tl.constexpr, C: tl.constexpr, D: tl.constexpr,
                   SCALE: tl.constexpr, ES: tl.constexpr, KEY_BITS: tl.constexpr,
                   GUARD: tl.constexpr, OPERATOR: tl.constexpr, REPAIR: tl.constexpr):
        head = tl.arange(0, 16)
        real_head = head < 6
        page = chunk * C + tl.arange(0, C)
        row = chunk * (C * R) + tl.arange(0, C * R)
        channel = tl.arange(0, D)
        flat = row[:, None] * D + channel[None, :]
        packed_row = row < P * R
        raw_row = (~packed_row) & (row < N)
        q = tl.load(Q + head[:, None] * D + channel[None, :], real_head[:, None], 0)

        if REPAIR:
            key = tl.load(K + flat, (row < N)[:, None], 0)
        else:
            key = tl.full((C * R, D), 0, tl.bfloat16)
            if chunk * C < P:
                code = tl.load(KC + flat, packed_row[:, None], 0)
                if KEY_BITS == 10:
                    quarter = tl.arange(0, D // 4)
                    fine = tl.load(KF + row[:, None] * (D // 4) + quarter[None, :],
                                   packed_row[:, None], 0)
                    even = tl.interleave(fine & 3, (fine >> 4) & 3)
                    odd = tl.interleave((fine >> 2) & 3, fine >> 6)
                    code = (code.to(tl.uint16) << 2) | tl.interleave(even, odd)
                    key = affine_rows(code, KL, KU, page, channel, P, C, R, D, 1.0 / 1023.0)
                else:
                    key = affine_rows(code, KL, KU, page, channel, P, C, R, D, 1.0 / 255.0)
            if (chunk + 1) * C > P:
                raw = tl.load(K + flat, raw_row[:, None], 0)
                key = tl.where(packed_row[:, None], key, raw)

        logit = tl.dot(q, tl.trans(key), out_dtype=tl.float32) * SCALE
        logit = tl.where(row[None, :] < N, logit, -float("inf"))
        mx = tl.max(logit, 1)
        pre_round = tl.exp2((logit - mx[:, None]) * ES)
        weight_bf16 = pre_round.to(tl.bfloat16, fp_downcast_rounding="rtne")
        weights = weight_bf16.to(tl.float32)
        z = tl.sum(weights, 1)

        if REPAIR:
            value = tl.load(V + flat, (row < N)[:, None], 0)
        else:
            value = tl.full((C * R, D), 0, tl.bfloat16)
            if chunk * C < P:
                half = tl.arange(0, D // 2)
                nibbles = tl.load(VC + row[:, None] * (D // 2) + half[None, :],
                                  packed_row[:, None], 0)
                code = tl.interleave(nibbles & 15, nibbles >> 4)
                value = affine_rows(code, VL, VU, page, channel, P, C, R, D, 1.0 / 15.0)
            if (chunk + 1) * C > P:
                raw = tl.load(V + flat, raw_row[:, None], 0)
                value = tl.where(packed_row[:, None], value, raw)

        num = tl.dot(weight_bf16, value, out_dtype=tl.float32)
        tile = head * T + chunk
        tl.store(Num + tile[:, None] * D + channel[None, :], num, real_head[:, None])
        tl.store(MaxLogit + tile, mx, real_head)
        tl.store(Mass + tile, z, real_head)
        if GUARD:
            n_norm = tl.sqrt(tl.sum(num * num, 1) + 1.925929944387236e-34) * (1. + 0.00048828125)
            tl.store(NumNorm + tile, n_norm, real_head)
            aa, bb = page_guard(Geometry, q, page, weights, pre_round, G, C, R, SCALE,
                                REPAIR, OPERATOR)
            tl.store(BoundA + tile, aa, real_head)
            tl.store(BoundB + tile, bb, real_head)
            tl.store(Opened + chunk, 1 if REPAIR else 0)

    @triton.jit
    def read_tiles(Q, K, V, KC, KF, KL, KU, VC, VL, VU, Geometry, MaxLogit, Mass,
                   Num, NumNorm, BoundA, BoundB, Opened, Picks,
                   N: tl.constexpr, P: tl.constexpr, T: tl.constexpr, G: tl.constexpr,
                   R: tl.constexpr, C: tl.constexpr, D: tl.constexpr,
                   SCALE: tl.constexpr, ES: tl.constexpr, KEY_BITS: tl.constexpr,
                   GUARD: tl.constexpr, OPERATOR: tl.constexpr, REPAIR: tl.constexpr,
                   STEP: tl.constexpr):
        if REPAIR:
            chunk = tl.load(Picks + STEP)
            if (chunk >= 0) & (chunk < T):
                chunk_step(Q, K, V, KC, KF, KL, KU, VC, VL, VU, Geometry, MaxLogit, Mass,
                           Num, NumNorm, BoundA, BoundB, Opened, chunk, N, P, T, G, R, C, D, SCALE, ES,
                           KEY_BITS, GUARD, OPERATOR, REPAIR)
        else:
            chunk_step(Q, K, V, KC, KF, KL, KU, VC, VL, VU, Geometry, MaxLogit, Mass,
                       Num, NumNorm, BoundA, BoundB, Opened, tl.program_id(0), N, P, T, G, R, C, D,
                       SCALE, ES, KEY_BITS, GUARD, OPERATOR, REPAIR)

    @triton.jit
    def guard_reduction(aa, bb, zoom, z, n_norm,
                        AXIS: tl.constexpr, U: tl.constexpr, VS: tl.constexpr, TAU: tl.constexpr):
        a_invalid = aa == float("inf")
        b_invalid = bb == float("inf")
        ra = tl.sum(zoom * tl.where(a_invalid, 0., aa), AXIS)
        rb = tl.sum(zoom * tl.where(b_invalid, 0., bb), AXIS)
        size = tl.sum(zoom * z, AXIS)
        num_abs = (1. + 0.001953125) * tl.sum(zoom * n_norm, AXIS)
        normalizer = tl.where(size > 0., size, 1.)
        y_plus_tau = (1. + 0.0078125) * num_abs / normalizer + TAU
        if U == 0.:
            pressure = tl.full(size.shape, 0., tl.float32)
        elif VS < 8.271806125530277e-25:
            pressure = tl.full(size.shape, 1.0e30, tl.float32)
        else:
            bad = (tl.sum((a_invalid | b_invalid).to(tl.int32), AXIS) > 0) | (size <= 0.)
            a_up = ((1. + 0.001953125) * ra + 0.0009765625 * U * size
                    + 0.00390625 * num_abs + 6.462348535570529e-27)
            b_up = (1. + 0.001953125) * rb + 0.0009765625 * size + 2.524354896707238e-29
            measured = (a_up + y_plus_tau * b_up) / (VS * size)
            pressure = tl.where(bad, 1.0e30, measured * (1. + 0.00048828125))
        return pressure, size, y_plus_tau

    @triton.jit
    def rank_chunks(MaxLogit, Mass, NumNorm, BoundA, BoundB, Opened,
                     T: tl.constexpr, BT: tl.constexpr, P: tl.constexpr, C: tl.constexpr,
                     ES: tl.constexpr, U: tl.constexpr, VS: tl.constexpr, TAU: tl.constexpr,
                     FIXED: tl.constexpr,
                     PASS: tl.constexpr):
        head = tl.arange(0, 8)
        tile = tl.arange(0, BT)
        at = head[:, None] * T + tile[None, :]
        valid = (head[:, None] < 6) & (tile[None, :] < T)
        tile_mx = tl.load(MaxLogit + at, valid, 0.)
        tile_mx = tl.where(valid, tile_mx, -float("inf"))
        global_mx = tl.max(tile_mx, 1)
        delta = tl.where(valid, tile_mx - global_mx[:, None], -float("inf"))
        zoom = tl.exp2(delta * ES)
        tile_z = tl.load(Mass + at, valid, 0.)
        tiled_a = tl.load(BoundA + at, valid, 0.)
        tiled_b = tl.load(BoundB + at, valid, 0.)
        tile_norm = tl.load(NumNorm + at, valid, 0.)
        pressure, z, y_plus_tau = guard_reduction(tiled_a, tiled_b, zoom, tile_z, tile_norm, 1, U, VS, TAU)
        failing = (head < 6) & (~(pressure <= PASS))
        any_failure = tl.sum(failing.to(tl.int32), 0) > 0
        already_open = tl.load(Opened + tile, tile < T, 1)
        eligible = (tile * C < P) & (already_open == 0)
        z = tl.where(head < 6, z, 1.)
        if FIXED:
            rank = tl.max(tl.where(valid, zoom * tile_z / z[:, None], 0.), 0)
        else:
            size = tl.where(tiled_a == float("inf"), 1.0e30, tiled_a + y_plus_tau[:, None] * tiled_b)
            weighted = zoom * size / z[:, None]
            # An unsupported tile stays a candidate even if its proxy zoom has underflowed.
            weighted = tl.where(tiled_a == float("inf"), 1.0e30, weighted)
            rank = tl.max(tl.where(failing[:, None] & valid, weighted, 0.), 0)
        return rank, eligible, any_failure

    @triton.jit
    def select_chunk(MaxLogit, Mass, NumNorm, BoundA, BoundB, Opened, Picks,
                     T: tl.constexpr, BT: tl.constexpr, P: tl.constexpr, C: tl.constexpr,
                     ES: tl.constexpr, U: tl.constexpr, VS: tl.constexpr, TAU: tl.constexpr,
                     BUDGET: tl.constexpr, PASS: tl.constexpr):
        rank, eligible, fail = rank_chunks(MaxLogit, Mass, NumNorm, BoundA, BoundB, Opened,
                                           T, BT, P, C, ES, U, VS, TAU, True, PASS)
        tile = tl.arange(0, BT)
        for i in tl.static_range(BUDGET):
            best = tl.argmax(tl.where(eligible, rank, -1.), 0)
            chosen = tl.where(fail & (tl.sum(eligible.to(tl.int32), 0) > 0), best, -1)
            tl.store(Picks + i, chosen)
            eligible = eligible & (tile != best)

    @triton.jit
    def select_and_read(Q, K, V, KC, KF, KL, KU, VC, VL, VU, Geometry, MaxLogit, Mass,
                        Num, NumNorm, BoundA, BoundB, Opened, Picks,
                        N: tl.constexpr, P: tl.constexpr, T: tl.constexpr, BT: tl.constexpr,
                        G: tl.constexpr, R: tl.constexpr, C: tl.constexpr, D: tl.constexpr,
                        SCALE: tl.constexpr, ES: tl.constexpr, KEY_BITS: tl.constexpr,
                        U: tl.constexpr, VS: tl.constexpr, TAU: tl.constexpr,
                        OPERATOR: tl.constexpr, FIXED: tl.constexpr, STEP: tl.constexpr,
                        PASS: tl.constexpr):
        rank, eligible, fail = rank_chunks(MaxLogit, Mass, NumNorm, BoundA, BoundB, Opened,
                                           T, BT, P, C, ES, U, VS, TAU, FIXED, PASS)
        best = tl.argmax(tl.where(eligible, rank, -1.), 0)
        take = fail & (tl.sum(eligible.to(tl.int32), 0) > 0)
        tl.store(Picks + STEP, tl.where(take, best, -1))
        if take:
            chunk_step(Q, K, V, KC, KF, KL, KU, VC, VL, VU, Geometry, MaxLogit, Mass,
                       Num, NumNorm, BoundA, BoundB, Opened, best, N, P, T, G, R, C, D,
                       SCALE, ES, KEY_BITS, True, OPERATOR, True)

    @triton.jit
    def finish(MaxLogit, Mass, Num, NumNorm, BoundA, BoundB, Pressure, Out,
               T: tl.constexpr, BT: tl.constexpr, D: tl.constexpr, BD: tl.constexpr,
               ES: tl.constexpr, U: tl.constexpr, VS: tl.constexpr, TAU: tl.constexpr,
               GUARD: tl.constexpr):
        head = tl.program_id(0)
        tile = tl.arange(0, BT)
        channel = tl.program_id(1) * BD + tl.arange(0, BD)
        at = head * T + tile
        m = tl.load(MaxLogit + at, tile < T, -float("inf"))
        zoom = tl.exp2((m - tl.max(m, 0)) * ES)
        z = tl.load(Mass + at, tile < T, 0.)
        n = tl.load(Num + at[:, None] * D + channel[None, :], tile[:, None] < T, 0.)
        total_z = tl.sum(zoom * z, 0)
        total_n = tl.sum(zoom[:, None] * n, 0)
        y = (total_n / total_z).to(tl.bfloat16, fp_downcast_rounding="rtne")
        tl.store(Out + head * D + channel, y)
        if GUARD:
            if tl.program_id(1) == 0:
                a = tl.load(BoundA + at, tile < T, 0.)
                b = tl.load(BoundB + at, tile < T, 0.)
                n_norm = tl.load(NumNorm + at, tile < T, 0.)
                pressure, _, _ = guard_reduction(a, b, zoom, z, n_norm, 0, U, VS, TAU)
                tl.store(Pressure + head, pressure)

    return read_tiles, select_chunk, select_and_read, finish


def stat(samples):
    return {
        "p50": statistics.median(samples),
        "p95": sorted(samples)[math.ceil(len(samples) * .95) - 1],
        "samples": samples,
    }


def resident_run(a, args, torch, triton, kernels, raw_path):
    from torch.nn.functional import scaled_dot_product_attention

    device = torch.device("cuda")
    read, select, feedback, finish = kernels

    def resident(words):
        return torch.from_numpy(words.view(np.int16)).view(torch.bfloat16).to(device)

    def upload(operand):
        coarse = torch.from_numpy(operand.coarse).to(device)
        fine = torch.from_numpy(operand.fine).to(device) if operand.fine.size else coarse
        return coarse, fine, resident(operand.lower), resident(operand.upper)

    q, k, v = map(resident, (a.q, a.k, a.v))
    kc, kf, kl, ku = upload(a.packed_k)
    vc, _, vl, vu = upload(a.packed_v)
    geom = torch.from_numpy(a.metadata).to(device)
    f32 = dict(device=device, dtype=torch.float32)
    i32 = dict(device=device, dtype=torch.int32)
    head_tiles = (HEADS, a.tiles)
    mx, mass, n_norm, bound_a, bound_b = [torch.empty(head_tiles, **f32) for _ in range(5)]
    numerator = torch.empty((*head_tiles, WIDTH), **f32)
    opened = torch.empty(a.tiles, **i32)
    picks = torch.full((max(args.repairs, 1),), -1, **i32)
    pressure = torch.empty(HEADS, **f32)
    output = torch.empty((HEADS, WIDTH), device=device, dtype=torch.bfloat16)
    bt = triton.next_power_of_2(a.tiles)

    def read_stage(guard, operator, repair=False, step=0):
        read[(1 if repair else a.tiles,)](
            q, k, v, kc, kf, kl, ku, vc, vl, vu, geom, mx, mass, numerator, n_norm, bound_a, bound_b,
            opened, picks, a.rows, a.pages, a.tiles, a.total_pages, PAGE, args.pages_per_tile,
            WIDTH, SCALE, LOG2_E, a.bits, guard, operator, repair, step, num_warps=args.warps,
            num_stages=args.stages, enable_fp_fusion=False,
        )

    def freeze_order():
        select[(1,)](
            mx, mass, n_norm, bound_a, bound_b, opened, picks, a.tiles, bt, a.pages,
            args.pages_per_tile, LOG2_E, a.uscale, a.vscale, a.tol, args.repairs,
            float(lower32(TARGET)), num_warps=args.warps, enable_fp_fusion=False,
        )

    def feedback_stage(operator, fixed, step):
        feedback[(1,)](
            q, k, v, kc, kf, kl, ku, vc, vl, vu, geom, mx, mass, numerator, n_norm, bound_a,
            bound_b, opened, picks, a.rows, a.pages, a.tiles, bt, a.total_pages, PAGE,
            args.pages_per_tile, WIDTH, SCALE, LOG2_E, a.bits, a.uscale, a.vscale, a.tol,
            operator, fixed, step, float(lower32(TARGET)), num_warps=args.warps,
            num_stages=args.stages, enable_fp_fusion=False,
        )

    def finish_stage(guard):
        finish[(HEADS, WIDTH // 8)](
            mx, mass, numerator, n_norm, bound_a, bound_b, pressure, output,
            a.tiles, bt, WIDTH, 8, LOG2_E, a.uscale, a.vscale, a.tol, guard,
            num_warps=4, enable_fp_fusion=False,
        )

    def run_candidate(guard=False, operator=True, repair=False, fixed=False):
        read_stage(guard, operator)
        if repair:
            if fixed and args.repairs > 1:
                freeze_order()
                for step in range(args.repairs):
                    read_stage(guard, operator, repair=True, step=step)
            else:
                for step in range(args.repairs):
                    feedback_stage(operator, fixed, step)
        finish_stage(guard)
        return output

    def flash():
        query = q[None, :, None, :]
        dense_k, dense_v = (x[None, None, :, :] for x in (k, v))
        return scaled_dot_product_attention(query, dense_k, dense_v, dropout_p=0.,
                                            is_causal=False, enable_gqa=True)

    arms = {
        "flash": (flash, False, False),
        "proxy": (run_candidate, False, False),
        "guard_row": (lambda: run_candidate(True, False), True, False),
        "guard_operator": (lambda: run_candidate(True), True, False),
        "adaptive_row": (lambda: run_candidate(True, False, True), True, True),
        "fixed_mass_row": (lambda: run_candidate(True, False, True, True), True, True),
        "adaptive_operator": (lambda: run_candidate(True, repair=True), True, True),
        "fixed_mass": (lambda: run_candidate(True, repair=True, fixed=True), True, True),
    }

    def observed(name):
        call, guarded, repaired = arms[name]
        out = call()
        y = widen(out.reshape(HEADS, WIDTH).view(torch.int16).cpu().numpy().view(np.uint16))
        pressure_copy = pressure.cpu().numpy().copy() if guarded else None
        selected = picks[:args.repairs].cpu().numpy().tolist() if repaired else []
        if not np.isfinite(y).all() or (guarded and not np.isfinite(pressure_copy).all()):
            raise ArithmeticError(f"non-finite resident output for {a.path.name} {name}")
        return y, pressure_copy, selected

    audited = {name: observed(name) for name in arms}
    validation = write_arm_audits(a, audited, raw_path)
    samples = {name: [] for name in arms}
    wall = {name: [] for name in arms}
    start, stop = (torch.cuda.Event(enable_timing=True) for _ in range(2))
    order = list(arms)
    for rep in range(-args.warmup, args.repeats):
        cycle = order[rep % len(order):] + order[:rep % len(order)]
        if (rep // len(order)) % 2:
            cycle.reverse()
        for name in cycle:
            torch.cuda.synchronize()
            t0 = perf_counter_ns()
            start.record()
            out = arms[name][0]()
            stop.record()
            stop.synchronize()
            t1 = perf_counter_ns()
            if rep >= 0:
                samples[name].append(start.elapsed_time(stop))
                wall[name].append((t1 - t0) * 1.0e-6)
            del out
    for name, (y0, pressure0, pick0) in audited.items():
        y1, pressure1, pick1 = observed(name)
        if not np.array_equal(y0, y1) or not np.array_equal(pressure0, pressure1) or pick0 != pick1:
            raise ArithmeticError(f"resident reader changed across timing for {a.path.name} {name}")

    def paired(rows, comparator):
        return {name: stat([x / y for x, y in zip(values, rows[comparator])])
                for name, values in rows.items() if name != comparator}

    return {
        "validation": validation,
        "event_ms": {name: stat(values) for name, values in samples.items()},
        "synchronized_wall_ms": {name: stat(values) for name, values in wall.items()},
        "paired_event_ratio_to_flash": paired(samples, "flash"),
        "paired_wall_ratio_to_flash": paired(wall, "flash"),
        "paired_event_ratio_to_fixed_mass": paired(samples, "fixed_mass"),
        "paired_wall_ratio_to_fixed_mass": paired(wall, "fixed_mass"),
        "audit_outputs_bitwise_reproduced_after_timing": True,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeats", type=int, default=48)
    parser.add_argument("--warmup", type=int, default=12)
    parser.add_argument("--warps", choices=(4, 8), default=4, type=int)
    parser.add_argument("--pages-per-tile", choices=(2, 4, 8), default=4, type=int)
    parser.add_argument("--stages", choices=(1, 2, 3), default=1, type=int)
    parser.add_argument("--key-bits", choices=(8, 10), default=10, type=int)
    parser.add_argument("--repairs", choices=(0, 1, 2), default=1, type=int)
    parser.add_argument("--raw-dir", type=Path)
    parser.add_argument("--reference-only", action="store_true")
    args = parser.parse_args()
    if args.repeats < 1 or args.warmup < 1:
        parser.error("repeats and warmup must be positive")
    paths = sorted(args.inputs.glob("*.npz")) if args.inputs.is_dir() else [args.inputs]
    if not paths:
        parser.error("no input .npz files")
    if args.raw_dir:
        args.raw_dir.mkdir(parents=True, exist_ok=True)

    result = {
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "independent_interval_module_sha256": sha256(
            Path(__file__).with_name("kv_cert_intervals.py").read_bytes()
        ).hexdigest(),
        "rows": [],
        "repeats": args.repeats,
        "warmup": args.warmup,
        "key_bits": args.key_bits,
        "value_bits": 4,
        "num_warps": args.warps,
        "num_stages": args.stages,
        "max_exact_tile_repairs": args.repairs,
        "per_head_normalized_l2_target": TARGET,
        "prototype_certification": "conditional on BF16 tensor-core accumulation accuracy",
        "independent_audit": "exact integer BF16 dense logits and directed binary64 error bound",
        "kernel_scope": "resident packed proxy, exact causal suffix and selected mixed-output updates",
        "dense_fallback": "outside the measured and implemented path",
        "baseline": "native grouped-query FlashAttention with the same visible BF16 prefix",
        "fixed_selector": "initial maximum across heads of normalized proxy mass, frozen before repair",
        "feedback_launches": "one combined selection and exact chunk kernel per adaptive stage",
        "empirical_score_allowance_relative_to_query_times_key_norm_over_sqrt_width": SCORE_REL,
        "approximate_exponential_relative_allowance": WEIGHT_REL,
        "combine_mass_relative_allowance": MASS_REL,
        "bf16_return_relative_allowance": OUTPUT_REL,
    }

    def raw_path(path):
        return args.raw_dir / (path.stem + ".raw.npz") if args.raw_dir else None

    if args.reference_only:
        result["kernel_scope"] = "CPU float32 diagnostic model plus independent directed dense audit"
        for path in paths:
            a = Capture(path, args.pages_per_tile, args.key_bits)
            analysis = cpu_run(a, args.repairs, raw_path(path))
            result["rows"].append({**a.ledger(), **analysis})
            print(path.name, {arm: round(max(x["prototype_pressure"]), 6)
                              for arm, x in analysis["validation"].items()}, flush=True)
    else:
        global tl
        import torch
        import triton
        import triton.language as tl
        from torch.nn.attention import SDPBackend, sdpa_kernel

        if not torch.cuda.is_available():
            parser.error("CUDA is unavailable")
        result.update(torch=torch.__version__, cuda=torch.version.cuda, triton=triton.__version__,
                      device=torch.cuda.get_device_name(), capability=torch.cuda.get_device_capability())
        kernels = make_kernels(triton, tl)
        with torch.inference_mode(), sdpa_kernel(SDPBackend.FLASH_ATTENTION):
            for path in paths:
                a = Capture(path, args.pages_per_tile, args.key_bits)
                analysis = resident_run(a, args, torch, triton, kernels, raw_path(path))
                result["rows"].append({**a.ledger(), **analysis})
                print(path.name, {arm: round(x["p50"], 6) for arm, x in analysis["event_ms"].items()},
                      flush=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
