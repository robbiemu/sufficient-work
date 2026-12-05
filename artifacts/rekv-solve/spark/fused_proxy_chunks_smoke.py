#!/usr/bin/env python3
"""Paired resident Spark timing of a packed affine KV proxy stage.

Inputs: a prepared capture .npz or directory of them. q is (6,128), k and v
are (rows,128), all BF16 words in uint16 arrays. The final row is the current
causal row. "sealed" records the exact-tail boundary before rounding down to
whole 32-row pages.

Run: python -B fused_proxy_chunks_smoke.py INPUTS OUTPUT.json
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

HEADS = 6
WIDTH = 128
PAGE = 32
SCALE = 1.0 / math.sqrt(WIDTH)
LOG2_E = math.log2(math.e)


class Packed(NamedTuple):
    codes: np.ndarray
    lower: np.ndarray
    upper: np.ndarray


def widen(words):
    return (words.astype(np.uint32) << 16).view(np.float32).astype(np.float64)


def bf16_words(values):
    return (values.astype(np.float32).view(np.uint32) >> 16).astype(np.uint16)


def encode(pages, bits):
    lo = pages.min(axis=1)
    hi = pages.max(axis=1)
    step = (hi - lo) / (2**bits - 1)
    codes = np.rint((pages - lo[:, None, :])
                    / np.where(step == 0, 1.0, step)[:, None, :])
    if np.any((codes < 0) | (codes >= 2**bits)):
        raise ArithmeticError("codec produced an invalid code")
    codes = codes.astype(np.uint8)
    if bits == 4:
        codes = codes[..., ::2] | (codes[..., 1::2] << 4)
    return Packed(codes, bf16_words(lo), bf16_words(hi))


class Capture:
    def __init__(self, path, pages_per_tile, save_page_stats):
        self.path = path
        with np.load(path, allow_pickle=False) as data:
            self.q, self.k, self.v = [
                np.ascontiguousarray(data[key]) for key in ("q", "k", "v")
            ]
            self.sealed = int(data["sealed"].item())
        self.rows = len(self.k)
        if not (
            PAGE <= self.sealed < self.rows <= 65_536
            and self.q.shape == (HEADS, WIDTH)
            and self.k.shape == self.v.shape == (self.rows, WIDTH)
            and all(a.dtype == np.uint16 for a in (self.q, self.k, self.v))
        ):
            raise ValueError(f"{path}: wrong BF16 operand shapes or sealed length")
        self.q64, self.k64, self.v64 = map(widen, (self.q, self.k, self.v))
        if any(not np.all(np.isfinite(a) & (np.abs(a) <= 2**16))
               for a in (self.q64, self.k64, self.v64)):
            raise ValueError(f"{path}: operand outside the finite ABS <= 2**16 domain")
        self.end = self.sealed // PAGE * PAGE
        self.pages = self.end // PAGE
        self.pages_per_tile = pages_per_tile
        self.tile_rows = pages_per_tile * PAGE
        self.tiles = (self.rows + self.tile_rows - 1) // self.tile_rows
        self.save_page_stats = save_page_stats
        self.packed_k = encode(self.k64[:self.end].reshape(-1, PAGE, WIDTH), 8)
        self.packed_v = encode(self.v64[:self.end].reshape(-1, PAGE, WIDTH), 4)

    def ledger(self):
        return {
            "file": self.path.name,
            "input_sha256": sha256(self.path.read_bytes()).hexdigest(),
            "rows": self.rows,
            "sealed_input_rows": self.sealed,
            "packed_pages": self.pages,
            "raw_suffix_rows": self.rows - self.end,
            "dense_kv_bytes": self.k.nbytes + self.v.nbytes,
            "packed_k_payload_bytes": self.packed_k.codes.nbytes,
            "packed_v_payload_bytes": self.packed_v.codes.nbytes,
            "packed_extrema_bytes": sum(
                p.lower.nbytes + p.upper.nbytes for p in (self.packed_k, self.packed_v)
            ),
            "raw_suffix_bytes": (self.rows - self.end) * WIDTH * 4,
            "pages_per_tile": self.pages_per_tile,
            "tiles": self.tiles,
            "partial_output_bytes": HEADS * self.tiles * (WIDTH + 2) * 4,
            "page_stats_output_bytes": HEADS * self.pages * 2 * 4 if self.save_page_stats else 0,
            "final_output_bytes": HEADS * WIDTH * 4,
        }


def read_affine(packed, suffix, level_count):
    """Read the actual tape independently in binary64 and bound |lo| + |term|."""
    codes = packed.codes
    if level_count == 15:
        codes = np.stack((codes % 16, codes // 16), axis=-1).reshape(-1, PAGE, WIDTH)
    lo = widen(packed.lower)[:, None, :]
    hi = widen(packed.upper)[:, None, :]
    # Divide after integer-code multiplication, separately from the encoder.
    term = (hi - lo) * codes.astype(np.float64) / level_count
    decoded = np.concatenate(((lo + term).reshape(-1, WIDTH), suffix), axis=0)
    affine_abs = np.concatenate(((np.abs(lo) + np.abs(term)).reshape(-1, WIDTH),
                                 np.abs(suffix)), axis=0)
    return decoded, affine_abs


def normalize(scores, values):
    weights = np.exp(scores - scores.max(axis=1, keepdims=True))
    return (weights @ values) / weights.sum(axis=1, keepdims=True)


def model(a):
    kp, ak = read_affine(a.packed_k, a.k64[a.end:], 255)
    vp, av = read_affine(a.packed_v, a.v64[a.end:], 15)
    scores = (a.q64 @ kp.T) * SCALE

    # Use the FP32 SIMT envelope as an empirical check threshold for
    # the grouped TF32x3 kernel. This variant does not prove a Tensor
    # Core accumulation or exp2 error model.
    score_bound = ((np.abs(a.q64) @ ak.T) * (SCALE * 2**-15)) + 2**-80

    rest = a.tiles * a.tile_rows - a.rows
    tile_scores = np.pad(scores, ((0, 0), (0, rest)), constant_values=-np.inf)
    tile_scores = tile_scores.reshape(HEADS, a.tiles, a.tile_rows)
    maxima = tile_scores.max(axis=-1)
    weights = np.exp(tile_scores - maxima[:, :, None])
    masses = weights.sum(axis=-1)
    values = np.pad(vp, ((0, rest), (0, 0))).reshape(a.tiles, a.tile_rows, WIDTH)
    abs_values = np.pad(av, ((0, rest), (0, 0))).reshape(a.tiles, a.tile_rows, WIDTH)
    nums = np.einsum("hpr,prd->hpd", weights, values)
    abs_nums = np.einsum("hpr,prd->hpd", weights, abs_values)
    proxy = normalize(scores, vp)
    dense = normalize((a.q64 @ a.k64.T) * SCALE, a.v64)
    page_weights = weights.reshape(HEADS, -1, PAGE)[:, :a.pages]
    stats = (page_weights.sum(axis=-1), (page_weights ** 2).sum(axis=-1))
    return scores, score_bound, maxima, masses, nums, abs_nums, stats, proxy, dense


def max_abs(a):
    return float(np.max(np.abs(a)))


def normalized_error(candidate, reference, a):
    vscale = float(np.linalg.norm(a.v64, axis=1).max())
    error = np.linalg.norm(candidate - reference, axis=1).max()
    return float(error / vscale) if vscale else float(error)


def validation(a, reference, diagnostic, combined, flash):
    scores, score_bound, maxima, masses, nums, abs_nums, stats, proxy, dense = reference
    got_scores, got_maxima, got_masses, got_nums, *got_stats = diagnostic
    if not all(np.isfinite(x).all() for x in (*diagnostic, combined, flash)):
        raise ArithmeticError(f"{a.path}: non-finite GPU proxy or Flash result")

    score_error = np.abs(got_scores - scores)
    score_ratio = float(np.max(score_error / score_bound))
    if score_ratio > 1:
        raise ArithmeticError(f"{a.path}: observed score error exceeds check threshold ({score_ratio})")

    rest = a.tiles * a.tile_rows - a.rows
    page_eps = np.pad(score_bound, ((0, 0), (0, rest))).reshape(HEADS, a.tiles, a.tile_rows)
    page_eps = page_eps.max(axis=-1)
    # Approximate exp2, partial sums and final divide are empirical checks.
    check_rel = np.expm1(np.minimum(600.0, 2.0 * page_eps)) + 2**-15
    max_error = np.abs(got_maxima - maxima)
    mass_error = np.abs(got_masses - masses)
    num_error = np.abs(got_nums - nums)
    if (
        (max_error > page_eps).any()
        or (mass_error > masses * check_rel + 2**-60).any()
        or (num_error > abs_nums * check_rel[:, :, None] + 2**-60).any()
    ):
        raise ArithmeticError(f"{a.path}: proxy tile partial differs from binary64 model")
    stats_audit = {}
    if a.save_page_stats:
        names = ("sealed_page_mass", "sealed_page_weight_square")
        page_error = np.repeat(page_eps, a.pages_per_tile, axis=1)[:, :a.pages]
        for i, (name, computed, expected) in enumerate(zip(names, got_stats, stats)):
            diff = np.abs(computed - expected)
            rel = np.expm1(np.minimum(600.0, 2.0 * (1 + i) * page_error)) + 2**-15
            if (diff > expected * rel + 2**-60).any():
                raise ArithmeticError(f"{a.path}: {name} differs from binary64 model")
            stats_audit[name + "_max_abs_error"] = max_abs(diff)
    combined_error = normalized_error(combined, proxy, a)
    if combined_error > 2**-13 + 2.0 * max_abs(score_bound):
        raise ArithmeticError(f"{a.path}: combined proxy differs from binary64 model")
    return {
        **stats_audit,
        "score_max_abs_error": max_abs(score_error),
        "score_max_abs_check_threshold": max_abs(score_bound),
        "score_max_error_over_check_threshold": score_ratio,
        "tile_max_logit_abs_error": max_abs(max_error),
        "tile_mass_max_abs_error": max_abs(mass_error),
        "tile_signed_num_max_abs_error": max_abs(num_error),
        "combined_proxy_max_abs_error": max_abs(combined - proxy),
        "combined_proxy_normalized_l2_error": combined_error,
        "proxy_model_vs_dense_normalized_l2_error": normalized_error(proxy, dense, a),
        "flash_vs_dense_normalized_l2_error": normalized_error(flash, dense, a),
    }


def stat(samples):
    n = len(samples)
    return {
        "p50": statistics.median(samples),
        "p95": sorted(samples)[math.ceil(n * 0.95) - 1],
        "samples": samples,
    }


def make_kernels(triton, tl):
    # Importing Triton is unnecessary for a CPU-only reference run. JIT
    # functions resolve tl through the module namespace on the CUDA path.
    @triton.jit
    def affine_rows(
        Code, Low, High, page, channel,
        P: tl.constexpr, C: tl.constexpr, R: tl.constexpr, D: tl.constexpr,
        INVERSE_LEVELS: tl.constexpr,
    ):
        base = page[:, None] * D + channel[None, :]
        lo = tl.load(Low + base, (page < P)[:, None], 0).to(tl.float32)
        hi = tl.load(High + base, (page < P)[:, None], 0).to(tl.float32)
        step = (hi - lo) * INVERSE_LEVELS
        row_lo = tl.broadcast_to(lo[:, None, :], (C, R, D)).reshape((C * R, D))
        row_step = tl.broadcast_to(step[:, None, :], (C, R, D)).reshape((C * R, D))
        return tl.fma(Code.to(tl.float32), row_step, row_lo)

    @triton.jit
    def page_partial(
        Q, K, V, KC, KL, KU, VC, VL, VU, MaxLogit, Mass, Numerator, Scores,
        PageMass, PageWeightSquare,
        N: tl.constexpr, P: tl.constexpr, T: tl.constexpr, R: tl.constexpr,
        C: tl.constexpr, D: tl.constexpr, SCORE_SCALE: tl.constexpr,
        EXP_SCALE: tl.constexpr, SAVE_SCORES: tl.constexpr, SAVE_PAGE_STATS: tl.constexpr,
    ):
        chunk = tl.program_id(0)
        head = tl.arange(0, 16)
        real_head = head < 6
        page = chunk * C + tl.arange(0, C)
        row = chunk * (C * R) + tl.arange(0, C * R)
        channel = tl.arange(0, D)
        flat = row[:, None] * D + channel[None, :]
        packed_row = row < P * R
        raw_row = (~packed_row) & (row < N)
        q = tl.load(Q + head[:, None] * D + channel[None, :],
                    real_head[:, None], 0).to(tl.float32)

        key = tl.full((C * R, D), 0, tl.float32)
        if chunk * C < P:
            key_code = tl.load(KC + flat, packed_row[:, None], 0)
            key = affine_rows(key_code, KL, KU, page, channel, P, C, R, D, 1.0 / 255.0)
        if (chunk + 1) * C > P:
            raw_key = tl.load(K + flat, raw_row[:, None], 0).to(tl.float32)
            key = tl.where(packed_row[:, None], key, raw_key)

        logit = tl.dot(q, tl.trans(key), input_precision="tf32x3") * SCORE_SCALE
        logit = tl.where(row[None, :] < N, logit, -float("inf"))
        mx = tl.max(logit, 1)
        weights = tl.exp2((logit - mx[:, None]) * EXP_SCALE)
        z = tl.sum(weights, 1)
        if SAVE_PAGE_STATS:
            page_weights = tl.reshape(weights, (16, C, R))
            pm = tl.sum(page_weights, 2)
            pw2 = tl.sum(page_weights * page_weights, 2)
            at = head[:, None] * P + page[None, :]
            mask = real_head[:, None] & (page[None, :] < P)
            tl.store(PageMass + at, pm, mask)
            tl.store(PageWeightSquare + at, pw2, mask)

        value = tl.full((C * R, D), 0, tl.float32)
        if chunk * C < P:
            half = tl.arange(0, D // 2)
            nibbles = tl.load(VC + row[:, None] * (D // 2) + half[None, :],
                              packed_row[:, None], 0)
            value_code = tl.interleave(nibbles & 15, nibbles >> 4)
            value = affine_rows(value_code, VL, VU, page, channel, P, C, R, D, 1.0 / 15.0)
        if (chunk + 1) * C > P:
            raw_value = tl.load(V + flat, raw_row[:, None], 0).to(tl.float32)
            value = tl.where(packed_row[:, None], value, raw_value)

        num = tl.dot(weights, value, input_precision="tf32x3")
        tile = head * T + chunk
        tl.store(Numerator + tile[:, None] * D + channel[None, :], num, real_head[:, None])
        tl.store(MaxLogit + tile, mx, real_head)
        tl.store(Mass + tile, z, real_head)
        if SAVE_SCORES:
            tl.store(Scores + head[:, None] * N + row[None, :], logit,
                     real_head[:, None] & (row[None, :] < N))

    @triton.jit
    def combine_partial(
        MaxLogit, Mass, Numerator, Out,
        T: tl.constexpr, BT: tl.constexpr, D: tl.constexpr,
        BD: tl.constexpr, EXP_SCALE: tl.constexpr,
    ):
        head = tl.program_id(0)
        page = tl.arange(0, BT)
        channel = tl.program_id(1) * BD + tl.arange(0, BD)
        tile_logit = tl.load(MaxLogit + head * T + page, page < T, -float("inf"))
        mx = tl.max(tile_logit, 0)
        zoom = tl.exp2((tile_logit - mx) * EXP_SCALE)
        tile_z = tl.load(Mass + head * T + page, page < T, 0.0)
        tile_num = tl.load(
            Numerator + (head * T + page[:, None]) * D + channel[None, :],
            page[:, None] < T, 0.0,
        )
        total_z = tl.sum(zoom * tile_z, 0)
        total_num = tl.sum(zoom[:, None] * tile_num, 0)
        tl.store(Out + head * D + channel, total_num / total_z)

    return page_partial, combine_partial


def resident_run(a, reference, args, torch, triton, kernels):
    from torch.nn.functional import scaled_dot_product_attention
    device = torch.device("cuda")
    page_kernel, combine_kernel = kernels

    def resident(words):
        return torch.from_numpy(words.view(np.int16)).view(torch.bfloat16).to(device)

    def upload(packed):
        return (torch.from_numpy(packed.codes).to(device),
                resident(packed.lower), resident(packed.upper))

    q, k, v = map(resident, (a.q, a.k, a.v))
    kc, kl, ku = upload(a.packed_k)
    vc, vl, vu = upload(a.packed_v)
    tiles = (HEADS, a.tiles)
    f32 = dict(device=device, dtype=torch.float32)
    mx, mass = (torch.empty(tiles, **f32) for _ in range(2))
    num = torch.empty((*tiles, WIDTH), **f32)
    out = torch.empty((HEADS, WIDTH), **f32)
    diagnostic = torch.empty((HEADS, a.rows), **f32)
    page_stats = [torch.empty((HEADS, a.pages), **f32) for _ in range(2)] if a.save_page_stats else []
    stats_ptrs = page_stats or [mx, mx]
    query = q[None, :, None, :]
    dense_k, dense_v = (x[None, None, :, :] for x in (k, v))

    def partial(save_scores=False):
        page_kernel[(a.tiles,)](
            q, k, v, kc, kl, ku, vc, vl, vu, mx, mass, num,
            diagnostic if save_scores else mx, *stats_ptrs,
            a.rows, a.pages, a.tiles, PAGE, a.pages_per_tile, WIDTH,
            SCALE, LOG2_E, save_scores, a.save_page_stats,
            num_warps=args.warps, num_stages=args.stages, enable_fp_fusion=False,
        )

    def combine():
        combine_kernel[(HEADS, WIDTH // 8)](
            mx, mass, num, out, a.tiles, triton.next_power_of_2(a.tiles),
            WIDTH, 8, LOG2_E, num_warps=4, enable_fp_fusion=False,
        )

    def fused():
        partial()
        combine()

    def flash():
        # The last query's visible prefix, including its current row, is
        # already sliced in the input. No upper-left causal mask is needed.
        return scaled_dot_product_attention(query, dense_k, dense_v, dropout_p=0.0,
                                            is_causal=False, enable_gqa=True)

    def host(x):
        return x.to(torch.float64).cpu().numpy()

    partial(True)
    combine()
    audit = validation(a, reference, [host(t) for t in (diagnostic, mx, mass, num, *page_stats)],
                       host(out), host(flash().reshape(HEADS, WIDTH)))
    arms = {"flash": flash, "proxy_partial": partial, "proxy_combined": fused}
    samples = {name: [] for name in arms}
    wall = {name: [] for name in arms}
    start, stop = (torch.cuda.Event(enable_timing=True) for _ in range(2))
    orders = [
        ("flash", "proxy_partial", "proxy_combined"),
        ("proxy_combined", "proxy_partial", "flash"),
        ("proxy_partial", "proxy_combined", "flash"),
        ("flash", "proxy_combined", "proxy_partial"),
        ("proxy_combined", "flash", "proxy_partial"),
        ("proxy_partial", "flash", "proxy_combined"),
    ]
    for rep in range(-args.warmup, args.repeats):
        for name in orders[rep % len(orders)]:
            torch.cuda.synchronize()
            t0 = perf_counter_ns()
            start.record()
            result = arms[name]()
            stop.record()
            stop.synchronize()
            t1 = perf_counter_ns()
            if rep >= 0:
                samples[name].append(start.elapsed_time(stop))
                wall[name].append((t1 - t0) * 1e-6)
            del result

    def ratios(rows):
        return {name: stat([p / f for p, f in zip(values, rows["flash"])])
                for name, values in rows.items() if name != "flash"}

    return {
        "validation": audit,
        "event_ms": {name: stat(values) for name, values in samples.items()},
        "synchronized_wall_ms": {name: stat(values) for name, values in wall.items()},
        "paired_event_ratio_to_flash": ratios(samples),
        "paired_wall_ratio_to_flash": ratios(wall),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeats", type=int, default=32)
    parser.add_argument("--warmup", type=int, default=6)
    parser.add_argument("--warps", choices=(4, 8), default=4, type=int)
    parser.add_argument("--pages-per-tile", choices=(2, 4, 8), default=2, type=int)
    parser.add_argument("--stages", choices=(1, 2, 3), default=1, type=int)
    parser.add_argument("--omit-page-stats", action="store_true")
    parser.add_argument("--reference-only", action="store_true")
    args = parser.parse_args()
    if args.repeats <= 0 or args.warmup < 1:
        parser.error("repeats and warmup must be positive")
    paths = sorted(args.inputs.glob("*.npz")) if args.inputs.is_dir() else [args.inputs]
    if not paths:
        parser.error("no .npz inputs")

    result = {
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "repeats": args.repeats,
        "warmup": args.warmup,
        "proxy_num_warps": args.warps,
        "proxy_num_stages": args.stages,
        "rows": [],
    }
    if args.reference_only:
        for path in paths:
            a = Capture(path, args.pages_per_tile, not args.omit_page_stats)
            reference = model(a)
            result["rows"].append({
                **a.ledger(),
                "proxy_model_vs_dense_normalized_l2_error":
                    normalized_error(reference[-2], reference[-1], a),
            })
    else:
        import torch
        import triton
        import triton.language as tl
        from torch.nn.attention import SDPBackend, sdpa_kernel

        if not torch.cuda.is_available():
            parser.error("CUDA unavailable")
        result.update(
            torch=torch.__version__, cuda=torch.version.cuda, triton=triton.__version__,
            device=torch.cuda.get_device_name(), capability=torch.cuda.get_device_capability(),
            flash_backend="torch SDPA FLASH_ATTENTION, resident native GQA",
            proxy_backend="grouped TF32x3 Tensor Core chunk partials",
            sealed_page_stats="chunk-scaled sum(w) and sum(w^2)" if not args.omit_page_stats else None,
            kernel_scope="packed proxy and exact suffix with score/mass/numerator only; "
                         "encoding, append, guard and exact page restore excluded",
            timing="rotated same-capture resident arms; CUDA event and synchronized wall",
        )
        kernels = make_kernels(triton, tl)
        with torch.inference_mode(), sdpa_kernel(SDPBackend.FLASH_ATTENTION):
            for path in paths:
                a = Capture(path, args.pages_per_tile, not args.omit_page_stats)
                receipt = resident_run(a, model(a), args, torch, triton, kernels)
                result["rows"].append({**a.ledger(), **receipt})
                print(path.name, {k: round(v["p50"], 5)
                                  for k, v in receipt["event_ms"].items()}, flush=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
