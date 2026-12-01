#!/usr/bin/env python3
"""Metal value-page application with one inverse E8 rotation per head."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import importlib.metadata
import json
from pathlib import Path
import platform
from time import perf_counter_ns, process_time

import mlx.core as mx
import numpy as np

from kv_cert_intervals import distance_upper, down, norm_bounds, positive_sum_bounds, scores, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_e8_neighborhood import refit_scale
from kv_e8_short import HADAMARD_SIGNS, ShortCodec, shell_tables
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer
from probe_kv_page_value_streaming import read_choices
from replay_kv_coded_value_scan import NUMERIC_BUDGET, VALUE_BUDGET
from replay_kv_decoder_certificates import independent_dense, shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_page_value_residuals import HEADER_BYTES, PAGE, box_radius, estimate, page_contributions, seal
from replay_kv_refined_key_scan import TARGET, Values, weight_certificate
from summarize_kv_certificate_rows import describe


ARTIFACTS = Path(__file__).resolve().parents[1] / "artifacts"
HEADS, WIDTH, PACKED_WORDS = 6, 128, 33
MODES = ("mlx_bf16", "tile_bf16", "tile_e8_row_inverse", "tile_e8_deferred_inverse")
WEIGHTED_MODES = ("weights_bf16", "weights_e8_deferred_inverse",
                  "weights_f32_bf16", "weights_f32_e8_deferred_inverse")
CENTERED_MODES = ("weights_f16_absolute_e8_deferred_inverse",
                  "weights_bf16_absolute_e8_deferred_inverse",
                  "weights_f16_centered_e8_deferred_inverse",
                  "weights_bf16_centered_e8_deferred_inverse")
SCALAR_MODES = ("tile_bf16_scalar_loads", "tile_e8_scalar_loads_deferred_inverse")

HEADER = """
    inline float4 bf16(ushort4 u) { return as_type<float4>(uint4(u) << 16); }
    inline float4 grouped_hadamard(float4 value, ushort lane) {
        float4 xy = float4(value.x + value.y, value.x - value.y,
                           value.z + value.w, value.z - value.w);
        float4 out = float4(xy.x + xy.z, xy.y + xy.w, xy.x - xy.z, xy.y - xy.w);
        for (ushort step = 1; step < 32; step <<= 1) {
            const float4 other = simd_shuffle_xor(out, step);
            out = (lane & step) ? other - out : out + other;
        }
        return out;
    }
"""


def kernels():
    inputs = ["q", "k", "dense_v", "raw", "packed", "kinds", "offsets", "table", "signs", "lengths", "weights"]
    partial = mx.fast.metal_kernel(
        name="kv_e8_rotate_partials", input_names=inputs, output_names=["parts"], header=HEADER,
        source="""
        const uint page = threadgroup_position_in_grid.x;
        const uint sample = threadgroup_position_in_grid.y;
        const uint tid = thread_index_in_threadgroup;
        const uint head = simdgroup_index_in_threadgroup;
        const ushort lane = thread_index_in_simdgroup;
        const uint length = lengths[sample];
        const uint first = 128 * page;
        const uint rows = first < length ? min(128u, length - first) : 0u;
        const uint slot = sample * Pages + page;
        const uchar kind = Packed ? kinds[slot] : 0;
        const uint row_start = Packed ? offsets[slot] : sample * Stride + first;
        const uint k_start = (sample * Stride + first) * 128;
        const uint q_at = (sample * 6 + head) * 128 + 4 * lane;
        const float4 query = bf16(*reinterpret_cast<const device ushort4*>(q + q_at));
        const float4 diag = float4(*reinterpret_cast<const device char4*>(signs + 4 * lane)) / 16.f;
        threadgroup ushort4 keys4[Tile * 32];
        threadgroup short4 values4[Tile * 32];
        threadgroup ushort* keys = reinterpret_cast<threadgroup ushort*>(keys4);
        threadgroup short* values = reinterpret_cast<threadgroup short*>(values4);
        threadgroup float scales[Tile];
        float peak = WeightsReady ? 0.f : -INFINITY;
        float total = 0.f;
        float4 numerator(0.f);

        for (uint base = 0; base < rows; base += Tile) {
            const uint count = min(uint(Tile), rows - base);
            if (!WeightsReady) {
                if (VectorStaging) {
                    const device ushort4* key_vectors = reinterpret_cast<const device ushort4*>(
                        k + k_start + base * 128);
                    for (uint i = tid; i < count * 32; i += 192) keys4[i] = key_vectors[i];
                } else {
                    for (uint i = tid; i < count * 128; i += 192) keys[i] = k[k_start + base * 128 + i];
                }
            }
            if (kind == 0) {
                const device ushort* src = (Packed ? raw : dense_v) + (row_start + base) * 128;
                if (VectorStaging) {
                    const device ushort4* vectors = reinterpret_cast<const device ushort4*>(src);
                    for (uint i = tid; i < count * 32; i += 192) values4[i] = as_type<short4>(vectors[i]);
                } else {
                    for (uint i = tid; i < count * 128; i += 192) values[i] = as_type<short>(src[i]);
                }
            } else if (kind == 1) {
                for (uint i = tid; i < count * 16; i += 192) {
                    const uint word = (row_start + base + i / 16) * 33 + 1 + 2 * (i % 16);
                    const uint coarse = 8 * packed[word];
                    const uint fine = 8 * packed[word + 1];
                    if (VectorStaging) {
                        const device char4* vectors = reinterpret_cast<const device char4*>(table);
                        values4[2*i] = 4 * short4(vectors[coarse/4]) + short4(vectors[fine/4]);
                        values4[2*i+1] = 4 * short4(vectors[coarse/4+1]) + short4(vectors[fine/4+1]);
                    } else {
                        for (uint j = 0; j < 8; ++j) {
                            values[8 * i + j] = short(4 * int(table[coarse + j]) + int(table[fine + j]));
                        }
                    }
                }
                if (tid < count) {
                    const int s = int(packed[33 * (row_start + base + tid)]) - 1;
                    scales[tid] = s < 0 ? 0.f : ldexp(float(128 + s % 128), -168 + s / 128);
                }
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
            for (uint i = 0; i < count; ++i) {
                const uint slot4 = 32 * i + lane;
                float4 value(0.f);
                if (kind == 0) {
                    value = bf16(as_type<ushort4>(values4[slot4]));
                } else if (kind == 1) {
                    value = float4(values4[slot4]) * scales[i];
                    if (!Deferred) value = grouped_hadamard(value, lane) * diag;
                }
                if (WeightsReady) {
                    const uint index = (sample * 6 + head) * Stride + first + base + i;
                    const float w = simd_broadcast(lane == 0 ? weights[index] : 0.f, 0);
                    numerator += w * value;
                    total += w;
                } else {
                    const float score = simd_sum(dot(query, bf16(keys4[slot4]))) * rsqrt(128.f);
                    if (score > peak) {
                        const float w = exp(peak - score);
                        numerator = numerator * w + value;
                        total = total * w + 1.f;
                        peak = score;
                    } else {
                        const float w = exp(score - peak);
                        numerator += w * value;
                        total += w;
                    }
                }
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
        }
        const uint at = (slot * 6 + head) * 130;
        if (lane == 0) {
            parts[at] = peak;
            parts[at+1] = total;
        }
        for (uint i = 0; i < 4; ++i) parts[at+2+4*lane+i] = numerator[i];
        """,
    )
    reduce = mx.fast.metal_kernel(
        name="kv_e8_rotate_reduce", input_names=["parts", "kinds", "means", "signs", "lengths"],
        output_names=["out"], header=HEADER,
        source="""
        const uint head = threadgroup_position_in_grid.x;
        const uint sample = threadgroup_position_in_grid.y;
        const ushort lane = thread_index_in_simdgroup;
        const uint pages = (lengths[sample] + 127) / 128;
        float peak = -INFINITY;
        for (uint p = lane; p < pages; p += 32) {
            peak = max(peak, parts[((sample * Pages + p) * 6 + head) * 130]);
        }
        peak = simd_max(peak);
        float total = 0.f;
        float4 original(0.f), rotated(0.f);
        for (uint p = 0; p < pages; ++p) {
            const uint slot = sample * Pages + p;
            const uint at = (slot * 6 + head) * 130;
            const float weight = simd_broadcast(lane == 0 ? exp(parts[at] - peak) : 0.f, 0);
            const float mass = weight * simd_broadcast(lane == 0 ? parts[at+1] : 0.f, 0);
            total += mass;
            const uchar kind = Packed ? kinds[slot] : 0;
            const uint column = 4 * lane;
            float4 value;
            for (uint i = 0; i < 4; ++i) value[i] = parts[at+2+column+i];
            if (kind == 1 && Deferred) rotated += weight * value;
            else original += weight * value;
            if (kind != 0) {
                const ushort4 u = *reinterpret_cast<const device ushort4*>(means + slot * 128 + column);
                original += mass * bf16(u);
            }
        }
        if (Packed && Deferred) {
            const float4 diag = float4(*reinterpret_cast<const device char4*>(signs + 4 * lane)) / 16.f;
            original += grouped_hadamard(rotated, lane) * diag;
        }
        for (uint i = 0; i < 4; ++i) out[(sample * 6 + head) * 128 + 4 * lane + i] = original[i] / total;
        """,
    )
    score = mx.fast.metal_kernel(
        name="kv_e8_bf16_keys_f32_scores", input_names=["q", "k", "lengths"], output_names=["out"],
        header=HEADER, source="""
        const uint sample = threadgroup_position_in_grid.y;
        const uint first = 32 * threadgroup_position_in_grid.x;
        const uint count = first < lengths[sample] ? min(32u, lengths[sample] - first) : 0u;
        const uint tid = thread_index_in_threadgroup;
        const uint head = simdgroup_index_in_threadgroup;
        const uint lane = thread_index_in_simdgroup;
        const device ushort4* key_vectors = reinterpret_cast<const device ushort4*>(
            k + (sample * Stride + first) * 128);
        const float4 query = bf16(*reinterpret_cast<const device ushort4*>(q + (sample * 6 + head) * 128 + 4*lane));
        threadgroup ushort4 keys[32*32];
        for (uint i = tid; i < count*32; i += 192) keys[i] = key_vectors[i];
        threadgroup_barrier(mem_flags::mem_threadgroup);
        const uint start = (sample * 6 + head) * Stride + first;
        for (uint i = 0; i < count; ++i) {
            const float value = simd_sum(dot(query, bf16(keys[32*i+lane]))) * rsqrt(128.f);
            if (lane == 0) out[start+i] = value;
        }
        if (lane == 0) {
            for (uint i = count; i < 32; ++i) out[start+i] = -INFINITY;
        }
        """,
    )
    score16 = mx.fast.metal_kernel(
        name="kv_e8_small_scores", input_names=["q", "k", "lengths"], output_names=["gaps", "peaks"],
        header=HEADER, source="""
        const uint sample = threadgroup_position_in_grid.y;
        const uint tile = threadgroup_position_in_grid.x;
        const uint first = 32 * tile;
        const uint count = first < lengths[sample] ? min(32u, lengths[sample] - first) : 0u;
        const uint tid = thread_index_in_threadgroup;
        const uint head = simdgroup_index_in_threadgroup;
        const uint lane = thread_index_in_simdgroup;
        const device ushort4* key_vectors = reinterpret_cast<const device ushort4*>(
            k + (sample * Stride + first) * 128);
        const float4 query = bf16(*reinterpret_cast<const device ushort4*>(q + (sample * 6 + head) * 128 + 4*lane));
        threadgroup ushort4 keys[32*32];
        for (uint i = tid; i < count*32; i += 192) keys[i] = key_vectors[i];
        threadgroup_barrier(mem_flags::mem_threadgroup);
        float score = -INFINITY;
        for (uint i = 0; i < count; ++i) {
            const float value = simd_sum(dot(query, bf16(keys[32*i+lane]))) * rsqrt(128.f);
            if (lane == i) score = value;
        }
        const float peak = Centered ? simd_max(score) : 0.f;
        const float delta = lane < count ? score - peak : -INFINITY;
        const uint head_index = sample * 6 + head;
        if (lane == 0) peaks[head_index * (Stride/32) + tile] = count ? peak : 0.f;
        const uint at = head_index * Stride + first + lane;
        if (BFloat) {
            const uint bits = as_type<uint>(delta);
            gaps[at] = ushort((bits + 0x7fffu + ((bits >> 16u) & 1u)) >> 16u);
        } else {
            gaps[at] = as_type<ushort>(half(delta));
        }
        """,
    )
    return partial, reduce, score, score16


@dataclass
class Sample:
    identity: dict
    q: np.ndarray
    k: np.ndarray
    v: np.ndarray
    codes: np.ndarray
    means: np.ndarray
    page_kinds: np.ndarray
    host_output: np.ndarray
    host_certificate: np.ndarray
    host_certificate_cpu_seconds: float
    host_seal_cpu_seconds: float


def choose_tiers(lo, hi, coded, mean_only, raw, decoded, cap_lo, cap_hi):
    """Verify a mixed device mask against the original six-head value allowance."""
    e8, zero = (page_contributions(lo, hi, p, cap_lo) for p in (coded, mean_only))
    cost = np.stack((np.zeros_like(e8), e8, zero))
    n = e8.shape[1]
    kinds = np.zeros(n, dtype=np.uint8)
    pages = np.arange(n)

    def residual():
        return positive_sum_bounds(cost[kinds, :, pages].T)[1]

    for candidate in (1, 2):
        delta = cost[candidate] - cost[kinds, :, pages].T
        for b in np.argsort(delta.max(axis=0), kind="stable"):
            old = kinds[b]
            kinds[b] = candidate
            if np.any(residual() > down(VALUE_BUDGET)):
                kinds[b] = old

    v = raw.copy()
    rounding = np.zeros(len(v))
    means = np.where((kinds == 2)[:, None], mean_only.mean, coded.mean)
    grid = np.arange(n*PAGE).reshape(n, PAGE)
    v[grid[kinds == 2]] = means[kinds == 2, None, :]
    rows = grid[kinds == 1]
    correction = means[kinds == 1, None, :]
    restored = decoded[rows] + correction
    v[rows] = restored
    rounding[rows] = norm_bounds(
        np.where(correction == 0., 0., box_radius(restored, down(restored), up(restored))))[1]
    cert = weight_certificate(lo, hi, Values(v, norm_bounds(v)[1], rounding, cap_lo, cap_hi))
    upper = up(cert.upper + residual())
    if np.any(upper > TARGET) or np.any(cert.numeric_upper > down(NUMERIC_BUDGET)):
        raise ArithmeticError("the three-tier page mask failed its represented-output certificate")
    return cert.output, upper, kinds, means


def load(args):
    codec = ShortCodec(args.e8_library.resolve())
    choice = read_choices(args.artifacts / "kv_decoder_e8_short_calibration_16k.json")["e8"]
    if choice.ratio != 4 or not choice.rotate:
        raise ValueError("the kernel requires the archived signed H128 ratio-four configuration")
    ladder = json.loads((args.artifacts / "kv_decoder_context_ladder_manifest.json").read_text())["prompts"]
    roots = {"original": args.traces, "follow-up": args.follow_up, "ladder": args.ladder}
    pinned = {c: cohort_manifest(args.artifacts, c) for c in ("original", "follow-up")}
    pinned["ladder"] = {r["id"]: r for r in ladder}
    for context in args.contexts:
        jobs = []
        if context == 16384:
            for root in ("original", "follow-up"):
                jobs.extend((root, root, p) for p in pinned[root].values()
                            if p["split"] == "evaluation" and p["split_index"] == 0)
        else:
            jobs.extend(("ladder", m["cohort"], m) for m in ladder
                        if m["split_index"] == 0 and m["nominal_context_length"] == context)
        for root, cohort, prompt in sorted(jobs, key=lambda r: (r[1], r[2]["workload"])):
            path = roots[root] / prompt["id"]
            hashes = prompt_layer_hashes(path, prompt, pinned[root])
            for layer in args.layers:
                name = f"layer_{layer:02d}.npz"
                with verified_layer(path / name, hashes) as data:
                    positions = data["query_positions"].tolist()
                    q, k, v = (data[s] for s in ("q", "k", "v"))
                if positions != prompt["query_positions"]:
                    raise ValueError("query positions differ from the pinned context")
                n = positions[0]
                for g in range(2):
                    qb = np.ascontiguousarray(q[0, 6*g:6*(g+1)])
                    kb, vb = (np.ascontiguousarray(a[:n+1, g]) for a in (k, v))
                    real_q, real_k, raw = (expand_bf16(a) for a in (qb, kb, vb))
                    begin = process_time()
                    sealed = raw[:n//PAGE*PAGE]
                    prepared = codec.transform(sealed)
                    codes = codec.encode_prepared(prepared, choice)
                    if args.scale_refit:
                        codes = refit_scale(codec, prepared, codes, choice)
                    decoded = codec.decode(codes, choice)
                    page = seal(sealed, decoded)
                    mean_only = seal(sealed, np.zeros_like(sealed)) if args.three_tier else None
                    seal_seconds = process_time() - begin
                    lower, upper = (float(x.max()) for x in norm_bounds(raw))
                    start = process_time()
                    score = scores(real_q, real_k)
                    lo, hi = shifted_weights(score, score[1].max(axis=1))
                    if mean_only is not None:
                        result, bounds, kinds, means = choose_tiers(lo, hi, page, mean_only, raw, decoded, lower, upper)
                    else:
                        result, bounds, mask = estimate(lo, hi, page, decoded.__getitem__,
                                                        raw.__getitem__, lower, upper)
                        kinds, means = (~mask).astype(np.uint8), page.mean
                    host_seconds = process_time() - start
                    means = (means.astype(np.float32).view(np.uint32) >> 16).astype(np.uint16)
                    ident = {"cohort": cohort, "workload": prompt["workload"], "prompt": prompt["id"], "layer": layer,
                             "group": g, "position": n, "context": context, "source_sha256": hashes[name]}
                    yield Sample(ident, qb, kb, vb, codes.view("<u2"), means, kinds, result, bounds, host_seconds, seal_seconds)


def pack_batch(samples, three_tier):
    batch = len(samples)
    pages = max((len(s.k) + 127)//128 for s in samples)
    stride = pages * 128
    q = np.stack([s.q for s in samples])
    k, dense_v = (np.zeros((batch, stride, 128), dtype=np.uint16) for _ in range(2))
    kinds = np.zeros((batch, pages), dtype=np.uint8)
    offsets = np.zeros((batch, pages), dtype=np.uint32)
    means = np.zeros((batch, pages, 128), dtype=np.uint16)
    raw, packed = [], []
    raw_at = coded_at = header_bytes = 0
    bytes_each = []
    for b, sample in enumerate(samples):
        n = len(sample.k) - 1
        k[b, :n+1], dense_v[b, :n+1] = sample.k, sample.v
        means[b, :len(sample.means)] = sample.means
        bills = {"packed": 0, "raw": 0, "page_headers": (1 + int(three_tier))*HEADER_BYTES * len(sample.page_kinds),
                 "directory": 5 * ((n+128)//128), "exact_keys": n*256, "norm_pair": 16}
        for page_id, start in enumerate(range(0, n + 1, PAGE)):
            stop = min(start + PAGE, n+1)
            kind = sample.page_kinds[page_id] if page_id < len(sample.page_kinds) else 0
            kinds[b, page_id] = kind
            if kind == 1:
                offsets[b, page_id] = coded_at
                coded_at += stop - start
                packed.append(sample.codes[start:stop])
                bills["packed"] += (stop-start)*66
            elif kind == 0:
                offsets[b, page_id] = raw_at
                raw_at += stop - start
                raw.append(sample.v[start:stop])
                bills["raw"] += (stop-start-int(stop == n+1))*256
        bytes_each.append(bills)
    args = [q, k, dense_v, np.concatenate(raw),
            np.concatenate(packed) if packed else np.zeros((1, PACKED_WORDS), dtype=np.uint16),
            kinds, offsets, shell_tables()[2], HADAMARD_SIGNS, np.array([len(s.k) for s in samples], dtype=np.uint32)]
    return args, means, bytes_each, pages, stride


def benchmark(samples, kernel, repeats, directed, three_tier, weighted, scalar_controls, tile_rows, centered_scores):
    arrays, means_np, bytes_each, pages, stride = pack_batch(samples, three_tier)
    moves = [mx.array(a) for a in arrays]
    means = mx.array(means_np)
    batch = len(samples)
    partial, reduce, score, score16 = kernel
    q, k, v = (a.view(mx.bfloat16) for a in moves[:3])
    valid = mx.arange(stride)[None, None, None, :] < moves[-1][:, None, None, None]
    empty_weights = mx.zeros((1,), dtype=mx.float32)
    mx.eval(*moves, q, k, v, means, valid, empty_weights)
    modes = (MODES + (WEIGHTED_MODES if weighted else ()) + (SCALAR_MODES if scalar_controls else ())
             + (CENTERED_MODES if centered_scores else ()))

    def run(mode):
        if mode == "mlx_bf16":
            ret = mx.fast.scaled_dot_product_attention(
                q.reshape(batch, HEADS, 1, WIDTH), k.reshape(batch, 1, stride, WIDTH),
                v.reshape(batch, 1, stride, WIDTH), scale=WIDTH ** -.5, mask=valid)
            return ret.reshape(batch, HEADS, WIDTH).astype(mx.float32)
        packed = "e8" in mode
        deferred = mode.endswith("_deferred_inverse")
        weights_ready = mode in WEIGHTED_MODES or mode in CENTERED_MODES
        weights = empty_weights
        if mode.startswith("weights_f32_"):
            dots, = score(inputs=[moves[0], moves[1], moves[9]], template=[("Stride", stride)],
                          output_shapes=[(batch, HEADS, stride)], output_dtypes=[mx.float32],
                          grid=(192*(stride//32), batch, 1), threadgroup=(192, 1, 1))
            weights = mx.softmax(dots, axis=-1)
        elif mode in CENTERED_MODES:
            bfloat = mode.startswith("weights_bf16_")
            centered = "_centered_" in mode
            gaps, peaks = score16(inputs=[moves[0], moves[1], moves[9]],
                template=[("Stride", stride), ("Centered", centered), ("BFloat", bfloat)],
                output_shapes=[(batch, HEADS, stride//32, 32), (batch, HEADS, stride//32, 1)],
                output_dtypes=[mx.uint16, mx.float32], grid=(192*(stride//32), batch, 1),
                threadgroup=(192, 1, 1))
            typed = gaps.view(mx.bfloat16 if bfloat else mx.float16).astype(mx.float32)
            weights = mx.softmax((typed + peaks).reshape(batch, HEADS, stride), axis=-1)
        elif weights_ready:
            dots = (q @ k.transpose(0, 2, 1)).astype(mx.float32) * (WIDTH ** -.5)
            weights = mx.softmax(mx.where(valid[:, 0], dots, -float("inf")), axis=-1)
        p, = partial(inputs=[*moves, weights], template=[("Packed", packed), ("Deferred", deferred),
                     ("Pages", pages), ("Stride", stride), ("WeightsReady", weights_ready),
                     ("VectorStaging", mode not in SCALAR_MODES), ("Tile", tile_rows)],
                     output_shapes=[(batch, pages, HEADS, 130)], output_dtypes=[mx.float32],
                     grid=(192*pages, batch, 1), threadgroup=(192, 1, 1))
        out, = reduce(inputs=[p, moves[5], means, moves[8], moves[9]],
                      template=[("Packed", packed), ("Deferred", deferred), ("Pages", pages)],
                      output_shapes=[(batch, HEADS, WIDTH)], output_dtypes=[mx.float32],
                      grid=(32*HEADS, batch, 1), threadgroup=(32, 1, 1))
        return out

    obs = {m: np.array(run(m)).astype(np.float64) for m in modes}
    results = []
    for i, sample in enumerate(samples):
        real_q, real_k, raw = (expand_bf16(b) for b in (sample.q, sample.k, sample.v))
        dense = independent_dense(real_q, real_k, raw)
        cap_lo = float(norm_bounds(raw)[0].max())
        if not cap_lo > 0:
            raise ValueError("the benchmark expects nonzero pinned value norms")
        ref = dense_reference_bounds(real_q, real_k, raw) if directed else None
        results.append({
            **sample.identity, "model_bytes": bytes_each[i], "raw_pages": int(np.count_nonzero(sample.page_kinds == 0)),
            "packed_pages": int(np.count_nonzero(sample.page_kinds == 1)),
            "mean_only_pages": int(np.count_nonzero(sample.page_kinds == 2)), "cpu_seal_s": sample.host_seal_cpu_seconds,
            "cpu_mask_and_output_guard_s": sample.host_certificate_cpu_seconds,
            "observed": {m: (np.linalg.norm(y[i]-dense, axis=1)/cap_lo).tolist() for m, y in obs.items()},
            "directed": {m: reference_error_bounds(y[i], ref)[1].tolist() for m, y in obs.items()} if ref else None,
            "metal_bound_via_checked_host_vector": {
                m: up(sample.host_certificate + up(distance_upper(y[i], sample.host_output) / cap_lo)).tolist()
                for m, y in obs.items() if "e8" in m},
            "row_vs_deferred": float(up(distance_upper(obs["tile_e8_row_inverse"][i],
                                                        obs["tile_e8_deferred_inverse"][i]).max()/cap_lo)),
        })
        mandatory = results[-1]["metal_bound_via_checked_host_vector"]
        if any(np.max(v) > .05 for mode, v in mandatory.items() if mode in MODES):
            raise ArithmeticError("this device output could not inherit the host certificate")
        if weighted or centered_scores:
            results[-1]["score_pipeline_inherits_host_certificate"] = {
                mode: max(mandatory[mode]) <= .05 for mode in mandatory if mode.startswith("weights")}
    for mode in modes:
        for _ in range(4):
            mx.eval(run(mode))
    times = {mode: [] for mode in modes}
    for trial in range(repeats):
        for mode in modes[trial % len(modes):] + modes[:trial % len(modes)]:
            start = perf_counter_ns()
            mx.eval(run(mode))
            mx.synchronize()
            times[mode].append((perf_counter_ns()-start)/1e6)
    return {"batch": batch, "lengths": [len(s.k) - 1 for s in samples], "groups": results,
            "latencies_ms": {m: describe(v) for m, v in times.items()}, "trials_ms": times,
            "partials_bytes": batch*pages*HEADS*130*4, "shared_e8_table_bytes": arrays[7].nbytes,
            "explicit_scores_and_weights_buffer_bytes": {
                **({"bf16_score_pipeline": batch*stride*HEADS*(2+4), "f32_score_pipeline": batch*stride*HEADS*(4+4)}
                   if weighted else {}),
                **({"score16_words_f32_peaks_and_weights": batch*stride*HEADS*(2+4) + batch*(stride//32)*HEADS*4}
                   if centered_scores else {})} or None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--follow-up", type=Path, required=True)
    parser.add_argument("--ladder", type=Path, required=True)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--e8-library", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--layers", type=int, nargs="+", default=(0, 13, 27))
    parser.add_argument("--contexts", type=int, nargs="+", choices=(8192, 16384, 32768), default=(8192, 16384, 32768))
    parser.add_argument("--scale-refit", action="store_true")
    parser.add_argument("--three-tier", action="store_true")
    parser.add_argument("--weighted", action="store_true",
                        help="also time BF16 score matmul and explicit softmax with the same value kernels")
    parser.add_argument("--scalar-tile-controls", action="store_true")
    parser.add_argument("--centered-scores", action="store_true",
                        help="compare absolute FP16 and BF16 scores with differences from each 32-row maximum")
    parser.add_argument("--tile-rows", type=int, choices=(16, 32, 48), default=32)
    parser.add_argument("--repeats", type=int, default=21)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    mx.set_default_device(mx.gpu)
    samples = []
    for sample in load(args):
        samples.append(sample)
        if args.limit and len(samples) == args.limit:
            break
    kernel = kernels()
    results = []
    for i, sample in enumerate(samples):
        directed = not any(r["groups"][0]["context"] == sample.identity["context"]
                           and r["groups"][0]["workload"] == sample.identity["workload"] for r in results)
        entry = benchmark([sample], kernel, args.repeats, directed, args.three_tier, args.weighted,
                          args.scalar_tile_controls, args.tile_rows, args.centered_scores)
        print(f"{i+1}/{len(samples)} {sample.identity} raw={int(np.count_nonzero(sample.page_kinds == 0))}", flush=True)
        results.append(entry)
    batches = []
    for context in args.contexts:
        pool = [s for s in samples if s.identity["context"] == context]
        if len(pool) >= 8:
            batches.append(benchmark(pool[:8], kernel, args.repeats, False, args.three_tier, args.weighted,
                                     args.scalar_tile_controls, args.tile_rows, args.centered_scores))
    args.output.write_text(json.dumps({"device": mx.device_info()["device_name"], "macos": platform.mac_ver()[0],
                                       "mlx": importlib.metadata.version("mlx"), "scale_refit": args.scale_refit,
                                       "three_tier": args.three_tier, "weighted": args.weighted,
                                       "scalar_tile_controls": args.scalar_tile_controls,
                                       "centered_scores": args.centered_scores, "tile_rows": args.tile_rows,
                                       "single": results, "batch_eight": batches}, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
