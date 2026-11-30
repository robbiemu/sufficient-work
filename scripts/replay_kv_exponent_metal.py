#!/usr/bin/env python3
"""Compare resident raw and exponent-coded key scans in one Metal attention kernel."""

import argparse
from dataclasses import dataclass
import importlib.metadata
import json
from pathlib import Path
from time import perf_counter_ns

import mlx.core as mx
import numpy as np

from replay_kv_coded_value_scan import quantize
from replay_kv_decoder_certificates import independent_dense
from replay_kv_decoder_headroom import expand_bf16
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from replay_kv_lossless_exponents import RECORD, WIDTH, calibrate, decode_record, encode_record, prompts
from summarize_kv_certificate_rows import describe


HEADS = 6
MODES = {"raw_k_raw_v": (False, True), "raw_k_int8_v": (False, False), "packed_k_int8_v": (True, False)}


def metal_kernels():
    partial = mx.fast.metal_kernel(
        name="resident_kv_partials",
        input_names=["q", "k", "v", "codes", "scales", "packed", "offsets", "dict", "lengths"],
        output_names=["part"],
        header="""
            inline float4 load_bf16(ushort4 bits) {
                return as_type<float4>(uint4(bits) << 16);
            }
        """,
        source="""
            const uint record = threadgroup_position_in_grid.x;
            const uint batch = threadgroup_position_in_grid.y;
            const uint worker = thread_index_in_threadgroup;
            const uint head = simdgroup_index_in_threadgroup;
            const uint lane = thread_index_in_simdgroup;
            const uint first_row = record * 128;
            const uint length = lengths[batch];
            const uint active = first_row < length ? min(128u, length - first_row) : 0;
            const uint offset_row = (batch * Stride + first_row) * 128;
            const uint output = ((batch * Records + record) * 6 + head) * 130;
            const uint q_offset = (batch * 6 + head) * 128 + lane * 4;
            const float4 query = load_bf16(*reinterpret_cast<const device ushort4*>(q + q_offset));
            threadgroup ushort4 key_storage[32 * 32];
            threadgroup ushort4 value_storage[32 * 32];
            threadgroup ushort* tile_keys = reinterpret_cast<threadgroup ushort*>(key_storage);
            threadgroup ushort* tile_values = reinterpret_cast<threadgroup ushort*>(value_storage);
            float maximum = -INFINITY;
            float total = 0.f;
            float4 numerator = float4(0.f);

            const uint directory = batch * (Records + 1) + record;
            threadgroup uchar table[16];
            uint start = 0, escapes = 0;
            bool coded_record = false;
            if (Compressed && active > 0) {
                start = offsets[directory];
                coded_record = packed[start] != 0;
                if (coded_record) {
                    escapes = (offsets[directory + 1] - start - 24577) / 3;
                    if (worker < 16) {
                        table[worker] = dict[worker];
                    }
                    threadgroup_barrier(mem_flags::mem_threadgroup);
                }
            }
            for (uint row = 0; row < active; row += 32) {
                const uint count = min(32u, active - row);
                const uint tile_offset = row * 128;
                for (uint i = worker; i < count * 128; i += 192) {
                    const uint element = tile_offset + i;
                    if (!Compressed) {
                        tile_keys[i] = k[offset_row + element];
                    } else if (!coded_record) {
                        const uint pos = start + 1 + 2 * element;
                        tile_keys[i] = ushort(packed[pos]) | (ushort(packed[pos + 1]) << 8);
                    } else {
                        const uchar sm = packed[start + 1 + element];
                        const uchar pair = packed[start + 16385 + element / 2];
                        const uchar exponent = table[(pair >> (4 * (element & 1))) & 15];
                        tile_keys[i] = (ushort(sm & 127) | (ushort(sm & 128) << 8) | (ushort(exponent) << 7));
                    }
                    const bool is_local = first_row + row + i / 128 + 1 == length;
                    if (RawValues || is_local) {
                        tile_values[i] = v[offset_row + element];
                    } else {
                        tile_values[i] = ushort(codes[offset_row + element]);
                    }
                }
                threadgroup_barrier(mem_flags::mem_threadgroup);
                if (Compressed && coded_record) {
                    const uint exceptions = start + 24577;
                    for (uint i = worker; i < escapes; i += 192) {
                        const uint at = uint(packed[exceptions + 2 * i]) | (uint(packed[exceptions + 2 * i + 1]) << 8);
                        if (at >= tile_offset && at < tile_offset + count * 128) {
                            const uint in_tile = at - tile_offset;
                            const uint exponent = packed[exceptions + 2 * escapes + i];
                            tile_keys[in_tile] = (tile_keys[in_tile] & 0x807f) | (exponent << 7);
                        }
                    }
                    threadgroup_barrier(mem_flags::mem_threadgroup);
                }
                for (uint t = 0; t < count; t++) {
                    const uint value_idx = (batch * Stride + first_row + row + t);
                    const uint column = t * 128 + lane * 4;
                    const ushort4 key = *reinterpret_cast<threadgroup ushort4*>(tile_keys + column);
                    const float score = simd_sum(dot(query, load_bf16(key))) * rsqrt(128.f);
                    const ushort4 stored = *reinterpret_cast<threadgroup ushort4*>(tile_values + column);
                    float4 value;
                    if (RawValues || first_row + row + t + 1 == length) {
                        value = load_bf16(stored);
                    } else {
                        const char4 decoded = as_type<char4>(uchar4(stored));
                        const float scale = simd_broadcast(lane == 0 ? scales[value_idx] : 0.f, 0);
                        value = float4(decoded) * scale;
                    }
                    if (score > maximum) {
                        const float weight = exp(maximum - score);
                        numerator = weight * numerator + value;
                        total = weight * total + 1.f;
                        maximum = score;
                    } else {
                        const float weight = exp(score - maximum);
                        numerator += weight * value;
                        total += weight;
                    }
                }
                threadgroup_barrier(mem_flags::mem_threadgroup);
            }
            if (lane == 0) {
                part[output] = maximum;
                part[output + 1] = total;
            }
            for (uint i = 0; i < 4; i++) {
                part[output + 2 + 4 * lane + i] = numerator[i];
            }
        """,
    )
    reduce = mx.fast.metal_kernel(
        name="resident_kv_reduce",
        input_names=["part", "lengths"],
        output_names=["out"],
        source="""
            const uint head = threadgroup_position_in_grid.x;
            const uint batch = threadgroup_position_in_grid.y;
            const uint lane = thread_index_in_simdgroup;
            const uint count = (lengths[batch] + 127) / 128;
            float maximum = -INFINITY;
            for (uint record = lane; record < count; record += 32) {
                maximum = max(maximum, part[((batch * Records + record) * 6 + head) * 130]);
            }
            maximum = simd_max(maximum);
            float total = 0.f;
            float4 accum = float4(0.f);
            for (uint record = 0; record < count; record++) {
                const uint at = ((batch * Records + record) * 6 + head) * 130;
                const float weight = simd_broadcast(lane == 0 ? exp(part[at] - maximum) : 0.f, 0);
                total += weight * simd_broadcast(lane == 0 ? part[at + 1] : 0.f, 0);
                for (uint j = 0; j < 4; j++) {
                    accum[j] += weight * part[at + 2 + lane * 4 + j];
                }
            }
            for (uint j = 0; j < 4; j++) {
                out[(batch * 6 + head) * 128 + lane * 4 + j] = accum[j] / total;
            }
        """,
    )
    return partial, reduce


@dataclass
class Sample:
    cohort: str
    workload: str
    prompt: str
    layer: int
    group: int
    query: np.ndarray
    keys: np.ndarray
    values: np.ndarray
    codes: np.ndarray
    scales: np.ndarray
    payloads: list


def load_samples(roots, layers, per_workload, dictionary):
    inverse = np.full(256, 255, dtype=np.uint8)
    inverse[dictionary] = np.arange(len(dictionary), dtype=np.uint8)
    for cohort, root in roots:
        eligible = list(prompts(root, "evaluation"))
        for workload in ("pg19", "ruler"):
            chosen = [item for item in eligible if item[1]["workload"] == workload]
            subset = np.linspace(0, len(chosen) - 1, per_workload, dtype=int)
            for i in sorted(set(subset)):
                folder, meta = chosen[i]
                for layer in layers:
                    with np.load(folder / f"layer_{layer:02}.npz", allow_pickle=False) as data:
                        end = int(data["query_positions"][0]) + 1
                        q, k, v = data["q"][0], data["k"][:end], data["v"][:end]
                    for group in range(k.shape[1]):
                        keys = np.ascontiguousarray(k[:, group])
                        values = np.ascontiguousarray(v[:, group])
                        real_v = expand_bf16(values)
                        codes, scales = quantize(real_v, np.abs(real_v).max(axis=1), 8)
                        payloads = []
                        for start in range(0, len(keys), RECORD):
                            tile = keys[start:start + RECORD]
                            if len(tile) < RECORD or start + RECORD >= len(keys):
                                payload = b"\x00" + tile.astype("<u2", copy=False).tobytes()
                            else:
                                payload, _ = encode_record(tile, inverse, 4)
                            if not np.array_equal(decode_record(payload, dictionary, 4), tile):
                                raise ArithmeticError("Metal fixture changes original key bits")
                            payloads.append(payload)
                        yield Sample(cohort, workload, meta["id"], layer, group,
                                     q[group * HEADS:(group + 1) * HEADS], keys, values, codes, scales, payloads)


def evaluate_batch(kernels, samples, dictionary, repeats):
    batch = len(samples)
    records = max(len(s.payloads) for s in samples)
    stride = records * RECORD
    lengths = np.array([len(s.keys) for s in samples], dtype=np.uint32)
    shape = (batch, stride, WIDTH)
    raw_k, raw_v = np.zeros(shape, dtype=np.uint16), np.zeros(shape, dtype=np.uint16)
    codes = np.zeros(shape, dtype=np.uint8)
    scales = np.zeros(shape[:2], dtype=np.float32)
    payload = bytearray()
    offsets = np.zeros((batch, records + 1), dtype=np.uint32)
    for i, (item, limit) in enumerate(zip(samples, lengths)):
        raw_k[i, :limit], raw_v[i, :limit] = item.keys, item.values
        codes[i, :limit], scales[i, :limit] = item.codes.view(np.uint8), item.scales
        for j, record in enumerate(item.payloads):
            offsets[i, j] = len(payload)
            payload.extend(record)
        offsets[i, len(item.payloads):] = len(payload)
    q = np.stack([item.query for item in samples])
    source = [q, raw_k, raw_v, codes, scales, np.frombuffer(payload, dtype=np.uint8), offsets, dictionary, lengths]
    arguments = [mx.array(a) for a in source]
    mx.eval(*arguments)
    partial, reduce = kernels
    q_dense, k_dense, v_dense = (a.view(mx.bfloat16) for a in arguments[:3])
    q_dense = q_dense.reshape(batch, HEADS, 1, WIDTH)
    k_dense, v_dense = (a.reshape(batch, 1, stride, WIDTH) for a in (k_dense, v_dense))
    mask = mx.arange(stride)[None, None, None, :] < arguments[-1][:, None, None, None]
    mx.eval(q_dense, k_dense, v_dense, mask)

    def run(mode):
        if mode == "mlx_dense":
            result = mx.fast.scaled_dot_product_attention(q_dense, k_dense, v_dense, scale=WIDTH**-.5, mask=mask)
            mx.eval(result)
            return result[:, :, 0].astype(mx.float32)
        compressed, raw_values = MODES[mode]
        p, = partial(inputs=arguments, template=[("Compressed", compressed), ("RawValues", raw_values),
                                                 ("Records", records), ("Stride", stride)],
                     output_shapes=[(batch, records, HEADS, WIDTH + 2)], output_dtypes=[mx.float32],
                     grid=(192 * records, batch, 1), threadgroup=(192, 1, 1))
        result, = reduce(inputs=[p, arguments[-1]], template=[("Records", records)],
                         output_shapes=[(batch, HEADS, WIDTH)], output_dtypes=[mx.float32],
                         grid=(32 * HEADS, batch, 1), threadgroup=(32, 1, 1))
        mx.eval(result)
        return result

    truth = []
    caps = []
    for item in samples:
        query, keys, values = (expand_bf16(a) for a in (item.query, item.keys, item.values))
        truth.append(independent_dense(query, keys, values))
        caps.append(np.linalg.norm(values, axis=1).max())
    names = (*MODES, "mlx_dense")
    observed = {name: np.array(run(name)) for name in names}
    bitwise = np.array_equal(observed["raw_k_int8_v"].view(np.uint32), observed["packed_k_int8_v"].view(np.uint32))
    if not bitwise:
        raise ArithmeticError("raw and compressed key scans disagree with fixed coded values")
    error = {name: float((np.linalg.norm(output - truth, axis=2).max(axis=1) / caps).max())
             for name, output in observed.items()}
    if max(error.values()) > .05:
        raise ArithmeticError("Metal output exceeded 0.05 normalized error")
    checked = {}
    for i, item in enumerate(samples):
        if item.workload in checked:
            continue
        reference = dense_reference_bounds(*(expand_bf16(a) for a in (item.query, item.keys, item.values)))
        checked[item.workload] = {mode: float(reference_error_bounds(observed[mode][i], reference)[1].max())
                                  for mode in names}
        if max(checked[item.workload].values()) > .05:
            raise ArithmeticError("directed dense reference rejected a Metal output")
    for name in names:
        for _ in range(4):
            run(name)
    latencies = {name: [] for name in names}
    for trial in range(repeats):
        for mode in names[trial % len(names):] + names[:trial % len(names)]:
            start = perf_counter_ns()
            run(mode)
            mx.synchronize()
            latencies[mode].append((perf_counter_ns() - start) / 1e6)
    return dict(batch=batch, samples=[dict(cohort=s.cohort, workload=s.workload, prompt=s.prompt, layer=s.layer,
                                            group=s.group, tokens=len(s.keys) - 1) for s in samples],
                history_tokens=int(lengths.sum() - batch), bitwise_fixed_value_outputs=bitwise,
                max_observed_error=error, directed_dense_error_upper=checked,
                latency_ms={name: describe(times) for name, times in latencies.items()},
                raw_trials_ms=latencies,
                local_partial_bytes=batch * records * HEADS * (WIDTH + 2) * 4,
                packed_key_payload_bytes=len(payload), key_offset_bytes=offsets.nbytes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original_traces", type=Path)
    parser.add_argument("follow_up_traces", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--per-workload", type=int, default=1)
    parser.add_argument("--layers", nargs="+", type=int, default=[0, 7, 15, 27])
    parser.add_argument("--repeats", type=int, default=31)
    args = parser.parse_args()
    mx.set_default_device(mx.gpu)
    tables, _, calibration = calibrate(args.original_traces)
    dictionary = tables[4]
    roots = [("original", args.original_traces), ("follow_up", args.follow_up_traces)]
    samples = list(load_samples(roots, args.layers, args.per_workload, dictionary))
    kernels = metal_kernels()
    panels = {workload: evaluate_batch(kernels, [next(s for s in samples if s.workload == workload)],
                                       dictionary, args.repeats) for workload in ("pg19", "ruler")}
    panels["all"] = evaluate_batch(kernels, samples, dictionary, args.repeats)
    args.output.write_text(json.dumps(dict(device=mx.device_info()["device_name"],
                                           mlx=importlib.metadata.version("mlx"), calibration=calibration,
                                           panels=panels), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
