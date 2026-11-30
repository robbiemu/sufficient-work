#!/usr/bin/env python3
"""Select which key-coordinate planes to read from a lossless BF16 cache."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import box_scores, exp_bounds, scores, scores_shifted_exact
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from replay_kv_decoder_certificates import independent_dense, shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import KEY_BYTES, NORM_BYTES, VALUE_BYTES, WIDTH, prompts
from replay_kv_refined_key_scan import RowExponents, TARGET, Values, encode_values, line_bytes, weight_certificate
from summarize_kv_certificate_rows import describe


CHANNELS = 8
GROUPS = WIDTH // CHANNELS
MANTISSA = 7
MODELS = ("uniform", "leverage")
# Each level adds one half bit per coordinate on average. The masks chosen
# at a previous level stay visible at the next level.
CHECKS = range(3 * GROUPS, MANTISSA * GROUPS + 1, GROUPS // 2)


@dataclass(frozen=True)
class ChannelPlanes:
    exponents: RowExponents
    signs: np.ndarray
    fractions: np.ndarray

    @classmethod
    def encode(cls, words):
        grouped = words.reshape(len(words), GROUPS, CHANNELS)
        signs = np.packbits(grouped >> 15, axis=-1, bitorder="little")[..., 0]
        fractions = np.empty((MANTISSA, GROUPS, len(words)), dtype=np.uint8)
        for bit in range(MANTISSA):
            fractions[bit] = np.packbits((grouped >> (MANTISSA - bit - 1)) & 1,
                                        axis=-1, bitorder="little")[..., 0].T
        return cls(RowExponents.encode(words), signs, fractions)

    def read_base(self, count):
        exponents, exceptions = self.exponents.read(count)
        fields = np.unpackbits(self.signs[:count], axis=-1, bitorder="little").astype(np.uint16)
        return exponents, exponents | (fields << 15), exceptions

    def extend(self, prefix, groups, widths):
        for group in groups:
            bit = widths[group]
            read = self.fractions[bit, group, :len(prefix)]
            component = np.unpackbits(read[:, None], axis=-1, bitorder="little").astype(np.uint16)
            shift = int(MANTISSA - bit - 1)
            prefix[:, group * CHANNELS:(group + 1) * CHANNELS] |= component << shift
            widths[group] += 1


def plane_order(query, exponents, method):
    if method == "uniform":
        return np.tile(np.arange(GROUPS), MANTISSA)
    # This is a priority heuristic. Only exact exponent fields already
    # read by both methods and the current queries affect the allocation.
    # The proof uses per-token score intervals after each actual read.
    amplitude = np.maximum(2.**-126, expand_bf16(exponents)).mean(axis=0)
    sensitivity = (np.abs(query) * amplitude).reshape(len(query), GROUPS, CHANNELS).sum(axis=2)
    worst = sensitivity.max(axis=0)
    priority = np.ldexp(worst[None, :], -np.arange(MANTISSA)[:, None])
    return np.argsort(-priority.ravel(), kind="stable") % GROUPS


def remaining_order(query, amplitudes, result, widths):
    """Prioritize unresolved heads using the current midpoint weights."""
    weights = result.mass_anchor
    probability = weights / np.maximum(weights.sum(axis=1, keepdims=True), np.finfo(np.float64).tiny)
    # This arithmetic only chooses reads. The numerical certificate still
    # depends on outward enclosures built from the bits actually read.
    sensitivity = (np.abs(query) * (probability[:, :-1] @ amplitudes)).reshape(len(query), GROUPS, CHANNELS)
    active = np.where(result.upper > TARGET, np.minimum(result.upper / TARGET, 8), 0)
    priority = (sensitivity.sum(axis=2) * active[:, None]).max(axis=0)
    bits = np.arange(MANTISSA)[:, None]
    remaining = np.where(bits >= widths[None, :], np.ldexp(priority[None, :], -bits), -np.inf)
    return np.argsort(-remaining.ravel(), kind="stable") % GROUPS


def certify(query, prefix, widths, local, values):
    unknown = (1 << np.repeat(MANTISSA - widths, CHANNELS)) - 1
    first = expand_bf16(prefix)
    last = expand_bf16(prefix | unknown.astype(np.uint16))
    low, high = np.minimum(first, last), np.maximum(first, last)
    corner_low, corner_high = box_scores(query, low, high)
    local_low, local_high = scores(query, local[None, :])
    interval = (np.column_stack((corner_low[0], local_low)), np.column_stack((corner_high[1], local_high)))
    return weight_certificate(*shifted_weights(interval, interval[1].max(axis=1)), values)


def scan(query, local, values, planes, count, method):
    exponents, prefix, exceptions = planes.read_base(count)
    order = plane_order(query, exponents, method)
    widths = np.zeros(GROUPS, dtype=np.int64)
    amplitudes = np.maximum(2.**-126, expand_bf16(exponents)) if method == "mass_weighted" else None
    progress = 0
    retry = False
    for level in CHECKS:
        selected = (remaining_order(query, amplitudes, result, widths)[:level - progress]
                    if progress and amplitudes is not None else order[progress:level])
        planes.extend(prefix, selected, widths)
        result = certify(query, prefix, widths, local, values)
        progress = level
        if np.all(result.upper <= TARGET):
            break
    else:
        retry = True
        keys = np.vstack((expand_bf16(prefix), local))
        result = weight_certificate(*exp_bounds(*scores_shifted_exact(query, keys)), values)
    # One byte per eight-coordinate sign group and per selected fraction
    # plane per token, plus row-relative exponent streams and 16 B header.
    streams = RowExponents.stream_lengths(count, exceptions) + [count * (WIDTH // 8)] + [count] * progress
    key_bytes = 16 + sum(streams)
    aligned = line_bytes(16, 128) + sum(line_bytes(size, 128) for size in streams)
    return result, dict(key_bytes=key_bytes, aligned_key_bytes=aligned,
                        logical_bytes=key_bytes + VALUE_BYTES * count + NORM_BYTES,
                        normalized_ceiling=float(result.upper.max()), mean_mantissa_bits=progress / GROUPS,
                        full_fraction=progress == GROUPS * MANTISSA, exact_retry=retry)


def replay(args, output):
    rows = []
    methods = (*MODELS, "mass_weighted") if args.mass_weighted else MODELS
    for folder, meta in prompts(args.traces, args.split):
        if args.prompt and meta["id"] not in args.prompt:
            continue
        paths = sorted(folder.glob("layer_*.npz"))
        paths = [path for path in paths if not args.layer or int(path.stem.split("_")[-1]) in args.layer]
        sample = sorted(range(len(paths) * 8), key=lambda i: sha256(f"{meta['id']}:{i}".encode()).digest())
        audit_slots = set(sample[:args.audit_per_prompt])
        for layer_index, path in enumerate(paths):
            layer = int(path.stem.split("_")[-1])
            with np.load(path, allow_pickle=False) as data:
                words, raw_values, query, positions = (data[name] for name in ("k", "v", "q", "query_positions"))
            if (positions.tolist() != meta["query_positions"] or words.shape != (meta["length"], 2, WIDTH)
                    or raw_values.shape != words.shape or query.shape != (4, 12, WIDTH)):
                raise ValueError(f"inconsistent group shape or history: {path}")
            for group in range(2):
                keys = np.ascontiguousarray(words[:, group])
                values = expand_bf16(raw_values[:, group])
                history = int(positions.max())
                planes = ChannelPlanes.encode(keys[:history])
                stream, norms = encode_values(values[:history])
                for slot, count in enumerate(map(int, positions)):
                    q = expand_bf16(query[slot, group * 6:(group + 1) * 6])
                    k = expand_bf16(keys[:count + 1])
                    v = values[:count + 1]
                    coded = Values.read(stream, norms[:, count], count, v[-1])
                    dense = independent_dense(q, k, v)
                    reference = (dense_reference_bounds(q, k, v)
                                 if 8 * layer_index + 4 * group + slot in audit_slots else None)
                    row = dict(prompt=meta["id"], workload=meta["workload"], layer=layer, group=group,
                               position=count, methods={})
                    for method in methods:
                        result, entry = scan(q, k[-1], coded, planes, count, method)
                        error = float(np.linalg.norm(result.output - dense, axis=1).max() / coded.cap_hi)
                        if np.any(result.upper > TARGET) or error > TARGET:
                            raise ArithmeticError(f"uncertified {method} result at {path}, {slot}, {group}")
                        if reference is not None:
                            _, checked = reference_error_bounds(result.output, reference)
                            if checked.max() > TARGET:
                                raise ArithmeticError("independent directed reference rejected certified result")
                            entry["directed_error_upper"] = float(checked.max())
                        entry["observed_error"] = error
                        row["methods"][method] = entry
                    output.write(json.dumps(row, allow_nan=False) + "\n")
                    rows.append(row)
        output.flush()
        print(f"{meta['id']}: {len(rows)} cumulative groups", flush=True)
    if not rows:
        raise ValueError("no eligible groups")
    return rows


def summarize(rows):
    result = {}
    for workload in sorted({row["workload"] for row in rows}):
        selected = [row for row in rows if row["workload"] == workload]
        result[workload] = {"groups": len(selected), "methods": {}}
        for method in selected[0]["methods"]:
            entries = [row["methods"][method] for row in selected]
            result[workload]["methods"][method] = dict(
                key_bytes_per_token=describe([e["key_bytes"] / r["position"] for e, r in zip(entries, selected)]),
                aligned_key_fraction=describe([e["aligned_key_bytes"] / (r["position"] * KEY_BYTES)
                                               for e, r in zip(entries, selected)]),
                dense_fraction=describe([e["logical_bytes"] / (r["position"] * 2 * KEY_BYTES)
                                         for e, r in zip(entries, selected)]),
                mean_mantissa_bits=describe([e["mean_mantissa_bits"] for e in entries]),
                full_fraction_groups=sum(e["full_fraction"] for e in entries),
                exact_retries=sum(e["exact_retry"] for e in entries),
                directed_audits=sum("directed_error_upper" in e for e in entries),
                max_normalized_ceiling=max(e["normalized_ceiling"] for e in entries),
                max_observed_error=max(e["observed_error"] for e in entries),
            )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("traces", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--prompt", action="append")
    parser.add_argument("--layer", action="append", type=int)
    parser.add_argument("--split", default="evaluation")
    parser.add_argument("--audit-per-prompt", type=int, default=1)
    parser.add_argument("--mass-weighted", action="store_true")
    args = parser.parse_args()
    with args.output.open("w") as output:
        rows = replay(args, output)
    args.summary.write_text(json.dumps(summarize(rows), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
