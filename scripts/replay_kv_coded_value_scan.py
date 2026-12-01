#!/usr/bin/env python3
"""Replay full BF16 key scans with packed historical values and an exact local pair."""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from kv_cert_intervals import (
    distance_upper,
    down,
    exp_bounds,
    norm_bounds,
    positive_sum_bounds,
    scores,
    scores_shifted_exact,
    up,
)
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from replay_kv_decoder_certificates import (
    EXTENT,
    TOLERANCE,
    bound_retained,
    independent_dense,
    load_layer,
    reduction_slack,
    shifted_weights,
)
from summarize_kv_certificate_rows import describe


WIDTH = 128
WIDTHS = (4, 6, 8)
NORM_BYTES = 16  # Two binary64 endpoints, including norms too large for binary32.
VALUE_BUDGET = 0.045
NUMERIC_BUDGET = 0.005
ADAPTIVE = "adaptive_4_6_8"
RECORDS = "adaptive_4_6_8_records_128"
FIXED_FACTOR_SQUARED = WIDTH * (
    ((1 + Fraction(1, 2**23)) / 127 + Fraction(1, 2**16))
    * (Fraction(1, 2) + Fraction(127, 2**53))
) ** 2
if (FIXED_FACTOR_SQUARED >= Fraction(str(VALUE_BUDGET)) ** 2
        or Fraction(str(VALUE_BUDGET)) + Fraction(str(NUMERIC_BUDGET)) > Fraction(str(TOLERANCE))):
    raise ArithmeticError("the value and arithmetic budgets do not support the target tolerance")


def quantize(values, peak, bits):
    limit = (1 << (bits - 1)) - 1
    # Choose the binary32 ceiling of peak/limit. The comparison is exact
    # because the product of a binary32 scale with limit fits in binary64.
    scales = (peak / limit).astype("<f4")
    below = scales.astype(np.float64) * limit < peak
    scales[below] = np.nextafter(scales[below], np.float32(np.inf))
    if np.any(scales.astype(np.float64) * limit < peak):
        raise ArithmeticError("stored scales do not cover BF16 row peaks")
    quotient = np.divide(values, scales[:, None], out=np.zeros_like(values),
                         where=scales[:, None] > 0)
    return np.clip(np.rint(quotient), -limit, limit).astype(np.int8), scales


def pack(codes, bits):
    """Store signed two's complement fields, low bits first within each byte."""
    if bits == 8:
        return codes.view(np.uint8)
    fields = codes.view(np.uint8) & np.uint8((1 << bits) - 1)
    if bits == 4:
        return fields[:, ::2] | (fields[:, 1::2] << 4)
    a, b, c, d = fields.reshape(len(codes), WIDTH // 4, 4).transpose(2, 0, 1)
    return np.stack((a | (b << 6), (b >> 2) | (c << 4), (c >> 4) | (d << 2)),
                    axis=2).reshape(len(codes), WIDTH * bits // 8)


def unpack(packed, bits):
    if bits == 8:
        return packed.view(np.int8)
    fields = np.empty((len(packed), WIDTH), dtype=np.uint8)
    if bits == 4:
        fields[:, ::2], fields[:, 1::2] = packed & 15, packed >> 4
    else:
        a, b, c = packed.reshape(len(packed), WIDTH // 4, 3).transpose(2, 0, 1)
        fields[:, ::4] = a & 63
        fields[:, 1::4] = (a >> 6) | ((b & 15) << 2)
        fields[:, 2::4] = (b >> 4) | ((c & 3) << 4)
        fields[:, 3::4] = c >> 2
    sign = np.uint8(1 << (bits - 1))
    return (fields ^ sign).astype(np.int8) - np.int8(sign)


def payload_starts(tags):
    sizes = tags * (WIDTH // 8)
    return np.cumsum(sizes, dtype=np.intp) - sizes


def record_width_counts(tags):
    starts = np.arange(0, len(tags), EXTENT)
    widths = np.maximum.reduceat(tags, starts)
    sizes = np.diff(np.r_[starts, len(tags)])
    return {bits: int(sizes[widths == bits].sum()) for bits in WIDTHS}


@dataclass(frozen=True)
class CodedRows:
    payload: np.ndarray
    scales: np.ndarray
    tags: np.ndarray | None = None

    def values_for_query(self, count, current_value):
        if self.tags is None:
            codes = self.payload[:count * WIDTH].view(np.int8).reshape(count, WIDTH)
        else:
            tags = self.tags[:count]
            offsets = payload_starts(tags)
            codes = np.empty((count, WIDTH), dtype=np.int8)
            for bits in WIDTHS:
                rows = tags == bits
                indices = offsets[rows, None] + np.arange(WIDTH * bits // 8)
                codes[rows] = unpack(self.payload[indices], bits)
        result = np.empty((count + 1, WIDTH), dtype=np.float64)
        # Each promoted binary32 scale times a signed byte is exact in binary64.
        np.multiply(codes, self.scales[:count, None], dtype=np.float64, out=result[:-1])
        result[-1] = current_value
        return result

    def counts(self, count):
        if self.tags is None:
            return {4: 0, 6: 0, 8: count}
        counts = np.bincount(self.tags[:count], minlength=9)
        return {bits: int(counts[bits]) for bits in WIDTHS}


def encode(values):
    """Batch linear chronological appends, retaining replay-only snapshots of the norm."""
    if values.ndim != 2 or values.shape[1] != WIDTH:
        raise ValueError("expected token-major width-128 values")
    with np.errstate(over="ignore", invalid="ignore"):
        bf16 = values.astype(np.float32)
    if (not np.all(np.isfinite(bf16)) or np.any(bf16 != values)
            or np.any(bf16.view(np.uint32) & 65535)):
        raise ValueError("constructor requires finite decoded BF16 values")
    del bf16
    values = np.asarray(values, dtype=np.float64)
    peak = np.abs(values).max(axis=1)
    lo, hi = norm_bounds(values)
    prefix = np.maximum.accumulate(np.concatenate((np.zeros((2, 1)), [lo, hi]), axis=1), axis=1)
    budget = np.maximum(0., down(down(VALUE_BUDGET) * prefix[0, 1:]))

    # For nonzero BF16 peak A >= 2^-133, the upward binary32 scale obeys
    # alpha/A <= (1 + 2^-23)/127 + 2^-16, even if alpha is subnormal.
    # Binary64 division followed by rint incurs coordinate error at most
    # alpha * (1/2 + 127 * 2^-53). Clipping stays within the representable range.
    # The Euclidean factor uses A <= ||v|| and sqrt(WIDTH) coordinates.
    fixed_codes, fixed_scales = quantize(values, peak, 8)
    fixed = CodedRows(pack(fixed_codes, 8).ravel(), fixed_scales)

    tags = np.full(len(values), 8, dtype=np.uint8)
    scales = np.empty(len(values), dtype="<f4")
    blocks = {}
    pending = np.arange(len(values))
    for bits in (4, 6):
        source = values[pending]
        codes, trial_scales = quantize(source, peak[pending], bits)
        decoded = np.multiply(codes, trial_scales[:, None], dtype=np.float64)
        passes = distance_upper(source, decoded) <= budget[pending]
        accepted = pending[passes]
        blocks[bits] = pack(codes[passes], bits)
        tags[accepted], scales[accepted] = bits, trial_scales[passes]
        pending = pending[~passes]
    # Width 8 satisfies the certificate by the fixed per-row proof.
    blocks[8], scales[pending] = pack(fixed_codes[pending], 8), fixed_scales[pending]
    payload = np.empty(sum(block.size for block in blocks.values()), dtype=np.uint8)
    offsets = payload_starts(tags)
    for bits, block in blocks.items():
        indices = offsets[tags == bits, None] + np.arange(WIDTH * bits // 8)
        payload[indices] = block
    return {"fixed_int8": fixed, ADAPTIVE: CodedRows(payload, scales, tags)}, prefix


def evaluate_group(query, keys, current_value, streams, historical_norm):
    """Certify and emit binary64 outputs from the stored format and current pair.

    Every represented row differs from its original by at most VALUE_BUDGET
    times the current global norm. Exact-key softmax is a convex combination,
    so the same bound covers the ideal attention output on decoded values.
    The numerical interval bounds the remaining error of the emitted vector.
    """
    local_lo, local_hi = norm_bounds(current_value)
    cap_lo = max(historical_norm[0], local_lo)
    cap_hi = max(historical_norm[1], local_hi)
    count = len(keys) - 1
    if cap_hi == 0:
        # The constructor encodes every zero exactly. The global upper bound
        # verifies zero output without relying on the numerical softmax.
        return {name: (np.zeros((len(query), WIDTH)), 0., False) for name in streams}
    decoded_cap = up(cap_hi + up(up(VALUE_BUDGET) * cap_hi))
    slack, floor = reduction_slack(len(keys), 0, WIDTH)
    interval = scores(query, keys)

    @cache
    def mass_data(exact_shift):
        if exact_shift:
            lo, hi = exp_bounds(*scores_shifted_exact(query, keys))
        else:
            lo, hi = shifted_weights(interval, interval[1].max(axis=1))
        return (lo, lo.sum(axis=1), positive_sum_bounds(lo, axis=1)[0],
                positive_sum_bounds(hi, axis=1)[1])

    result = {}
    for name, stream in streams.items():
        decoded = stream.values_for_query(count, current_value)
        result[name] = None, None, True
        for exact_shift in (False, True):
            lo, den, z_lo, z_hi = mass_data(exact_shift)
            if np.any(z_lo <= 0) or cap_lo <= 0:
                continue
            retained = bound_retained(lo @ decoded, den, z_lo, z_hi, decoded_cap, slack, floor)
            with np.errstate(over="ignore", invalid="ignore"):
                numeric = up(up(retained.residual_upper / z_lo) / cap_lo).max()
            if numeric <= down(NUMERIC_BUDGET) and np.all(np.isfinite(retained.output)):
                result[name] = retained.output, float(numeric), exact_shift
                break
    return result


def audit_group(query, keys, raw_values, streams, historical_norm, *, directed):
    count = len(keys) - 1
    outputs = evaluate_group(query, keys, raw_values[-1], streams, historical_norm)
    dense = independent_dense(query, keys, raw_values)
    scale = np.linalg.norm(raw_values, axis=1).max()
    zero_cap = historical_norm[1] == 0. and not np.any(raw_values[-1])

    @cache
    def exact_reference():
        return dense_reference_bounds(query, keys, raw_values)

    methods = {}
    for name, (output, numeric, retry) in outputs.items():
        verified = output is not None
        error = binary64_error = certified_upper = directed_upper = None
        if verified:
            certified_upper = 0. if scale == 0 else float(up(up(VALUE_BUDGET) + numeric))
            binary64_error = float((np.linalg.norm(output - dense, axis=1) / scale).max()) if scale else 0.
            error = binary64_error
            if directed or retry or error > certified_upper + 1e-12:
                _, high = reference_error_bounds(output, exact_reference())
                directed_upper = float(high.max())
                if directed_upper > down(TOLERANCE) or directed_upper > certified_upper:
                    raise ArithmeticError(f"independent dense enclosure failed for {name}: {directed_upper}")
                if error > certified_upper + 1e-12:
                    error = directed_upper
        stream = streams[name]
        width_counts = stream.counts(count)
        key_scans = 0 if zero_cap else 1 + int(retry)
        code_bytes = sum(WIDTH * bits // 8 * rows for bits, rows in width_counts.items()) if key_scans else 0
        scale_bytes = count * stream.scales.itemsize if key_scans else 0
        tag_bytes = count if key_scans and stream.tags is not None else 0
        key_bytes = key_scans * count * 2 * keys.shape[1]
        methods[name] = {
            "verified": verified, "error": error, "certified_upper": certified_upper,
            "binary64_dense_error": binary64_error,
            "directed_error_upper": directed_upper, "numeric_error_upper": numeric,
            "exact_shift_retry": retry, "width_rows": width_counts,
            "tokens": count, "extents": (count + EXTENT - 1) // EXTENT,
            "dense_completion": False, "key_scans": key_scans, "key_bytes": key_bytes,
            "value_bytes": code_bytes + scale_bytes + tag_bytes,
            "code_bytes": code_bytes, "scale_bytes": scale_bytes, "tag_bytes": tag_bytes,
            "norm_bytes": NORM_BYTES,
            "logical_bytes": key_bytes + code_bytes + scale_bytes + tag_bytes + NORM_BYTES,
        }
    # A modeled alternate layout. Sign extension keeps every code intact.
    adaptive = methods[ADAPTIVE]
    record_counts = record_width_counts(streams[ADAPTIVE].tags[:count])
    code_bytes = (sum(WIDTH * bits // 8 * rows for bits, rows in record_counts.items())
                  if adaptive["key_scans"] else 0)
    tag_bytes = adaptive["extents"] if adaptive["key_scans"] else 0
    value_bytes = code_bytes + adaptive["scale_bytes"] + tag_bytes
    methods[RECORDS] = {
        **adaptive, "width_rows": record_counts, "code_bytes": code_bytes, "tag_bytes": tag_bytes,
        "value_bytes": value_bytes, "logical_bytes": adaptive["key_bytes"] + value_bytes + NORM_BYTES,
    }
    return {
        "history": count, "dense_bytes": count * 2 * (keys.shape[1] + WIDTH),
        "methods": methods,
    }


def summarize(rows, append_counts):
    report = {}
    for workload in sorted({row["workload"] for row in rows} | {"all"}):
        panel = [row for row in rows if workload in ("all", row["workload"])]
        appended = sum((counts for name, counts in append_counts.items()
                        if workload in ("all", name)), np.zeros((2, 9), dtype=np.int64))
        total = int(appended[0].sum())
        data = {"groups": len(panel), "prompts": len({row["prompt"] for row in panel}),
                "append_rows": total, "methods": {}}
        for name in panel[0]["methods"]:
            entries = [row["methods"][name] for row in panel]
            widths = {8: total} if name == "fixed_int8" else {bits: int(appended[0, bits]) for bits in WIDTHS}
            stored = {bits: int(appended[1, bits]) for bits in WIDTHS} if name == RECORDS else widths
            trials = {8: total} if name == "fixed_int8" else {
                4: total, 6: widths[6] + widths[8], 8: widths[8]}
            certs = [item["numeric_error_upper"] for item in entries if item["verified"]]
            directed = [item["directed_error_upper"] for item in entries
                        if item["directed_error_upper"] is not None]
            data["methods"][name] = {
                "logical_bytes": describe([item["logical_bytes"] for item in entries]),
                "fraction_of_dense": describe([item["logical_bytes"] / row["dense_bytes"]
                                               for item, row in zip(entries, panel)]),
                "unverified_groups": sum(not item["verified"] for item in entries),
                "exact_shift_retries": sum(item["exact_shift_retry"] for item in entries),
                "max_observed_error": max((item["error"] for item in entries if item["verified"]), default=None),
                "max_numeric_error_bound": max(certs, default=None),
                "directed_groups": len(directed), "max_directed_error_bound": max(directed, default=None),
                "append_width_rows": widths, "append_trials_by_width": trials,
                "stored_width_rows": stored,
                "mean_append_trials_per_row": sum(trials.values()) / total,
            }
        report[workload] = data
    return report


def replay(args, output):
    rows = []
    append_counts = {}
    for meta_path in sorted(args.traces.glob("*/prompt.json")):
        prompt = json.loads(meta_path.read_text())
        if ((args.prompt and prompt["id"] not in args.prompt)
                or prompt["nominal_history_length"] != args.nominal_history
                or prompt["split"] != args.split):
            continue
        paths = sorted(meta_path.parent.glob("layer_*.npz"))
        paths = [path for path in paths if not args.layer or int(path.stem.split("_")[-1]) in args.layer]
        if not paths:
            continue
        group_total = 8 * len(paths)
        # Choose reproducible groups without consulting output errors.
        ranking = sorted(range(group_total), key=lambda i: sha256(f"{prompt['id']}:{i}".encode()).digest())
        sample = set(ranking[:args.audit_per_prompt])
        workload = prompt["workload"]
        appended = append_counts.setdefault(workload, np.zeros((2, 9), dtype=np.int64))
        for layer_index, path in enumerate(paths):
            q, k, v, positions = load_layer(path)
            if (q.shape != (4, 12, WIDTH) or k.shape[1:] != (2, WIDTH) or v.shape != k.shape
                    or positions.tolist() != prompt["query_positions"] or len(k) != prompt["length"]):
                raise ValueError(f"trace shape or positions disagree with prompt metadata: {path}")
            layer = int(path.stem.split("_")[-1])
            last_history = int(positions.max())
            for group in range(2):
                streams, prefix = encode(v[:last_history, group])
                tags = streams[ADAPTIVE].tags
                appended[0] += np.bincount(tags, minlength=9)
                for bits, slots in record_width_counts(tags).items():
                    appended[1, bits] += slots
                for slot, position in enumerate(map(int, positions)):
                    index = 8 * layer_index + 4 * group + slot
                    query = q[slot, 6 * group:6 * (group + 1)]
                    row = audit_group(query, k[:position + 1, group], v[:position + 1, group],
                                      streams, prefix[:, position], directed=index in sample)
                    row.update({"prompt": prompt["id"], "workload": workload, "split": prompt["split"],
                                "position": position, "layer": layer, "group": group})
                    print(json.dumps(row, allow_nan=False), file=output)
                    rows.append(row)
        output.flush()
        print(f"{prompt['id']}: {len(paths)} layers, {len(rows)} cumulative groups", file=sys.stderr, flush=True)
    if not rows:
        raise ValueError("no captured layers matched the requested stratum")
    return rows, append_counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("traces", type=Path)
    parser.add_argument("output", type=Path, help="per-group JSONL")
    parser.add_argument("--summary", type=Path)
    parser.add_argument("--prompt", action="append")
    parser.add_argument("--layer", action="append", type=int)
    parser.add_argument("--split", default="evaluation")
    parser.add_argument("--nominal-history", type=int, default=16384)
    parser.add_argument("--audit-per-prompt", type=int, default=1)
    args = parser.parse_args()
    if args.audit_per_prompt < 0:
        parser.error("--audit-per-prompt must be nonnegative")
    with args.output.open("w") as output:
        rows, appended = replay(args, output)
    panels = summarize(rows, appended)
    if args.summary:
        report = {
            "scope": ("Offline replay of append-only coded historical values and exact represented BF16 keys. "
                      "The current pair is local and exact."),
            "tolerance": TOLERANCE, "value_budget": VALUE_BUDGET, "numeric_budget": NUMERIC_BUDGET,
            "fixed_value_factor": float(FIXED_FACTOR_SQUARED) ** 0.5,
            "byte_model": {
                "key_bytes_per_token": 2 * WIDTH, "value_scale_bytes_per_token": 4,
                "adaptive_tag_bytes_per_token": 1, "norm_bytes_per_group": NORM_BYTES,
                "fixed_code_bytes_per_token": WIDTH,
                "adaptive_code_bytes_per_token": {bits: WIDTH * bits // 8 for bits in WIDTHS},
                "streams": ("Packed code payload, chronological binary32 scales, and chronological adaptive "
                            "byte tags. A sequential reader derives payload lengths from the tags."),
                "adaptive_128_token_records": (
                    "Modeled layout with one byte tag for the widest selected code in each record, including "
                    "the visible tail. Each signed code is sign-extended to that width and keeps its original "
                    "scale. The same decoded rows and certificate apply. Fixed-width record construction can "
                    "stage up to one open record until sealing."
                ),
                "read_ledger": (
                    "One shared historical K/V scan per six-query-head KV group, plus one binary64 norm pair. "
                    "An exact-shift retry rereads the keys and reuses the decoded values. A zero-cap shortcut reads "
                    "only the norm pair. The ledger covers logical reads. Physical traffic requires a kernel measurement."
                ),
                "append_ledger": (
                    "Each method computes the row norm enclosure and absmax, updates the two prefix maxima, "
                    "and writes its final code and scale. Adaptive also writes the tag, tries 4 then 6 with a "
                    "directed residual check when reached, and uses the fixed theorem at 8. Append counts "
                    "cover each row once through the last historical snapshot."
                ),
            },
            "directed_audit": ("Deterministic prompt-stratified exact-integer and directed Decimal dense checks, "
                               "also triggered by a numerical retry or an inconclusive binary64 dense comparison."),
            "percentiles": "sample median and nearest-rank p95", "panels": panels,
        }
        args.summary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return int(any(method["unverified_groups"] for method in panels["all"]["methods"].values()))


if __name__ == "__main__":
    sys.exit(main())
