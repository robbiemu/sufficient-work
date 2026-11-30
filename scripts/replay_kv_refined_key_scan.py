#!/usr/bin/env python3
"""Replay certified BF16 key planes and exponent coding with fixed INT8 values."""

import argparse
from dataclasses import dataclass
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from kv_cert_intervals import (
    distance_upper,
    down,
    exp_bounds,
    norm_bounds,
    positive_sum_bounds,
    scores,
    scores_shifted_exact,
    sqrt_upper,
    up,
)
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from replay_kv_coded_value_scan import CodedRows, NORM_BYTES, WIDTH, quantize
from replay_kv_decoder_certificates import (
    EXTENT,
    TOLERANCE,
    f32_endpoint,
    independent_dense,
    load_layer,
    reduction_slack,
    rounded_residual,
    shifted_weights,
    widen_positive,
)
from replay_kv_decoder_headroom import expand_bf16
from summarize_kv_certificate_rows import describe, percentile


PLANE_BYTES = WIDTH // 8
BF16_BITS = tuple(range(15, -1, -1))
SIGN_FRACTION_BITS = (15, *range(6, -1, -1))
KEY_HEADER_BYTES = 16
VALUE_ROW_BYTES = WIDTH + 4
INT8_KEY_ROW_BYTES = WIDTH + 8
EXPONENT_ROW_BYTES = 1 + WIDTH + WIDTH // 2
TARGET = down(TOLERANCE)
VALUE_SCALE_FACTOR = up(sqrt_upper(float(WIDTH)) * (0.5 + 127 * 2.**-53))


def bf16_words(array):
    """Encode already-represented finite BF16 values without rounding."""
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        f32 = array.astype(np.float32)
    words = f32.view(np.uint32)
    if not np.isfinite(f32).all() or np.any(f32 != array) or np.any(words & 65535):
        raise ValueError("expected finite decoded BF16 values")
    return (words >> 16).astype(np.uint16)


@dataclass(frozen=True)
class KeyPlanes:
    """One chronological fixed-stride stream per selected BF16 bit."""

    planes: np.ndarray
    positions: tuple[int, ...] = BF16_BITS

    @classmethod
    def encode(cls, words, positions=BF16_BITS):
        capacity = ((len(words) + EXTENT - 1) // EXTENT) * EXTENT
        planes = np.zeros((len(positions), capacity, PLANE_BYTES), dtype=np.uint8)
        for plane, bit in enumerate(positions):
            planes[plane, :len(words)] = np.packbits((words >> bit) & 1, axis=1, bitorder="little")
        return cls(planes, positions)

    def read(self, first, last, rows):
        """Read the requested planes and rows into their positions in BF16 words."""
        packed = self.planes[first:last, rows, :]
        words = np.zeros((packed.shape[1], WIDTH), dtype=np.uint16)
        for plane in range(first, last):
            bits = np.unpackbits(packed[plane - first], axis=1, bitorder="little")
            words |= bits.astype(np.uint16) << self.positions[plane]
        return words


def key_box_scores(query, prefix_words, prefix_bits):
    # The two unsigned endpoints have the same sign and exponent. They
    # differ only in the unread fraction. Nonzero endpoints have ratio at
    # most two, except at subnormals, which are on an exact binary grid.
    # Their midpoint and half width are exactly representable in binary64.
    unread = np.uint16((1 << (16 - prefix_bits)) - 1)
    a = expand_bf16(prefix_words)
    b = expand_bf16(prefix_words | unread)
    mid = (a + b) * 0.5
    radius = np.abs(b - a) * 0.5
    low, high = scores(query, mid)
    _, deviation = scores(np.abs(query), radius)
    return down(low - deviation), up(high + deviation)


@dataclass(frozen=True)
class Int8Keys:
    """A duplicate INT8 sidecar plus original chronological BF16 key rows."""

    raw_words: np.ndarray
    codes: np.ndarray
    scales: np.ndarray
    radii: np.ndarray

    @classmethod
    def encode(cls, raw_words, keys):
        codes, scales = quantize(keys, np.abs(keys).max(axis=1), 8)
        decoded = np.multiply(codes, scales[:, None], dtype=np.float64)
        radii = f32_endpoint(distance_upper(keys, decoded), upper=True).astype("<f4")
        return cls(raw_words, codes, scales, radii)

    def intervals(self, count, query):
        radius = self.radii[:count]
        if not np.isfinite(radius).all():
            return None
        decoded = np.multiply(self.codes[:count], self.scales[:count, None], dtype=np.float64)
        low, high = scores(query, decoded)
        q_norm = norm_bounds(query)[1]
        deviation = up(up(q_norm[:, None] * radius) / down(np.sqrt(float(WIDTH))))
        return down(low - deviation), up(high + deviation)


@dataclass(frozen=True)
class RowExponents:
    """Lossless row-relative exponent nibbles with sequential escape bytes."""

    anchor: np.ndarray
    delta: np.ndarray
    escapes: np.ndarray

    @classmethod
    def encode(cls, words):
        exponent = ((words >> 7) & 255).astype(np.uint8)
        anchor = exponent.max(axis=1)
        # Anchor is the largest exponent in the same row, so the unsigned
        # differences are exact, including for exponent zero.
        difference = anchor[:, None] - exponent
        escape = difference >= 15
        fields = np.minimum(difference, 15)
        delta = fields[:, ::2] | (fields[:, 1::2] << 4)
        return cls(anchor, delta, exponent[escape])

    def read(self, count):
        fields = np.empty((count, WIDTH), dtype=np.uint8)
        delta = self.delta[:count]
        fields[:, ::2], fields[:, 1::2] = delta & 15, delta >> 4
        escape = fields == 15
        exceptions = int(escape.sum())
        # Escape positions follow from the nibbles. This read uses exactly
        # their chronological prefix, with no offset or position sidecar.
        exponent = self.anchor[:count, None] - fields
        exponent[escape] = self.escapes[:exceptions]
        return exponent.astype(np.uint16) << 7, exceptions

    @staticmethod
    def stream_lengths(count, exceptions):
        return [count, count * (WIDTH // 2), exceptions]


@dataclass(frozen=True)
class ExponentKeys:
    exponents: RowExponents
    sign_fraction: np.ndarray

    @classmethod
    def encode(cls, words, exponents=None):
        sign_fraction = (((words >> 8) & 128) | (words & 127)).astype(np.uint8)
        return cls(exponents if exponents is not None else RowExponents.encode(words), sign_fraction)

    def read(self, count):
        exponent_word, exceptions = self.exponents.read(count)
        sf = self.sign_fraction[:count].astype(np.uint16)
        words = ((sf & 128) << 8) | exponent_word | (sf & 127)
        return words, exceptions


@dataclass(frozen=True)
class HybridPlanes:
    """Exact row-relative exponents with separately readable sign and fraction bits."""

    exponents: RowExponents
    sign_fraction: KeyPlanes

    @classmethod
    def encode(cls, words, exponents=None):
        return cls(exponents if exponents is not None else RowExponents.encode(words),
                   KeyPlanes.encode(words, SIGN_FRACTION_BITS))

    def prefix(self, count, bits):
        exponent_word, exceptions = self.exponents.read(count)
        words = self.sign_fraction.read(0, bits - 8, slice(count)) | exponent_word
        return words, exceptions

    def suffix(self, bits, rows):
        return self.sign_fraction.read(bits - 8, 8, rows)


def encode_values(values):
    codes, scales = quantize(values, np.abs(values).max(axis=1), 8)
    lower, upper = norm_bounds(values)
    norm_snapshot = np.maximum.accumulate(np.c_[np.zeros(2), np.stack((lower, upper))], axis=1)
    return CodedRows(codes.ravel().view(np.uint8), scales), norm_snapshot


@dataclass(frozen=True)
class Values:
    decoded: np.ndarray
    decoded_norms: np.ndarray
    quant_radius: np.ndarray
    cap_lo: float
    cap_hi: float

    @classmethod
    def read(cls, stream, norm, count, current):
        local_lo, local_hi = norm_bounds(current)
        cap_lo, cap_hi = max(norm[0], local_lo), max(norm[1], local_hi)
        decoded = stream.values_for_query(count, current)
        scales = stream.scales[:count]
        # The scale is at least absmax/127. Binary64 division followed by
        # rint has coordinate error <= scale * (1/2 + 127 * 2^-53).
        # The current value is exact and contributes zero quantization error.
        quant_radius = np.r_[np.where(scales == 0, 0., up(scales * VALUE_SCALE_FACTOR)), 0.]
        return cls(decoded, norm_bounds(decoded)[1], quant_radius, cap_lo, cap_hi)


@dataclass(frozen=True)
class Certificate:
    output: np.ndarray
    upper: np.ndarray
    key_upper: np.ndarray
    value_upper: np.ndarray
    numeric_upper: np.ndarray
    mass_anchor: np.ndarray
    mass_radius: np.ndarray
    rough_distance: np.ndarray

    @classmethod
    def zero(cls, heads, width):
        bounds = np.zeros(heads)
        return cls(np.zeros((heads, width)), bounds, bounds, bounds, bounds, None, None, None)


def weight_certificate(low, high, values, *, center_limit=4.):
    """Enclose ||sum_i w_i(v_i-x)|| / (sum_i w_i * Vmax) for every head.

    An anchor m in each interval gives a computed x, with residual split
    into sum m_i(vhat_i-x), sum (w_i-m_i)(vhat_i-x), and
    sum w_i(v_i-vhat_i). Each term gets an outward bound before division.
    """
    if values.cap_hi == 0.:
        return Certificate.zero(len(low), values.decoded.shape[1])
    cap_lo = values.cap_lo
    decoded = values.decoded
    anchor = (low + high) * 0.5
    radius = np.maximum(0., up(np.maximum(anchor - low, high - anchor)))
    radius = np.where(low == high, 0., radius)
    den = anchor.sum(axis=1)
    num = anchor @ decoded
    output = np.divide(num, den[:, None], out=np.zeros_like(num), where=den[:, None] > 0)
    output_norm = norm_bounds(output)[1]
    z_lo = positive_sum_bounds(low, axis=1)[0]
    m_lo, m_hi = positive_sum_bounds(anchor, axis=1)
    slack, floor = reduction_slack(len(decoded), 0, WIDTH)

    def positive_dot(a, b):
        point = np.einsum("...t,t->...", a, b, optimize=False)
        return widen_positive(point, slack, floor)[1]

    def normalize(num_upper):
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            ratio = up(up(num_upper / z_lo) / cap_lo)
        return np.where((z_lo > 0) & (cap_lo > 0) & np.isfinite(ratio), ratio, np.inf)

    # The rounding of m is immaterial: m is the exact real represented by
    # that binary64 and we enclose both differences from the actual endpoints.
    # The only needed floating-point error bounds are for its reductions.
    den_error = np.maximum(up(den - m_lo), up(m_hi - den))
    num_error = up(up(values.decoded_norms.max() * up(slack * m_hi)) + floor)
    numeric = up(up(rounded_residual(num, den, output) + num_error) + up(den_error * output_norm))
    value_error = positive_dot(high, values.quant_radius)
    # The same quantization term also follows from a convex combination
    # of per-row bounds, which avoids dividing its loose mass upper bound
    # by a small lower denominator when the key intervals are still wide.
    value_upper = np.minimum(normalize(value_error), up(values.quant_radius.max() / cap_lo))
    key = up(positive_dot(radius, values.decoded_norms)
             + up(output_norm * positive_sum_bounds(radius, axis=1)[1]))

    def total():
        return np.minimum(normalize(up(up(numeric + key) + value_error)),
                          up(normalize(up(numeric + key)) + value_upper))

    before = total()
    # Tighten near the threshold using the coordinatewise absolute sum.
    # Its Euclidean norm can be smaller than the weighted sum of norms.
    near = np.flatnonzero((before > TARGET) & (before <= center_limit * TOLERANCE))
    if len(near):
        work = np.empty_like(decoded)
        for head in near:
            np.subtract(decoded, output[head], out=work)
            np.abs(work, out=work)
            np.nextafter(work, np.inf, out=work)
            component = widen_positive(radius[head] @ work, slack, floor)[1]
            key[head] = min(key[head], norm_bounds(component)[1])
    distance = values.decoded_norms[None, :] + output_norm[:, None]
    return Certificate(output, total(), normalize(key), value_upper, normalize(numeric),
                       anchor, radius, distance)


def line_bytes(length, line):
    return ((length + line - 1) // line) * line


@dataclass
class KeyRead:
    """Historical key payload and aligned demand, charging each fetch batch."""

    count: int
    prefix_bits: int
    is_int8: bool
    read: int = 0
    line64: int = 0
    line128: int = 0
    refined: int = 0
    passes: int = 0
    exponent_escape_bytes: int = 0

    def __post_init__(self):
        if self.prefix_bits == 16 and not self.is_int8:
            self.read = self.line64 = self.line128 = self.count * 2 * WIDTH
            return
        streams = (WIDTH, 4, 4) if self.is_int8 else (PLANE_BYTES,) * self.prefix_bits
        self.streams([self.count * stride for stride in streams])

    def streams(self, lengths):
        self.read = KEY_HEADER_BYTES + sum(lengths)
        self.line64 = 64 + sum(line_bytes(length, 64) for length in lengths)
        self.line128 = 128 + sum(line_bytes(length, 128) for length in lengths)

    def refine(self, rows):
        self.passes += 1
        self.refined += len(rows)
        if self.is_int8:
            fetched = len(rows) * 2 * WIDTH
            self.read += fetched
            self.line64 += fetched
            self.line128 += fetched
        else:
            suffix_bits = 16 - self.prefix_bits
            self.read += len(rows) * suffix_bits * PLANE_BYTES
            self.line64 += len(np.unique(rows // (64 // PLANE_BYTES))) * suffix_bits * 64
            self.line128 += len(np.unique(rows // (128 // PLANE_BYTES))) * suffix_bits * 128


def score_priority(certificate, starts, opened):
    """Rank unopened records by uncertainty, favoring heads that still fail."""
    gap = certificate.mass_radius[:, :-1] * certificate.rough_distance[:, :-1]
    record_gap = np.add.reduceat(gap, starts, axis=1)
    record_gap[:, opened] = 0.
    den = certificate.mass_anchor.sum(axis=1)
    priority = np.divide(record_gap, den[:, None], where=den[:, None] > 0,
                         out=np.zeros_like(record_gap))
    failed = certificate.upper > TARGET
    priority[~failed] = 0.
    return record_gap, priority.max(axis=0)


def refine_batch(certificate, starts, opened, count, block):
    record_gap, priority = score_priority(certificate, starts, opened)
    candidates = np.flatnonzero(~opened)
    order = candidates[np.argsort(-priority[candidates], kind="stable")]
    # Predict a rough first crossing, then recompute the certificate after
    # the opened intervals have been replaced. Selection never uses suffixes.
    key = certificate.key_upper
    excess = certificate.upper - 0.85 * TOLERANCE
    with np.errstate(divide="ignore", invalid="ignore"):
        fraction = np.clip(excess / key, 0.01, 0.95)
    fraction = np.where(certificate.upper > TARGET, np.where(np.isfinite(fraction), fraction, 0.5), 0.)
    cumulative = np.cumsum(record_gap[:, order], axis=1)
    goal = fraction * cumulative[:, -1]
    predicted = max(np.searchsorted(c, g) + 1 for c, g in zip(cumulative, goal))
    floor, ceiling = max(1, len(opened) // 256), max(1, (len(opened) + 3) // 4)
    selected = order[:min(max(predicted, floor), ceiling)]
    opened[selected] = True
    rows = (starts[selected, None] + np.arange(block)).ravel()
    return rows[rows < count]


@dataclass(frozen=True)
class Method:
    name: str
    bits: int = 16
    block: int = EXTENT
    key_codec: str = "raw"


def read_row(query, current_key, values, count, source, method):
    bits, block, codec = method.bits, method.block, method.key_codec
    is_int8 = codec == "int8"
    layered = codec in ("planes", "hybrid")
    read = KeyRead(count, bits, is_int8)
    if values.cap_hi == 0:
        read.read = read.line64 = read.line128 = 0
        return read, Certificate.zero(len(query), WIDTH), False

    if is_int8:
        words = np.zeros((count, WIDTH), dtype=np.uint16)
        first = source.intervals(count, query)
    elif codec == "row_exp4":
        words, exceptions = source.read(count)
        read.exponent_escape_bytes = exceptions
        read.streams(RowExponents.stream_lengths(count, exceptions) + [count * WIDTH])
        first = scores(query, expand_bf16(words))
    elif codec == "raw":
        words = source[:count]
        first = scores(query, expand_bf16(words))
    elif codec == "planes":
        words = source.read(0, bits, slice(count))
        first = key_box_scores(query, words, bits)
    else:
        words, exceptions = source.prefix(count, bits)
        read.exponent_escape_bytes = exceptions
        read.streams(RowExponents.stream_lengths(count, exceptions) + [count * PLANE_BYTES] * (bits - 8))
        first = key_box_scores(query, words, bits)
    local = scores(query, current_key[None, :])
    starts = np.arange(0, count, block)
    opened = np.zeros(len(starts), dtype=bool)
    interval = None if first is None else tuple(np.c_[a, b] for a, b in zip(first, local))

    while interval is not None:
        weight = shifted_weights(interval, interval[1].max(axis=1))
        certificate = weight_certificate(*weight, values)
        if np.all(certificate.upper <= TARGET):
            return read, certificate, False
        if (not layered and not is_int8) or opened.all():
            break
        rows = refine_batch(certificate, starts, opened, count, block)
        read.refine(rows)
        if is_int8:
            words[rows] = source.raw_words[rows]
        elif codec == "planes":
            words[rows] |= source.read(bits, 16, rows)
        else:
            words[rows] |= source.suffix(bits, rows)
        exact = scores(query, expand_bf16(words[rows]))
        interval[0][:, rows] = np.maximum(exact[0], interval[0][:, rows])
        interval[1][:, rows] = np.minimum(exact[1], interval[1][:, rows])

    if interval is None:
        # A BF16 input can have too large an INT8 radius for FP32 metadata.
        # Charge the sidecar scan and then the full raw scan in that case.
        read.refine(np.arange(count))
        words[:] = source.raw_words[:count]
    represented = np.vstack((expand_bf16(words), current_key))
    certificate = weight_certificate(*exp_bounds(*scores_shifted_exact(query, represented)), values)
    return read, certificate, True


def audit_group(query, keys, values, sources, stream, norm, methods, *, directed):
    count = len(keys) - 1
    fixed_values = Values.read(stream, norm, count, values[-1])

    @cache
    def dense_audit():
        return independent_dense(query, keys, values), np.linalg.norm(values, axis=1).max()

    @cache
    def exact_reference():
        return dense_reference_bounds(query, keys, values)

    entries = {}
    for method in methods:
        name = method.name
        ledger, certificate, retry = read_row(query, keys[-1], fixed_values, count,
                                             sources[method.key_codec], method)
        verified = bool(np.all(certificate.upper <= TARGET))
        certified_upper = float(certificate.upper.max()) if verified else None
        dense, scale = dense_audit()
        binary64_error = float((np.linalg.norm(certificate.output - dense, axis=1) / scale).max()) if scale else 0.
        error = binary64_error
        directed_upper = None
        if verified and (directed or retry or binary64_error > certified_upper + 1e-12):
            _, high = reference_error_bounds(certificate.output, exact_reference())
            directed_upper = float(high.max())
            if directed_upper > certified_upper:
                raise ArithmeticError(f"independent directed check exceeded the certificate for {name}")
            if binary64_error > certified_upper + 1e-12:
                error = directed_upper
        if verified and error > TOLERANCE:
            raise ArithmeticError(f"independent dense check exceeded tolerance for {name}")
        value_bytes = count * VALUE_ROW_BYTES if fixed_values.cap_hi > 0 else 0
        entries[name] = {
            "verified": verified, "certified_upper": certified_upper,
            "error": error if verified else None, "directed_error_upper": directed_upper,
            "key_error_upper": float(certificate.key_upper.max()) if verified else None,
            "value_error_upper": float(certificate.value_upper.max()) if verified else None,
            "numeric_error_upper": float(certificate.numeric_upper.max()) if verified else None,
            "refined_keys": ledger.refined, "refinement_batches": ledger.passes,
            "full_suffix_or_raw": ledger.refined == count and count > 0,
            "exact_integer_retry": retry, "key_bytes": ledger.read,
            "exponent_escape_bytes": ledger.exponent_escape_bytes,
            "key_aligned_64_bytes": ledger.line64, "key_aligned_128_bytes": ledger.line128,
            "value_bytes": value_bytes, "value_norm_bytes": NORM_BYTES,
            "logical_bytes": ledger.read + value_bytes + NORM_BYTES,
        }
    return {"history": count, "methods": entries}


def summarize(rows, bootstrap):
    by_workload = {}
    for workload in sorted({row["workload"] for row in rows}):
        selected = [row for row in rows if row["workload"] == workload]
        prompts = sorted({row["prompt"] for row in selected})
        clusters = [np.flatnonzero([row["prompt"] == p for row in selected]) for p in prompts]
        rng = np.random.default_rng(20261130)
        resamples = [np.concatenate([clusters[i] for i in draw])
                     for draw in rng.integers(len(prompts), size=(bootstrap, len(prompts)))]
        lengths = np.array([row["history"] for row in selected])
        methods = {}
        for method in selected[0]["methods"]:
            entries = [row["methods"][method] for row in selected]
            verified = [entry for entry in entries if entry["verified"]]
            key = np.array([entry["key_bytes"] for entry in entries]) / lengths
            sampled_p95 = [percentile(key[ix], 0.95) for ix in resamples]
            directed = [e["directed_error_upper"] for e in verified if e["directed_error_upper"] is not None]
            methods[method] = {
                "logical_key_bytes_per_token": describe(key),
                "prompt_clustered_p95_95_interval": (
                    [percentile(sampled_p95, 0.025), percentile(sampled_p95, 0.975)] if sampled_p95 else None),
                "key_aligned_64_bytes_per_token": describe([e["key_aligned_64_bytes"] / n for e, n in zip(entries, lengths)]),
                "key_aligned_128_bytes_per_token": describe([e["key_aligned_128_bytes"] / n for e, n in zip(entries, lengths)]),
                "logical_total_bytes_per_token": describe([e["logical_bytes"] / n for e, n in zip(entries, lengths)]),
                "exponent_escape_bytes_per_token": describe([e.get("exponent_escape_bytes", 0) / n
                                                             for e, n in zip(entries, lengths)]),
                "refined_fraction": describe([e["refined_keys"] / n for e, n in zip(entries, lengths)]),
                "refinement_batches": describe([e["refinement_batches"] for e in entries]),
                "groups_with_refinements": sum(e["refined_keys"] > 0 for e in entries),
                "groups_below_256_key_bytes": int((key < 256).sum()),
                "full_suffix_or_raw_groups": sum(e["full_suffix_or_raw"] for e in entries),
                "exact_integer_retry_groups": sum(e["exact_integer_retry"] for e in entries),
                "unverified_groups": len(entries) - len(verified),
                "max_certified_error_upper": max((e["certified_upper"] for e in verified), default=None),
                "max_key_error_upper": max((e["key_error_upper"] for e in verified), default=None),
                "max_value_error_upper": max((e["value_error_upper"] for e in verified), default=None),
                "max_numeric_error_upper": max((e["numeric_error_upper"] for e in verified), default=None),
                "max_observed_error": max((e["error"] for e in verified), default=None),
                "directed_groups": len(directed), "max_directed_error_upper": max(directed, default=None),
            }
        by_workload[workload] = {"groups": len(selected), "prompts": prompts, "methods": methods}
    return by_workload


def replay(args, methods, output):
    rows = []
    appends = {}
    for metadata in sorted(args.traces.glob("*/prompt.json")):
        prompt = json.loads(metadata.read_text())
        name = prompt["id"]
        if (prompt["split"] != args.split or prompt["nominal_history_length"] != args.nominal_history
                or (args.prompt and name not in args.prompt)):
            continue
        workload = prompt["workload"]
        paths = sorted(metadata.parent.glob("layer_*.npz"))
        paths = [path for path in paths if not args.layer or int(path.stem.split("_")[-1]) in args.layer]
        ranking = sorted(range(8 * len(paths)), key=lambda i: sha256(f"{name}:{i}".encode()).digest())
        sample = set(ranking[:args.audit_per_prompt])
        start = perf_counter()
        for layer_index, path in enumerate(paths):
            q, k, v, positions = load_layer(path)
            layer = int(path.stem.split("_")[-1])
            if (q.shape != (4, 12, WIDTH) or k.shape[1:] != (2, WIDTH) or v.shape != k.shape
                    or positions.tolist() != prompt["query_positions"] or len(k) != prompt["length"]):
                raise ValueError(f"trace shape or positions disagree with prompt metadata: {path}")
            last = int(positions.max())
            for group in range(2):
                words = bf16_words(k[:last, group])
                sources = {"raw": words}
                if not args.codec_only:
                    sources["planes"] = KeyPlanes.encode(words)
                if args.controls:
                    sources["int8"] = Int8Keys.encode(words, k[:last, group])
                if args.exponent_delta or args.codec_only or args.hybrid_exponents:
                    row_exponents = RowExponents.encode(words)
                if args.exponent_delta or args.codec_only:
                    exponent = ExponentKeys.encode(words, row_exponents)
                    if not np.array_equal(exponent.read(last)[0], words):
                        raise ArithmeticError(f"exponent stream lost a represented key in {path}")
                    sources["row_exp4"] = exponent
                if args.hybrid_exponents:
                    sources["hybrid"] = HybridPlanes.encode(words, row_exponents)
                value_stream, norms = encode_values(v[:last, group])
                appends[workload] = appends.get(workload, 0) + last
                for slot, position in enumerate(map(int, positions)):
                    query = q[slot, 6 * group:6 * (group + 1)]
                    index = 8 * layer_index + 4 * group + slot
                    row = audit_group(query, k[:position + 1, group], v[:position + 1, group], sources,
                                      value_stream, norms[:, position], methods, directed=index in sample)
                    row.update({"prompt": name, "workload": workload, "split": prompt["split"],
                                "layer": layer, "position": position, "group": group})
                    print(json.dumps(row, allow_nan=False), file=output)
                    rows.append(row)
        output.flush()
        print(f"{name}: {len(paths)} layers, {len(rows)} groups, {perf_counter() - start:.1f}s",
              file=sys.stderr, flush=True)
    if not rows:
        raise ValueError("no captured layers matched the requested stratum")
    return rows, appends


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("traces", type=Path)
    parser.add_argument("output", type=Path, help="per-group JSONL")
    parser.add_argument("--summary", type=Path)
    parser.add_argument("--prefix", action="append", type=int, choices=range(9, 16))
    parser.add_argument("--block", action="append", type=int, choices=(1, EXTENT))
    parser.add_argument("--controls", action="store_true", help="include fixed-value INT8+raw-key controls")
    parser.add_argument("--exponent-delta", action="store_true", help="include the lossless exponent-delta scan")
    parser.add_argument("--hybrid-exponents", action="store_true", help="prefix scans with losslessly coded exponents")
    parser.add_argument("--codec-only", action="store_true", help="run the exponent-delta and exact BF16 key scans")
    parser.add_argument("--prompt", action="append")
    parser.add_argument("--layer", action="append", type=int)
    parser.add_argument("--split", default="evaluation")
    parser.add_argument("--nominal-history", type=int, default=16384)
    parser.add_argument("--audit-per-prompt", type=int, default=1)
    parser.add_argument("--bootstrap", type=int, default=2048)
    args = parser.parse_args()
    if min(args.audit_per_prompt, args.bootstrap) < 0:
        parser.error("audit and bootstrap counts must be nonnegative")
    blocks = sorted(set(args.block or [1, EXTENT]))
    prefixes = sorted(set(args.prefix or [11, 12, 13, 14, 15]))
    methods = [Method("exact_bf16_fixed_int8_values")]
    if not args.codec_only:
        methods += [Method(f"bf16_prefix_{bits}_block_{block}", bits, block, "planes")
                    for bits in prefixes for block in blocks]
    if args.controls:
        methods += [Method(f"int8_raw_block_{block}", block=block, key_codec="int8") for block in blocks]
    if args.exponent_delta or args.codec_only:
        methods.append(Method("bf16_row_exp_delta_4", key_codec="row_exp4"))
    if args.hybrid_exponents:
        methods += [Method(f"bf16_exp_delta_prefix_{bits}_block_{block}", bits, block, "hybrid")
                    for bits in prefixes for block in blocks]
    with args.output.open("w") as output:
        rows, appends = replay(args, methods, output)
    panels = summarize(rows, args.bootstrap) if args.summary else None
    if panels is not None:
        report = {
            "tolerance": TOLERANCE, "split": args.split, "nominal_history": args.nominal_history,
            "percentiles": "Sample median and nearest-rank p95",
            "bootstrap_draws": args.bootstrap, "bootstrap_seed": 20261130,
            "scope": ("Frozen finite BF16 Q/K/V with six query heads per KV head, width 128. "
                      "Current key and value are exact and local. All other values use the same fixed INT8 stream."),
            "byte_model": {
                "baseline_historical_key_bytes_per_token": 2 * WIDTH,
                "compressed_key_descriptor_bytes_per_group": KEY_HEADER_BYTES,
                "compressed_key_descriptor": "Packed region base, row capacity and initialized row count.",
                "value_bytes_per_token": VALUE_ROW_BYTES, "value_norm_bytes_per_group": NORM_BYTES,
                "bf16_planes": ("16 separate chronological packed bit planes ordered from sign to low fraction, "
                                "each with the same 128-token-padded stride. "
                                "Masks and record addresses follow from history and fixed strides."),
                "prefix_bytes_per_bit_per_token": PLANE_BYTES,
                "int8_key_sidecar_bytes_per_token": INT8_KEY_ROW_BYTES,
                "int8_raw_key_bytes_per_refined_token": 2 * WIDTH,
                "exponent_delta_bytes_per_token_before_escapes": EXPONENT_ROW_BYTES,
                "exponent_delta_escapes": ("One byte per exponent at least 15 below its row maximum. "
                                           "The scan reads row maxima, sign/fraction bytes, packed nibbles "
                                           "and the implied chronological escape bytes."),
                "hybrid_prefix_bytes_per_token_before_escapes": (
                    "65 B for exponents plus 16 B per sign or fraction bit read. "
                    "The same prefix words, suffix words, and output follow as with raw BF16 planes."),
                "aligned_demand": ("64- and 128-byte aligned streams; round each stream scan and selected "
                                   "suffix batch up to the lines it touches. The descriptor occupies one line. "
                                   "Scratch, kernel latency, allocation, and measured traffic are outside this model."),
                "retry": ("Prefix words and opened suffix words are retained in replay scratch. "
                          "Exact integer-dot retries reuse those keys after a full read."),
            },
            "append_ledger": {
                "historical_appended_rows": appends,
                "bf16_plane_payload_bytes_per_key": 2 * WIDTH,
                "bf16_plane_append": ("One bit split and 16 fixed-size lane-mask stores per row. "
                                      "No fit, per-row metadata, lookup index, sealing, or re-encode."),
                "plane_capacity_padding_max_tokens_per_kv_stream": EXTENT - 1,
                "int8_control_payload_bytes_per_key": 2 * WIDTH + INT8_KEY_ROW_BYTES,
                "int8_control_append": ("Preserve raw BF16, calculate absmax and directed FP32 scale, "
                                        "round signed codes, bound the residual norm for FP32 radius."),
                "exponent_delta_append": ("Find the row maximum biased exponent, split sign/fraction, "
                                          "pack exponent deltas into nibbles and append escape exponents. "
                                          "Construction and subsequent appends use the same per-row routine."),
                "hybrid_append": ("The exponent streams match the exact exponent codec. "
                                  "Eight 16-byte packed sign/fraction plane stores replace the 128-byte row store."),
                "fixed_value_append": ("Calculate absmax and directed FP32 scale, round 128 signed codes, "
                                       "and update a running pair of binary64 endpoints for the peak raw norm."),
            },
            "directed_audit": ("Independent binary64 dense comparison on every group. Each prompt also gets "
                               "deterministic independent exact-integer and directed Decimal dense checks, "
                               "plus checks for exact integer retries or a binary64 comparison above its certificate."),
            "workloads": panels,
        }
        args.summary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
