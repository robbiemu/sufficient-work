#!/usr/bin/env python3
"""Check the integer synthesis, fallback and replay of the four serialized streams."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import distance_upper, norm_bounds
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_lattice_finite import KINDS, bf16_units, nearest_block, scale_fields
from kv_selective_lattice_points import library, represented_rows
from kv_trace_provenance import cohort_manifest
from replay_kv_adaptive_rank_values import eligible
from replay_kv_channel_rank_suffix import append_stream
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lattice_finite_groups import load_trace
from replay_kv_refined_key_scan import Values
from replay_kv_selective_lattice import (
    ARTIFACTS, LATTICE_FACTOR, digest, index, joint, lattice_scales, packed_lattice, panels,
    precision_output, scalar_stream, source_rows, stream_name,
)


def to_words(values):
    as_float = np.asarray(values, dtype=np.float32)
    return (as_float.view(np.uint32) >> 16).astype(np.uint16)


def grid_ties(path):
    # Choose known common scales and BF16 coordinates so quarter-lattice
    # targets include exact half-integers, integers and adjacent residues.
    rng = np.random.default_rng(28600)
    source = 111. * np.array([-4., -2., -1., 0., 1., 2., 4.])
    words = to_words(rng.choice(source, (12, 128)))
    words[0] = to_words(np.full(128, 111.))
    codes = np.array([1 + 128 * (140 + e) for e in (7, 4, 5, 6, 7, 8, 9, 5, 6, 7, 8, 9)],
                     dtype=np.uint16)
    points, fallback = np.empty_like(words, dtype=np.int16), np.zeros(len(words), dtype=np.uint8)
    library(path).represented_points(words, codes, len(words), points, fallback)
    if np.any(fallback):
        raise ArithmeticError("the fixed-scale tie fixtures should exercise native comparisons")
    blocks = 0
    for row, code, native in zip(words, codes, points, strict=True):
        m, e = scale_fields(int(code))
        shift = -118 - e
        target = [bf16_units(w) << max(shift, 0) for w in row]
        denominator = 111 * m << max(-shift, 0)
        for start, kind in zip(range(0, 128, 24), KINDS, strict=True):
            ref = nearest_block(target[start:start + 24], denominator, kind, exhaustive=True)
            if not np.array_equal(ref, native[start:start + len(ref)]):
                raise ArithmeticError("native tie choice differs from exhaustive residue enumeration")
            blocks += 1
    return {"rows": len(words), "blocks_vs_exhaustive_reference": blocks,
            "coordinates_sha256": digest(points.astype("<i2").tobytes())}


def extreme_rows(path):
    rng = np.random.default_rng(3890)
    rows = np.zeros((14, 128), dtype=np.uint16)
    for i, val in enumerate((1, 127, 128, 255, 0x3f80, 0x7f7f), 1):
        rows[i, 0] = val
    rows[7] = 0x8000  # all negative zeros
    rows[8, ::2], rows[8, 1::2] = 0x7f7f, 0xff7f
    rows[9, :3] = [0x7f7f, 1, 0x8001]
    rows[10, :5] = [1, 0x8001, 2, 3, 1]
    rows[11] = rng.integers(1, 255, size=128, dtype=np.uint16)
    rows[12] = rng.integers(0x3c00, 0x3f80, size=128, dtype=np.uint16)
    rows[13] = rows[12] | 0x8000
    raw = expand_bf16(rows)
    lo, hi = norm_bounds(raw)
    direct, codes, info = represented_rows(rows, lo, hi, path, index, "extreme-audit")
    packed, stored_codes, _ = packed_lattice(rows)
    if not np.array_equal(stored_codes, codes) or not np.array_equal(packed, direct):
        raise ArithmeticError("noncanonical result on an extreme finite BF16 row")
    if not info["full_integer_fallback_rows"] or not info["ambiguous_scale_checks"]:
        raise ArithmeticError("the arbitrary-integer and ambiguous-scale branches require coverage")
    scalar, radius, _, _ = scalar_stream(raw)
    if np.any(distance_upper(raw, scalar) > radius):
        raise ArithmeticError("scalar radius fails on an extreme fixture")
    for row, v, code in zip(rows, direct, codes, strict=True):
        acc = sum((Fraction(bf16_units(w), 1 << 133) - Fraction.from_float(float(x))) ** 2
                  for w, x in zip(row, v, strict=True))
        scale = Fraction.from_float(float(lattice_scales(np.array([code]))[0]))
        if acc > 11 * Fraction(111, 8192) ** 2 * scale ** 2:
            raise ArithmeticError("exact row residual exceeds the scale-only covering theorem")
    return {field: info[field] for field in ("rows", "full_integer_fallback_rows", "ambiguous_scale_checks")}


def completion():
    rng = np.random.default_rng(4479)
    n = 130
    words = to_words(rng.choice([-2., -1., 0., 1., 2.], size=(n + 1, 128)))
    raw = np.zeros((n + 1, 128), dtype=np.uint16)
    signs = rng.integers(0, 2, size=raw.shape, dtype=np.uint16) << 15
    raw[:] = signs | rng.integers(1, 8, size=raw.shape, dtype=np.uint16)
    raw = expand_bf16(raw)
    query = expand_bf16(to_words(rng.choice([-3., -1., 0., 1., 3.], size=(6, 128))))
    # Two huge equal leading contributions stress exact score shifting.
    words[:, 0] = to_words(np.array(2.**60))
    query[:, 0] = 2.**60
    packed, _ = append_stream(words[:n], 8)
    lower, upper = norm_bounds(raw)
    history = lower[:n].max(), upper[:n].max()
    reference = dense_reference_bounds(query, expand_bf16(words), raw)
    lattice, codes, _ = packed_lattice(to_words(raw[:n]))
    scalar, scalar_radius, _, _ = scalar_stream(raw[:n])
    worst = {}
    for w, decoded, radius in ((79, lattice, np.nextafter(LATTICE_FACTOR * lattice_scales(codes), np.inf)),
                               (100, scalar, scalar_radius)):
        complete = np.vstack((decoded, raw[n]))
        values = Values(complete, norm_bounds(complete)[1], np.r_[radius, 0.],
                        max(history[0], lower[n]), max(history[1], upper[n]))
        result = precision_output(query, words[n], words[128:n], packed, n, values)
        direct = reference_error_bounds(result.output, reference)[1]
        if not eligible(result) or np.any(direct > result.upper):
            raise ArithmeticError("independent bound rejects the exact-grid completion")
        zero = np.zeros_like(raw)
        returned, costs = joint(query, words, n, zero[n], (0., 0.), zero[:n], np.zeros(n), np.zeros(n), packed, w)
        if np.any(returned.output) or costs["backing_bytes"] != 16:
            raise ArithmeticError("the zero-norm shortcut should only fetch its binary64 norm pair")
        worst[str(w)] = {"directed_dense_error_max": float(max(direct)),
                         "certified_max": float(max(result.upper)), "numeric_max": float(max(result.numeric_upper)),
                         "zero_backing_bytes": costs["backing_bytes"]}
    return worst


def pilots(args):
    rows = source_rows(args.artifacts)
    streams, selected = panels(rows)
    entries = []
    for stream in sorted(selected):
        row = streams[stream][-1]
        name = stream_name(row)
        if args.scratch:
            original = json.loads((args.scratch / (name + ".json")).read_text())["79"]
        else:
            import gzip
            with gzip.open(args.ledger, "rt") as f:
                original = next(r["stream_audit"]["79"] for r in map(json.loads, f)
                                if stream_name(r) == name and "stream_audit" in r)
        folder = args.traces if row["cohort"] == "original" else args.follow_up
        _, words, _, source = load_trace(folder, cohort_manifest(args.artifacts, row["cohort"]), row)
        lo, hi = norm_bounds(expand_bf16(words[:-1]))
        decoded, _, info = represented_rows(words[:-1], lo, hi, args.library, index, name)
        computed = digest(decoded.astype("<f8").tobytes())
        if original["mode"] != "packed" or computed != original["decoded_sha256"]:
            raise ArithmeticError(f"point synthesis differs from the full packed stream {name}")
        entries.append({"stream": name, "rows": len(decoded), "source_sha256": source, "decoded_sha256": computed,
                        "packed_sha256": original["payload_sha256"], "synthesis_cpu_s": info["point_reconstruction_cpu_s"]})
    return entries


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    ap.add_argument("--traces", type=Path, required=True)
    ap.add_argument("--follow-up", type=Path, required=True)
    ap.add_argument("--library", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--scratch", type=Path)
    src.add_argument("--ledger", type=Path)
    args = ap.parse_args()
    report = {"exhaustive_fixed_scale": grid_ties(args.library), "finite_range": extreme_rows(args.library),
              "forced_exact_completion": completion(), "full_pilot_checks": pilots(args)}
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
