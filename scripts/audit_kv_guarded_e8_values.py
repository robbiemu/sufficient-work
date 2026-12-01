#!/usr/bin/env python3
"""Check wire causality, extreme BF16 inputs, precision completion and serving allocations."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import process_time
import tracemalloc

import numpy as np

from kv_cert_intervals import distance_upper, norm_bounds
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_guarded_e8_values import BY_NAME, POLICIES, decode_columns, encode_columns, radius_values, radius_words
from replay_kv_adaptive_rank_values import eligible
from replay_kv_channel_rank_suffix import append_stream
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_guarded_e8_values import RADIUS_CALIBRATION, codecs, jobs_for, read_input
from replay_kv_refined_key_scan import Values
from replay_kv_selective_lattice import ARTIFACTS, NORM_BYTES, joint, precision_output, stream_name


def bhash(columns):
    h = sha256()
    for part in columns:
        h.update(part)
    return h.hexdigest()


def words32(a):
    return (np.asarray(a, dtype=np.float32).view(np.uint32) >> 16).astype(np.uint16)


def fixtures(short, long, choice, levels):
    rng = np.random.default_rng(166079)
    n = 259
    vals = words32(rng.normal(size=(n + 1, 128)))
    vals[:4] = 0
    vals[1, ::4] = 0x8000
    vals[2, 31] = 1
    vals[3, :2] = (1, 0x8001)
    vals[80, 0] = 0x7f7f
    vals[199, ::2] = 0xff7f
    vals[199, 1::2] = 0x7f7f
    vals[200:204] = rng.integers(1, 255, (4, 128), dtype=np.uint16)
    keys = words32(rng.normal(size=(n+1, 128)))
    query = expand_bf16(words32(rng.normal(size=(6, 128))))
    raw = expand_bf16(vals)
    lower, upper = norm_bounds(raw)
    packed = append_stream(keys[:n], 8)[0]
    reference = dense_reference_bounds(query, expand_bf16(keys), raw)
    cuts = (0, 1, 2, 3, 7, 8, 63, 79, 80, 81, 127, 128, 129, 199, 200, 255, 256, n)
    checks = {}
    for p in POLICIES:
        entire = encode_columns(vals[:n], p, short, long, choice, levels)
        max_error = 0.
        shorts = None
        for cut in cuts:
            prefix = encode_columns(vals[:cut], p, short, long, choice, levels) if cut else None
            if prefix is not None:
                for i, (a, b) in enumerate(zip(entire, prefix, strict=True)):
                    if i == 1 and cut % 8 and p.encoder:
                        # The last byte can acquire future tags in its high bits.
                        mask = (1 << (cut % 8)) - 1
                        if a[:len(b)-1] != b[:-1] or (a[len(b)-1] & mask) != b[-1]:
                            raise ArithmeticError("a past row tag changed on append")
                    elif a[:len(b)] != b:
                        raise ArithmeticError("an already-visible physical stream prefix changed")
            cap = float(upper[:cut + 1].max())
            point, norms, radius = decode_columns(entire, cut, cap, p, short, long, choice, levels)
            residual = distance_upper(raw[:cut], point)
            if np.any(residual > radius) or np.any(norms != norm_bounds(point)[1]):
                raise ArithmeticError("directed prefix radius or decoded norm failed")
            units = np.ldexp(point, 155)
            if np.any(units != np.trunc(units)):
                raise ArithmeticError("an admitted coordinate lies outside the precision grid")
            if cap:
                max_error = max(max_error, float(residual.max())/cap if cut else 0.)
            if cut == n:
                shorts = len(entire[3]) // 66
        values = Values(np.vstack((point, raw[n])), np.r_[norms, upper[n]], np.r_[radius, 0.],
                        float(lower.max()), float(upper.max()))
        completion = precision_output(query, keys[n], keys[n//128*128:n], packed, n, values)
        bound = reference_error_bounds(completion.output, reference)[1]
        if not eligible(completion) or np.any(bound > completion.upper):
            raise ArithmeticError("independent rational reference rejected forced mixed completion")
        zero = np.zeros_like(raw)
        out, cost = joint(query, keys, n, zero[n], (0., 0.), zero[:n], np.zeros(n), np.zeros(n), packed, 79)
        if np.any(out.output) or cost["backing_bytes"] != NORM_BYTES:
            raise ArithmeticError("zero-norm shortcut fetched historical rows")
        checks[p.name] = dict(prefixes=len(cuts), short_rows=shorts, max_residual_over_vmax=max_error,
                              forced_certified_upper=float(completion.upper.max()),
                              forced_directed_error=float(bound.max()), zero_bytes=cost["backing_bytes"])
    endpoints = np.array([0., 2.**-256, 2.**-255, np.nextafter(2.**-133, np.inf), 1.,
                          np.nextafter(1., np.inf), 1.99609375, 2., 2.**135])
    restored = radius_values(radius_words(endpoints))
    if np.any(restored < endpoints) or restored[0] != 0.:
        raise ArithmeticError("upward word failed a finite-range transition")
    return dict(rows=n, prefix_lengths=cuts, methods=checks, word_examples=restored.tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--follow-up", type=Path, required=True)
    parser.add_argument("--long-library", type=Path, required=True)
    parser.add_argument("--short-library", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--panel-scratch", required=True, type=Path)
    parser.add_argument("--full-scratch", type=Path, required=True)
    args = parser.parse_args()
    args.scope = "pilot"
    short, long, choice = codecs(args.short_library, args.long_library, args.artifacts, True)
    c = json.loads((args.artifacts / RADIUS_CALIBRATION).read_bytes())
    levels = np.asarray(c["levels"]) / c["denominator"]
    proof = fixtures(short, long, choice, levels)
    # Four preselected archived full-reference pilot streams. Time the actual
    # strongest encoder with long traversal performed only on rejected rows.
    short, long, choice = codecs(args.short_library, args.long_library, args.artifacts, False)
    samples = []
    for rows in jobs_for(args.artifacts, "pilot"):
        row = max(rows, key=lambda r: r["position"])
        name = stream_name(row)
        n = row["position"]
        keys, vals, queries, source = read_input(args, row, n)
        raw = expand_bf16(vals)
        lower, upper = norm_bounds(raw)
        packed = append_stream(keys[:n], 8)[0]
        observed = {}
        for stage in (args.panel_scratch, args.full_scratch):
            shard = json.loads((stage / (name + ".json")).read_bytes())
            observed.update(shard["layout_sha256"])
        sample = {"stream": name, "rows": n, "source_layer_sha256": source, "methods": {}}
        for policy in (BY_NAME["fixed79"], BY_NAME["rank4_calibrated"], BY_NAME["refit_page_calibrated"]):
            start = process_time()
            cols = encode_columns(vals[:n], policy, short, long, choice, levels)
            append_seconds = process_time() - start
            if bhash(cols) != observed[policy.name]:
                raise ArithmeticError("lazy append differs from the replayed complete physical columns")
            start = process_time()
            point, norm, rad = decode_columns(cols, n, upper.max(), policy, short, long, choice, levels)
            decode_seconds = process_time() - start
            q = queries[n]
            def run_query():
                pi, no, ra = decode_columns(cols, n, upper.max(), policy, short, long, choice, levels)
                return joint(q, keys, n, raw[n], (lower[:n].max(), upper[:n].max()), pi, no, ra, packed, 79)
            summary = dict(column_bytes=list(map(len, cols)), short_rows=len(cols[3])//66,
                           lazy_encode_cpu_s=append_seconds, physical_decode_radii_cpu_s=decode_seconds)
            if row["cohort"] == "follow-up" and row["workload"] == "pg19":
                # Warm all libraries first. Backing and prepared key structures
                # exist before tracing; profile the direct reader and joint query.
                run_query()
                tracemalloc.start()
                try:
                    result, entry = run_query()
                    current, peak = tracemalloc.get_traced_memory()
                finally:
                    tracemalloc.stop()
                summary.update(traced_incremental_peak=peak, traced_retained=current,
                               certified_max=float(result.upper.max()), refinements=entry["refined_keys"])
            if np.any(distance_upper(raw[:n], point) > rad):
                raise ArithmeticError("lazy encoder and direct byte decoder failed their directed check")
            sample["methods"][policy.name] = summary
        samples.append(sample)
    report = dict(extreme_and_append=proof, pilot_append_and_decode=samples, cpu_clock="process_time",
                  allocation_measurement="warmed tracemalloc incremental peak of decode_columns then joint")
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
