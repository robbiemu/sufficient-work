#!/usr/bin/env python3
"""Replay physical scale-plane caches with directed tags and causal snapshots across the full archive."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from functools import cache
import gzip
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from benchmark_kv_lattice_native import f64
from compare_kv_lattice_residue_calibrated import identity, summarize
from kv_cert_intervals import distance_upper
from kv_guarded_e8_values import classes_for
from kv_lattice_residue import line
from kv_lattice_scale_planes import ScalePlaneCodec, ScalePlaneStream
from kv_trace_provenance import verified_layer
from replay_kv_lattice_native_corpus import layer_hashes
from replay_kv_lattice_residue import IDENTITY, decisions, digest, key, series


@cache
def codec(library):
    return ScalePlaneCodec(library)


@cache
def levels(path):
    value = json.loads(path.read_bytes())
    return np.array(value["levels"]) / value["denominator"]


def group_prices(native, layout, packed, tags, n):
    """Use actual complete record lengths and recompute the active tail with fixed k=2."""
    full, tail = divmod(n, 128)
    directory = 4 * (full + bool(tail) + 1)
    keys = ("logical", "padded", "header", "header_lines", "body", "body_lines")
    total = {k: int(getattr(layout, k)[:full].sum()) for k in keys}
    if tail:
        if n == len(packed):
            for k in keys:
                total[k] += int(getattr(layout, k)[full])
        else:
            lo = 128 * full
            open_record = native.encode(packed[lo:n], tags=tags[lo:n], padded=True)
            live = native.layout(open_record)
            if live.scale_bits[0] != 16:
                raise ArithmeticError("open record did not use raw scales")
            for k in keys:
                total[k] += int(getattr(live, k)[0])
    return {
        "plane_bytes": directory + total["logical"],
        "plane_aligned": line(directory) + total["padded"],
        "directory_bytes": directory,
        "directory_lines": line(directory),
        "headers_bytes": directory + total["header"],
        "headers_lines": line(directory) + total["header_lines"],
        "bodies_bytes": total["body"],
        "bodies_lines": total["body_lines"],
        "sidecar_bytes": 2 * n + (n + 3) // 4,
        "sidecar_lines": line(2 * n) + line((n + 3) // 4),
    }


def layer_job(job):
    entries, args = job
    cohort, _, prompt, layer, _ = key(entries[0][0])
    root = args.original if cohort == "original" else args.follow_up
    name = f"layer_{layer:02}.npz"
    expected = layer_hashes(root, args.artifacts, cohort, prompt)
    with verified_layer(root / prompt / name, expected) as f:
        v, positions = f["v"], set(f["query_positions"].tolist())
    native = codec(args.library)
    streams, groups = [], []
    hist = np.zeros(17, dtype=np.int64)
    for ref, samples in entries:
        _, _, _, _, g = key(ref)
        n = int(ref["rows"])
        stem = f"{cohort}__{prompt}__{layer}__{g}"
        packed = np.frombuffer((args.payloads / (stem + ".u8")).read_bytes(), dtype=np.uint8).reshape(-1, 79)
        words = np.ascontiguousarray(v[:n, g])
        if (
            n != len(packed)
            or positions != {r["position"] for r in samples}
            or n != max(positions)
            or expected[name] != ref["source_layer_sha256"]
            or digest(packed.tobytes()) != ref["payload_sha256"]
            or digest(words.astype("<u2", copy=False).tobytes()) != ref["bf16_le_sha256"]
        ):
            raise ArithmeticError("incompatible source, query prefix or canonical bytes")
        scales = np.ascontiguousarray(packed[:, :2]).view("<u2").ravel()
        # Use a fast direct decode to compute the exact archived represented values. Select each
        # tag with the independent directed residual and then physically encode the tagged stream.
        first = native.compact.encode(packed, flags=7, cap=88)
        decoded, plain = native.compact.decode(first)
        if np.any(plain) or digest(decoded.astype("<f8", copy=False).tobytes()) != ref["decoded_f64_le_sha256"]:
            raise ArithmeticError("compact source changed canonical values")
        tags = np.empty(n, dtype=np.uint8)
        for start in range(0, n, 1024):
            sl = slice(start, min(start + 1024, n))
            tags[sl] = classes_for(
                distance_upper(f64(words[sl]), decoded[sl]), scales[sl], levels(args.calibration)
            )
        # Radius plane contents are independent of the Rice shape. Reuse the same point payload.
        src = native.transcode(first, padded=True)
        for r, offset in enumerate(src.directory[:-1]):
            window = tags[128 * r : 128 * (r + 1)]
            field = np.packbits((window[:, None] >> np.arange(2)) & 1, bitorder="little")
            at = int(offset) + 4
            src.data[at : at + len(field)] = field
        raw = src.wire()
        if args.wire_dir:
            (args.wire_dir / (stem + ".bin")).write_bytes(raw)
        stored = ScalePlaneStream.from_wire(raw, n, True)
        codes, levels_read = native.headers(stored)
        restored, selectors = native.decode(stored)
        layout = native.layout(stored)
        if (
            not np.array_equal(codes, scales)
            or not np.array_equal(levels_read, tags)
            or not np.array_equal(selectors, tags)
            or not np.array_equal(restored, decoded)
            or not np.array_equal(layout.padded, line(layout.logical))
        ):
            raise ArithmeticError("wire scale, radius, checked value or extent differs")
        sealed = n // 128
        hist += np.bincount(layout.scale_bits[:sealed], minlength=17)
        for r in samples:
            rates = group_prices(native, layout, packed, tags, r["position"])
            r.update(rates)
            if r["position"] == n:
                if (
                    len(raw) != rates["plane_aligned"]
                    or digest(restored.astype("<f8", copy=False).tobytes()) != ref["decoded_f64_le_sha256"]
                ):
                    raise ArithmeticError("physical output differs from full ledger")
                streams.append(
                    {
                        **dict(zip(IDENTITY, key(ref), strict=True)),
                        "rows": n,
                        "source_layer_sha256": expected[name],
                        "canonical_sha256": ref["payload_sha256"],
                        "decoded_f64_le_sha256": ref["decoded_f64_le_sha256"],
                        "aligned_wire_sha256": digest(raw),
                        "scale_sha256": digest(codes.astype("<u2", copy=False).tobytes()),
                        "radius_class_sha256": digest(selectors.tobytes()),
                        **{f"radius_class_{i}": int(v) for i, v in enumerate(np.bincount(tags, minlength=4))},
                        **rates,
                    }
                )
        groups.extend(samples)
    return streams, groups, hist


def calibrated(path, rows):
    with gzip.open(path, "rt") as f:
        ref = {identity(r): r for r in map(json.loads, f)}
    if len(ref) != 7168 or set(ref) != {identity(r) for r in rows}:
        raise ArithmeticError("incomplete two-key calibrated join")
    n = np.array([r["position"] for r in rows], dtype=np.int64)
    methods = [ref[identity(r)]["methods"]["rank4_calibrated"] for r in rows]
    for size, m in zip(n, methods, strict=True):
        if m["short_rows"] or m["value_bytes"] != 79 * size + 16 or max(m["certified_per_head"]) > 0.05:
            raise ArithmeticError("calibrated ledger changed payload, descriptor or certificate")

    def column(field):
        return np.array([r[field] for r in rows], dtype=np.int64)

    dense = 512 * n
    older = column("best_archived_backing")
    schemes = {
        "canonical_once": (79 * n, line(79 * n)),
        "compact88_once": (column("compact88_bytes"), column("compact88_aligned")),
        "compact88_with_sidecar_once": (
            column("compact88_bytes") + column("sidecar_bytes"),
            column("compact88_aligned") + column("sidecar_lines"),
        ),
        "v1_with_sidecar_once": (
            column("v1_tight") + column("sidecar_bytes"),
            column("v1_aligned") + column("sidecar_lines"),
        ),
        "plane_once": (column("plane_bytes"), column("plane_aligned")),
        "plane_staged_retained": (
            column("headers_bytes") + column("bodies_bytes"),
            column("headers_lines") + column("bodies_lines"),
        ),
        "plane_staged_whole_records": (
            column("headers_bytes") + column("plane_bytes") - column("directory_bytes"),
            column("headers_lines") + column("plane_aligned") - column("directory_lines"),
        ),
    }
    out = {}
    for k, prefix in (("ordinary", ""), ("mixed", "mixed_")):
        base, rounded, repeated = (
            np.array([m[prefix + col] for m in methods], dtype=np.int64)
            for col in ("backing_bytes", "aligned_backing_bytes", "value_reread_bytes")
        )
        scans, remainder = np.divmod(repeated, 79 * n + 16)
        if np.any(remainder) or np.any(
            base != np.array([m[prefix + "key_bytes"] + m["norm_bytes"] for m in methods]) + 79 * n + 16
        ):
            raise ArithmeticError("unexpected calibrated value-read decomposition")
        out[k] = {}
        for k2, (logical, aligned) in schemes.items():
            q = {
                "tight": summarize(base, base + logical - 79 * n, dense, older, True),
                "aligned": summarize(rounded, rounded + aligned - line(79 * n), dense, older, False),
            }
            if k2 in ("canonical_once", "plane_once"):
                q["full_value_rereads"] = summarize(
                    base + repeated,
                    base + logical - 79 * n + repeated + scans * (logical - 79 * n),
                    dense,
                    older,
                    False,
                )
            out[k][k2] = q
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("original", "follow_up", "library", "payloads", "stream_output", "group_output", "summary"):
        p.add_argument(arg, type=Path)
    p.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--wire-dir", type=Path)
    args = p.parse_args()
    args.calibration = args.artifacts / "kv_decoder_guarded_e8_calibration_16k.json"
    canonical = args.artifacts / "kv_decoder_lattice_native_streams_16k.csv.gz"
    compact = args.artifacts / "kv_decoder_lattice_residue_compact_groups_16k.csv.gz"
    guarded = args.artifacts / "kv_decoder_guarded_e8_groups_16k.jsonl.gz"
    if args.wire_dir:
        args.wire_dir.mkdir(exist_ok=True, parents=True)
    with gzip.open(canonical, "rt") as f:
        refs = {key(r): r for r in csv.DictReader(f)}
    by_stream = defaultdict(list)
    fields = (
        "position",
        "dense_bytes",
        "canonical_backing",
        "canonical_aligned",
        "reread_scans",
        "other_reread_bytes",
        "best_archived_backing",
        "v1_tight",
        "v1_aligned",
        "compact88_bytes",
        "compact88_aligned",
    )
    with gzip.open(compact, "rt") as f:
        for r in csv.DictReader(f):
            who = key(r)
            by_stream[who].append({**dict(zip(IDENTITY, who, strict=True)), **{k: int(r[k]) for k in fields}})
    if len(refs) != 1792 or refs.keys() != by_stream.keys() or any(len(v) != 4 for v in by_stream.values()):
        raise ArithmeticError("incomplete stream and query census")
    jobs = defaultdict(list)
    for who in sorted(refs):
        jobs[who[:-1]].append((refs[who], by_stream[who]))
    streams, groups = [], []
    hist = np.zeros(17, dtype=np.int64)
    start = perf_counter()
    with ProcessPoolExecutor(args.workers) as pool:
        pending = [pool.submit(layer_job, (v, args)) for v in jobs.values()]
        for i, future in enumerate(as_completed(pending), 1):
            s, g, h = future.result()
            streams.extend(s)
            groups.extend(g)
            hist += h
            if i == 1 or i % 100 == 0 or i == len(pending):
                print(f"{i}/{len(pending)} verified layers in {perf_counter() - start:.1f}s", flush=True)
    streams.sort(key=key)
    groups.sort(key=identity)
    series(args.stream_output, streams)
    series(args.group_output, groups)
    total = sum(r["rows"] for r in streams)
    out = {
        "streams": len(streams),
        "rows": total,
        "groups": len(groups),
        "sealed_records": int(hist.sum()),
        "open_tail_rows": total - 128 * int(hist.sum()),
        "sealed_scale_bits_histogram": hist.tolist(),
        "mean_sealed_scale_bits": float(hist @ np.arange(17) / hist.sum()),
        "radius_class_counts": [sum(r[f"radius_class_{i}"] for r in streams) for i in range(4)],
        "bytes_per_row": {
            k: sum(r[k] for r in streams) / total
            for k in streams[0]
            if k.endswith(("_bytes", "_lines", "_aligned"))
        },
        "original_uniform_decisions": decisions(groups, "plane"),
        "calibrated_key_decisions": calibrated(guarded, groups),
        "input_sha256": {p.name: digest(p.read_bytes()) for p in (canonical, compact, guarded, args.calibration)},
        "output_sha256": {p.name: digest(p.read_bytes()) for p in (args.stream_output, args.group_output)},
    }
    args.summary.write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
