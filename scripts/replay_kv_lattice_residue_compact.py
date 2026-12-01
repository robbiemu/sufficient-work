#!/usr/bin/env python3
"""Census Rice symbols, verify a compact physical transcode and price separately removable metadata."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from functools import cache
import gzip
import json
import math
from pathlib import Path
from time import perf_counter

import numpy as np

from kv_lattice_residue_compact import CompactCodec, CompactStream, prefix_price, prices
from replay_kv_lattice_residue import BUDGETS, IDENTITY, decisions, digest, key, series


# The basic, parity, header and directory comparisons hold the accepted
# direct-width threshold and append-selected k values fixed at 88 and at
# the original record's choice. The complete format also has a cap sweep.
FORMATS = {
    "basic": (True, 88, 0),
    "parity": (True, 88, 1),
    "header": (True, 88, 2),
    "parity_header": (True, 88, 3),
    "directory": (True, 88, 4),
    "fixed_compact88": (False, 88, 7),
    **{f"compact{cap}": (True, cap, 7) for cap in (79, 80, 81, 82, 84, 88, 99)},
}


def entropy_bits(h):
    h = np.asarray(h, dtype=np.float64)
    n = h.sum(axis=-1)
    pos = h > 0
    terms = np.zeros(h.shape)
    terms[pos] = h[pos] * np.log2(h[pos])
    total = np.zeros(n.shape)
    np.multiply(n, np.log2(np.maximum(n, 1)), out=total)
    return total - terms.sum(axis=-1)


@cache
def codec(lib):
    return CompactCodec(lib)


def prompt_job(job):
    entries, args = job
    hist, bits = {}, np.zeros((2, 2), dtype=np.uint64)
    directories = {k: np.zeros(9, dtype=np.int64) for k in FORMATS}
    widths = np.zeros((8, 256), dtype=np.int64)
    summaries, queries = [], []
    for ref, snaps in entries:
        who = key(ref)
        name = f"{who[0]}__{who[2]}__{who[3]}__{who[4]}"
        blob = (args.payloads / (name + ".u8")).read_bytes()
        if digest(blob) != ref["payload_sha256"]:
            raise ArithmeticError("canonical stream source disagrees")
        packed = np.frombuffer(blob, dtype=np.uint8).reshape(-1, 79)
        n = len(packed)
        native = codec(args.library)
        lens, symbols, rate = native.stats(packed)
        bits += rate
        for k, h in symbols.items():
            if k not in hist:
                hist[k] = h.copy()
            else:
                hist[k] += h
        for col in range(8):
            widths[col] += np.bincount(lens[:, col], minlength=256)
        s = native.encode(packed, flags=7, cap=88, adaptive=True, padded=True)
        wire = s.wire()
        restored, tags = native.decode(CompactStream.from_wire(wire, n, True, 7))
        if np.any(tags) or digest(restored.astype("<f8", copy=False).tobytes()) != ref["decoded_f64_le_sha256"]:
            raise ArithmeticError(f"compact physical values differ at {name}")
        base = {k: v for k, v in zip(IDENTITY, who, strict=True)}
        su = {
            **base,
            "rows": n,
            "canonical_sha256": ref["payload_sha256"],
            "compact88_padded_sha256": digest(wire),
            "decoded_f64_le_sha256": ref["decoded_f64_le_sha256"],
            "stream_empirical_coordinate_bits": float(entropy_bits(symbols["coordinates"]).sum()),
        }
        for tag, (adaptive, cap, flags) in FORMATS.items():
            cumulative, directory_bits = prices(lens, adaptive, cap, flags)
            directories[tag] += np.bincount(directory_bits, minlength=9)
            for r in snaps:
                t, p, e = prefix_price(lens, r["position"], adaptive, cap, flags, cumulative)
                r[tag + "_bytes"], r[tag + "_aligned"], r[tag + "_escapes"] = t, p, e
                if tag == "basic" and (t != r["v1_tight"] or p != r["v1_aligned"]):
                    raise ArithmeticError("byte-directory counter differs from the first Rice layout")
                if r["position"] == n:
                    su[tag + "_bytes"], su[tag + "_aligned"], su[tag + "_escapes"] = t, p, e
        if su["compact88_aligned"] != len(wire):
            raise ArithmeticError("padded compact wire differs from size census")
        summaries.append(su)
        queries.extend(snaps)
    return summaries, queries, hist, bits, widths, directories


def mixed_check(args, rates):
    archived = args.artifacts / "kv_decoder_selective_lattice_groups_16k.jsonl.gz"
    mixed = args.artifacts / "kv_decoder_selective_mixed_rank_groups_16k.jsonl.gz"
    identity = lambda r: (*key(r), int(r["position"]))
    with gzip.open(mixed, "rt") as f:
        candidates = {identity(r): r for r in map(json.loads, f)}
    by_key = {identity(r): r for r in rates}
    old = {}
    with gzip.open(archived, "rt") as f:
        for r in map(json.loads, f):
            if identity(r) in candidates:
                old[identity(r)] = r["79"]
    sample = []
    if set(candidates) != set(old) or not set(candidates) <= set(by_key):
        raise ArithmeticError("incomplete mixed-key join")
    for ident, m in candidates.items():
        before = old[ident]
        if (
            m["decoded_output_sha256"] != before["decoded_output_sha256"]
            or m["certified_per_head"] != before["certified_per_head"]
            or m["old_backing_bytes"] != before["backing_bytes"]
            or m["old_aligned_backing_bytes"] != before["aligned_backing_bytes"]
        ):
            raise ArithmeticError("mixed keys changed the paired outputs, certificates or baseline costs")
        r = dict(by_key[ident])
        v = 79 * r["position"]
        rereads, rem = divmod(int(m["value_reread_bytes"]), v)
        if rem or int(m["value_bytes"]) != v:
            raise ArithmeticError("mixed-key value stage is not a whole lattice scan")
        r.update(
            canonical_backing=int(m["backing_bytes"]),
            canonical_aligned=int(m["aligned_backing_bytes"]),
            reread_scans=rereads,
            other_reread_bytes=int(m["bin_reread_bytes"]) + int(m["exact_key_spill_bytes"]),
        )
        sample.append(r)
    return {
        "groups": len(sample),
        "ledger_sha256": digest(mixed.read_bytes()),
        "scope": "47 replayed candidates on the earlier tight 44 percent frontier.",
        "formats": {label: decisions(sample, label) for label in ("canonical", *FORMATS)},
    }


def sparse(h):
    if h.ndim == 1:
        return {str(int(i)): int(h[i]) for i in np.flatnonzero(h)}
    return [sparse(row) for row in h]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("library", type=Path)
    ap.add_argument("payloads", type=Path)
    ap.add_argument("stream_output", type=Path)
    ap.add_argument("group_output", type=Path)
    ap.add_argument("symbols_output", type=Path)
    ap.add_argument("summary", type=Path)
    ap.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    canonical = args.artifacts / "kv_decoder_lattice_native_streams_16k.csv.gz"
    v1 = args.artifacts / "kv_decoder_lattice_residue_groups_16k.csv.gz"
    with gzip.open(canonical, "rt") as f:
        refs = {key(r): r for r in csv.DictReader(f)}
    snaps = defaultdict(list)
    with gzip.open(v1, "rt") as f:
        for r in csv.DictReader(f):
            who = key(r)
            row = dict(zip(IDENTITY, who, strict=True))
            for k in (
                "position",
                "dense_bytes",
                "canonical_backing",
                "canonical_aligned",
                "reread_scans",
                "other_reread_bytes",
                "best_archived_backing",
            ):
                row[k] = int(r[k])
            row.update(v1_tight=int(r["adaptive88_bytes"]), v1_aligned=int(r["adaptive88_aligned"]))
            snaps[who].append(row)
    if (
        set(snaps) != set(refs)
        or len(refs) != 1792
        or any(len(v) != 4 or len({r["position"] for r in v}) != 4 for v in snaps.values())
    ):
        raise ArithmeticError("incomplete chronological panel")
    jobs = defaultdict(list)
    for who, ref in sorted(refs.items()):
        jobs[who[:3]].append((ref, snaps[who]))
    all_streams, all_groups, hist = [], [], {}
    raw_bits = np.zeros((2, 2), dtype=np.uint64)
    widths = np.zeros((8, 256), dtype=np.int64)
    directories = {k: np.zeros(9, dtype=np.int64) for k in FORMATS}
    start = perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(prompt_job, (v, args)) for v in jobs.values()]
        for i, future in enumerate(as_completed(futures), 1):
            streams, groups, h, b, w, d = future.result()
            all_streams.extend(streams)
            all_groups.extend(groups)
            for k, v in h.items():
                if k not in hist:
                    hist[k] = v.copy()
                else:
                    hist[k] += v
            raw_bits += b
            widths += w
            for k, v in d.items():
                directories[k] += v
            if i == 1 or i % 4 == 0:
                print(f"{i}/{len(futures)} prompts in {perf_counter() - start:.1f}s", flush=True)
    all_streams.sort(key=key)
    all_groups.sort(key=lambda r: (*key(r), r["position"]))
    series(args.stream_output, all_streams)
    series(args.group_output, all_groups)
    n = sum(r["rows"] for r in all_streams)
    nz = n - int(hist["scales"][0])
    if (
        not np.all(hist["coordinates"].sum(axis=1) == nz)
        or not np.all(hist["golay"].sum(axis=1) == nz)
        or int(hist["scales"].sum()) != n
        or int(hist["parities"].sum()) != nz
        or not np.all(widths.sum(axis=1) == n)
    ):
        raise ArithmeticError("incomplete symbol census")
    # These are descriptive zero-order marginal entropies, not the joint
    # entropy of the lattice or the realized bits of an implementable coder.
    entropy = {k: float(entropy_bits(v).sum() / n) for k, v in hist.items()}
    transformed = hist["coordinates"].copy()
    for j in (23, 47, 71, 95, 119, 127):
        z = np.arange(157)
        # Counts are integers <= n, exactly representable in binary64 here.
        transformed[j] = np.bincount((z & 1) | ((z >> 2) << 1), weights=transformed[j], minlength=157).astype(
            np.uint64
        )
    entropy["parity_stripped_coordinates"] = float(entropy_bits(transformed).sum() / n)
    entropy["coordinates_conditioned_on_stream"] = (
        math.fsum(r["stream_empirical_coordinate_bits"] for r in all_streams) / n
    )
    census = {
        "rows": n,
        "nonzero_rows": nz,
        "histograms": {k: sparse(v) for k, v in hist.items()},
        "rice_payload_symbol_bits_by_mode_and_parity": raw_bits.tolist(),
        "mode_order": ["fixed2", "record_adaptive"],
        "parity_order": ["unstripped", "stripped"],
        "empirical_marginal_bits_per_row": entropy,
        "prospective_width_counts_by_mode_and_flags": sparse(widths),
        "sealed_directory_bits_per_descriptor": {k: v.tolist() for k, v in directories.items()},
    }
    with args.symbols_output.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as z:
        z.write((json.dumps(census, sort_keys=True, separators=(",", ":")) + "\n").encode())
    summary = {
        "rows": n,
        "streams": len(all_streams),
        "groups": len(all_groups),
        "physical_compact88_streams_verified": len(all_streams),
        "zero_scale_rows": n - nz,
        "input_sha256": {canonical.name: digest(canonical.read_bytes()), v1.name: digest(v1.read_bytes())},
        "stream_ledger_sha256": digest(args.stream_output.read_bytes()),
        "group_ledger_sha256": digest(args.group_output.read_bytes()),
        "symbol_census_sha256": digest(args.symbols_output.read_bytes()),
        "empirical_marginal_bits_per_row": entropy,
        "rice_bits_per_row": (raw_bits.astype(np.float64) / n).tolist(),
        "formats": {},
        "mixed_key_candidates": mixed_check(args, all_groups),
    }
    for tag, (adaptive, cap, flags) in FORMATS.items():
        escapes = sum(r[tag + "_escapes"] for r in all_streams)
        summary["formats"][tag] = {
            "adaptive": adaptive,
            "cap": cap,
            "flags": flags,
            "tight_bytes_per_row": sum(r[tag + "_bytes"] for r in all_streams) / n,
            "aligned_bytes_per_row": sum(r[tag + "_aligned"] for r in all_streams) / n,
            "escapes": escapes,
            "escape_percent": 100 * escapes / n,
            "streams_requiring_rank_index": sum(r[tag + "_escapes"] > 0 for r in all_streams),
            "directory_bits_histogram": directories[tag].tolist(),
            "decisions": decisions(all_groups, tag),
        }
    args.summary.write_text(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
