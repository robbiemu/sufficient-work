#!/usr/bin/env python3
"""Physically verify the Rice value stream and reprice all unchanged selective decisions."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from functools import cache
import gzip
from hashlib import sha256
from io import TextIOWrapper
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from kv_lattice_residue import ResidueCodec, ResidueStream, line


CAPS = (79, 82, 84, 88, 96, 254)
IDENTITY = ("cohort", "workload", "prompt", "layer", "group")
BUDGETS = (44, 46, 48, 50)


def digest(data):
    return sha256(data).hexdigest()


def key(row):
    return tuple(row[k] if k in IDENTITY[:3] else int(row[k]) for k in IDENTITY)


def series(path, rows):
    with path.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as packed:
        with TextIOWrapper(packed, encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


@cache
def codec(path):
    return ResidueCodec(path)


def run(job):
    ref, snapshots, args = job
    who = key(ref)
    name = f"{who[0]}__{who[2]}__{who[3]}__{who[4]}"
    blob = (args.payloads / (name + ".u8")).read_bytes()
    if digest(blob) != ref["payload_sha256"]:
        raise ArithmeticError(f"canonical input mismatch for {name}")
    packed = np.frombuffer(blob, dtype=np.uint8).reshape(-1, 79)
    n = len(packed)
    if n != int(ref["rows"]) or n != max(s["position"] for s in snapshots):
        raise ArithmeticError("canonical history length differs from decision ledger")
    native = codec(args.library)
    lengths, modes = native.widths(packed)
    # Preserve the archive's uniform radius. Physical tests separately transport
    # all four tag levels. Every full stream is decoded from its serialized bytes.
    stream = native.encode(packed, adaptive=True, cap=88, padded=True)
    wire = stream.wire()
    copied = ResidueStream.from_wire(wire, n, True)
    values, tags = native.decode(copied)
    dhash = digest(values.astype("<f8", copy=False).tobytes())
    if dhash != ref["decoded_f64_le_sha256"] or np.any(tags):
        raise ArithmeticError(f"physical adaptive-cap88 stream changed values or tags for {name}")
    complete = n // 128
    # Histogram of prospective direct widths includes fixed-coded open tails.
    hist = [np.bincount(lengths[:, j], minlength=256) for j in (0, 1)]
    mode_counts = np.array([np.bincount(modes[:complete, b], minlength=5)[1:] for b in range(6)])
    raw = dict(zip(IDENTITY, who, strict=True))
    summary = {**raw, "rows": n, "canonical_sha256": ref["payload_sha256"],
               "padded_adaptive88_wire_sha256": digest(wire), "decoded_f64_le_sha256": dhash,
               "physical_bytes": len(wire), "sealed_records": complete}
    rates = [dict(s) for s in snapshots]
    for m, label in enumerate(("fixed", "adaptive")):
        for cap in CAPS:
            selected = lengths[:128 * complete, m].reshape(complete, 128)
            escaped = selected > cap
            sizes = 144 + np.where(escaped, 79, selected).sum(axis=1, dtype=np.int64)
            extent = np.r_[0, np.cumsum(sizes, dtype=np.int64)]
            rounded = np.r_[0, np.cumsum(line(sizes), dtype=np.int64)]
            prior_escapes = np.r_[0, np.cumsum(escaped.sum(axis=1), dtype=np.int64)]
            prefix = f"{label}{cap}"
            for q in rates:
                count, tail = divmod(q["position"], 128)
                directory = 4 * (count + int(tail > 0) + 1)
                opened = lengths[128 * count:q["position"], 0]
                opened_escaped = opened > cap
                tail_bytes = 144 + int(np.where(opened_escaped, 79, opened).sum()) if tail else 0
                tight = directory + int(extent[count]) + tail_bytes
                aligned = line(directory) + int(rounded[count]) + line(tail_bytes)
                escape = int(prior_escapes[count] + opened_escaped.sum())
                q[prefix + "_bytes"] = tight
                q[prefix + "_aligned"] = aligned
                q[prefix + "_escapes"] = escape
                if q["position"] == n:
                    summary[prefix + "_bytes"] = tight
                    summary[prefix + "_aligned"] = aligned
                    summary[prefix + "_escapes"] = escape
    if summary["physical_bytes"] != summary["adaptive88_aligned"]:
        raise ArithmeticError("independently priced and stored aligned lengths disagree")
    return summary, rates, hist, mode_counts


def percentile(v, pct):
    ordered = sorted(v)
    return ordered[(len(ordered) * pct + 99) // 100 - 1]


def decisions(rates, label):
    results = {}
    for scheme in ("tight", "aligned", "reread", "all_rereads"):
        base, proposed = [], []
        for r in rates:
            b, a = r["canonical_backing"], r["canonical_aligned"]
            v = r["position"] * 79
            if label == "canonical":
                t, p = v, line(v)
            else:
                t, p = r[label + "_bytes"], r[label + "_aligned"]
            if scheme == "aligned":
                old, new = a, a - line(v) + p
            else:
                old, new = b, b - v + t
                if "reread" in scheme:
                    old += r["reread_scans"] * v
                    new += r["reread_scans"] * t
                if scheme == "all_rereads":
                    old += r["other_reread_bytes"]
                    new += r["other_reread_bytes"]
            base.append(old)
            proposed.append(new)
        den = [r["dense_bytes"] for r in rates]
        table = {}
        for pct in BUDGETS:
            prior = [100 * a <= pct * n for a, n in zip(base, den, strict=True)]
            now = [100 * a <= pct * n for a, n in zip(proposed, den, strict=True)]
            entries = {"old": sum(prior), "new": sum(now), "kept": sum(x and y for x,y in zip(prior,now,strict=True)),
                       "lost": sum(x and not y for x,y in zip(prior,now,strict=True)),
                       "gained": sum(y and not x for x,y in zip(prior,now,strict=True))}
            if scheme == "tight":
                archived = [100 * r["best_archived_backing"] <= pct * r["dense_bytes"] for r in rates]
                entries.update(previous_union=sum(x or y for x, y in zip(archived, prior, strict=True)),
                               new_union=sum(x or y for x, y in zip(archived, now, strict=True)))
            table[pct] = entries
        results[scheme] = {"p95_dense_percent": percentile([100 * a / n for a, n in zip(proposed, den)], 95),
                           "by_budget": table}
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("library", type=Path)
    ap.add_argument("payloads", type=Path)
    ap.add_argument("stream_output", type=Path)
    ap.add_argument("group_output", type=Path)
    ap.add_argument("summary", type=Path)
    ap.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    canonical = args.artifacts / "kv_decoder_lattice_native_streams_16k.csv.gz"
    archive = args.artifacts / "kv_decoder_selective_lattice_groups_16k.jsonl.gz"
    with gzip.open(canonical, "rt") as f:
        streams = {key(r): r for r in csv.DictReader(f)}
    by_stream = defaultdict(list)
    with gzip.open(archive, "rt") as f:
        for r in map(json.loads, f):
            k = key(r)
            old = r["79"]
            v = 79 * r["position"]
            scales, rem = divmod(old["value_reread_bytes"], v)
            if (old["value_bytes"] != v or rem or not old["certified_per_head"]
                    or max(old["certified_per_head"]) > .05):
                raise ArithmeticError("unexpected baseline values, certificate or refinement count")
            by_stream[k].append({**dict(zip(IDENTITY, k, strict=True)), "position": r["position"],
                                 "dense_bytes": r["dense_bytes"], "canonical_backing": old["backing_bytes"],
                                 "canonical_aligned": old["aligned_backing_bytes"], "reread_scans": scales,
                                 "other_reread_bytes": old["bin_reread_bytes"] + old["exact_key_spill_bytes"],
                                 "best_archived_backing": r["best_archived_backing"]})
    if (set(by_stream) != set(streams) or len(streams) != 1792
            or any(len({x["position"] for x in v}) != 4 or len(v) != 4 for v in by_stream.values())):
        raise ArithmeticError("incomplete cohort join")
    summaries, rates = [], []
    histograms = np.zeros((2, 256), dtype=np.int64)
    mode_counts = np.zeros((6, 4), dtype=np.int64)
    start = perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run, (ref, by_stream[k], args)) for k, ref in sorted(streams.items())]
        for i, future in enumerate(as_completed(futures), 1):
            summary, groups, hist, modes = future.result()
            summaries.append(summary)
            rates.extend(groups)
            histograms += hist
            mode_counts += modes
            if i == 1 or i % 250 == 0 or i == len(futures):
                print(f"{i}/{len(futures)} Rice streams in {perf_counter() - start:.1f}s", flush=True)
    summaries.sort(key=key)
    rates.sort(key=lambda r: (*key(r), r["position"]))
    series(args.stream_output, summaries)
    series(args.group_output, rates)
    n = sum(r["rows"] for r in summaries)
    result = {"streams": len(summaries), "groups": len(rates), "rows": n, "physically_verified_adaptive88": len(summaries),
              "physical_zero_tag_sha_ledger": digest(args.stream_output.read_bytes()),
              "decision_ledger_sha256": digest(args.group_output.read_bytes()), "canonical_ledger_sha256": digest(canonical.read_bytes()),
              "selective_ledger_sha256": digest(archive.read_bytes()), "sealed_record_mode_counts_by_block_k1_to_k4": mode_counts.tolist(),
              "prospective_direct_width_histograms": {name: {str(i): int(v) for i, v in enumerate(h) if v}
                                                       for name, h in zip(("fixed", "adaptive"), histograms, strict=True)},
              "physical_adaptive88_bytes": sum(s["physical_bytes"] for s in summaries),
              "canonical": decisions(rates, "canonical"), "formats": {}}
    for mode in ("fixed", "adaptive"):
        for cap in CAPS:
            name = mode + str(cap)
            escape = sum(r[name + "_escapes"] for r in summaries)
            result["formats"][name] = {"tight_bytes_per_row": sum(r[name + "_bytes"] for r in summaries) / n,
                                      "aligned_bytes_per_row": sum(r[name + "_aligned"] for r in summaries) / n,
                                      "canonical_escape_rows": escape, "escape_percent": 100 * escape / n,
                                      "streams_requiring_rank_index": sum(r[name + "_escapes"] > 0 for r in summaries),
                                      "decisions": decisions(rates, name)}
    args.summary.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
