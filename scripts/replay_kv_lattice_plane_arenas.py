"""Physically transpose each verified stream, reconstruct live query prefixes, and reprice staged decisions."""

import argparse
import csv
import gzip
import json
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import cache
from hashlib import sha256
from pathlib import Path
from time import perf_counter

import numpy as np
from compare_kv_lattice_residue_calibrated import identity, summarize
from kv_lattice_plane_arenas import ArenaStream, causal_prefix, prices, transpose
from kv_lattice_residue import line
from kv_lattice_scale_planes import ScalePlaneCodec, ScalePlaneStream
from replay_kv_lattice_residue import IDENTITY, decisions, digest, key, series


@cache
def codec(library):
    return ScalePlaneCodec(library)


def work(job):
    ref, samples, args = job
    who = key(ref)
    n = int(ref["rows"])
    name = f"{who[0]}__{who[2]}__{who[3]}__{who[4]}"
    native = codec(args.library)
    wire = (args.planes / (name + ".bin")).read_bytes()
    original = ScalePlaneStream.from_wire(wire, n, True)
    layout = native.layout(original)
    packed = np.frombuffer((args.payloads / (name + ".u8")).read_bytes(), dtype=np.uint8).reshape(-1, 79)
    if (
        digest(wire) != ref["aligned_wire_sha256"]
        or digest(packed.tobytes()) != ref["canonical_sha256"]
        or len(packed) != n
    ):
        raise ArithmeticError("input plane or canonical stream is not the verified source")
    full = transpose(original, layout, padded=True)
    data = full.wire()
    restored = ArenaStream.from_wire(data, n, True)
    if args.wire_dir:
        (args.wire_dir / (name + ".bin")).write_bytes(data)
    sc, tags = restored.complete_headers(native)
    out = sha256()
    for r in range(len(full.hdir) - 1):
        out.update(restored.record(r, native, sc, tags).astype("<f8", copy=False).tobytes())
    if (
        digest(sc.astype("<u2", copy=False).tobytes()) != ref["scale_sha256"]
        or digest(tags.tobytes()) != ref["radius_class_sha256"]
        or out.hexdigest() != ref["decoded_f64_le_sha256"]
    ):
        raise ArithmeticError("an arena field changed a calibrated scale, tag or decoded vector")
    summary = {
        **dict(zip(IDENTITY, who, strict=True)),
        "rows": n,
        "source_plane_sha256": ref["aligned_wire_sha256"],
        "arena_sha256": digest(data),
        "decoded_f64_le_sha256": out.hexdigest(),
        "radius_class_sha256": ref["radius_class_sha256"],
    }
    for q in samples:
        z = q["position"]
        sealed, opened = divmod(z, 128)
        if z == n:
            snapshot = restored
            logical = layout.body
        else:
            live = None
            logical = layout.body[:sealed]
            if opened:
                w = slice(128 * sealed, z)
                tail = native.encode(packed[w], padded=True, tags=tags[w])
                tl = native.layout(tail)
                live = transpose(tail, tl, padded=True)
                logical = np.r_[logical, tl.body]
            provisional = causal_prefix(restored, z, live)
            snapshot = ArenaStream.from_wire(provisional.wire(), z, True)
        cs, ts = snapshot.complete_headers(native)
        if not np.array_equal(cs, sc[:z]) or not np.array_equal(ts, tags[:z]):
            raise ArithmeticError("reconstituted prefix lost an active radius or scale")
        p = prices(snapshot, logical)
        if (
            len(snapshot.wire()) != p["arena_aligned"]
            or p["arena_bytes"] != q["plane_bytes"] + q["directory_bytes"]
            or p["body_useful"] != q["bodies_bytes"]
            or p["header_useful"] + q["directory_bytes"] != q["headers_bytes"]
        ):
            raise ArithmeticError("transposition disagrees with earlier live storage and use bills")
        q.update(p)
        if z == n:
            summary.update(p)
    return summary, samples


def compare(archive, groups):
    with gzip.open(archive, "rt") as f:
        matched = {identity(r): r for r in map(json.loads, f)}
    if len(matched) != 7168 or set(matched) != {identity(r) for r in groups}:
        raise ValueError("unmatched key identities")
    methods = [matched[identity(r)]["methods"]["rank4_calibrated"] for r in groups]
    col = lambda field: np.array([r[field] for r in groups], dtype=np.int64)
    n = col("position")
    dense = 512 * n
    old = col("best_archived_backing")
    schemes = {
        "rank_once": (79 * n, line(79 * n)),
        "interleaved_once": (col("plane_bytes"), col("plane_aligned")),
        "interleaved_staged_retained": (
            col("headers_bytes") + col("bodies_bytes"),
            col("headers_lines") + col("bodies_lines"),
        ),
        "separate_copy_with_compact88": (
            col("compact88_bytes") + col("sidecar_bytes"),
            col("compact88_aligned") + col("sidecar_lines"),
        ),
        "arena_once": (col("arena_bytes"), col("arena_aligned")),
        "arena_staged_exact_preads": (
            col("retained_header_returned") + col("body_useful"),
            col("retained_header_lines") + col("body_lines"),
        ),
        "arena_staged_to_record_end": (
            col("retained_header_returned") + col("body_lines"),
            col("retained_header_lines") + col("body_lines"),
        ),
    }
    out = {}
    for tag, prefix in (("ordinary", ""), ("mixed", "mixed_")):
        base, rbase, repeat = (
            np.array([m[prefix + k] for m in methods], dtype=np.int64)
            for k in ("backing_bytes", "aligned_backing_bytes", "value_reread_bytes")
        )
        scans, rem = np.divmod(repeat, 79 * n + 16)
        if np.any(rem) or any(
            m["short_rows"] or m["value_bytes"] != 79 * z + 16 or max(m["certified_per_head"]) > 0.05
            for m, z in zip(methods, n, strict=True)
        ):
            raise ArithmeticError("incompatible calibrated choices, descriptor or rereads")
        out[tag] = {}
        for label, (t, a) in schemes.items():
            res = {
                "tight": summarize(base, base + t - 79 * n, dense, old, True),
                "aligned": summarize(rbase, rbase + a - line(79 * n), dense, old, False),
            }
            if label == "arena_once":
                res["full_value_rereads"] = summarize(
                    base + repeat, base + repeat + (scans + 1) * (t - 79 * n), dense, old, False
                )
            out[tag][label] = res
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for f in ("library", "planes", "payloads", "stream_output", "group_output", "summary"):
        ap.add_argument(f, type=Path)
    ap.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--wire-dir", type=Path)
    args = ap.parse_args()
    if args.wire_dir:
        args.wire_dir.mkdir(exist_ok=True, parents=True)
    sp = args.artifacts / "kv_decoder_lattice_scale_plane_streams_16k.csv.gz"
    gp = args.artifacts / "kv_decoder_lattice_scale_plane_groups_16k.csv.gz"
    ca = args.artifacts / "kv_decoder_guarded_e8_groups_16k.jsonl.gz"
    with gzip.open(sp, "rt") as f:
        refs = {key(r): r for r in csv.DictReader(f)}
    snaps = defaultdict(list)
    with gzip.open(gp, "rt") as f:
        for r in csv.DictReader(f):
            who = key(r)
            snaps[who].append({k: v if k in IDENTITY[:3] else int(v) for k, v in r.items()})
    if set(snaps) != set(refs) or len(refs) != 1792 or any(len(v) != 4 for v in snaps.values()):
        raise ValueError("incomplete plane census")
    streams, groups = [], []
    start = perf_counter()
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = [pool.submit(work, (r, snaps[k], args)) for k, r in refs.items()]
        for i, future in enumerate(as_completed(jobs), 1):
            ref, prices = future.result()
            streams.append(ref)
            groups.extend(prices)
            if i == 1 or i % 250 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)} transposed streams in {perf_counter() - start:.1f}s", flush=True)
    streams.sort(key=key)
    groups.sort(key=identity)
    series(args.stream_output, streams)
    series(args.group_output, groups)
    n = sum(s["rows"] for s in streams)
    out = {
        "rows": n,
        "streams": len(streams),
        "physically_assembled_prefixes": len(groups),
        "bytes_per_row": {
            k: sum(s[k] for s in streams) / n
            for k in streams[0]
            if k not in (*IDENTITY, "rows") and not k.endswith("sha256")
        },
        "calibrated": compare(ca, groups),
        "uniform": decisions(groups, "arena"),
        "input_sha256": {p.name: digest(p.read_bytes()) for p in (sp, gp, ca)},
        "output_sha256": {p.name: digest(p.read_bytes()) for p in (args.stream_output, args.group_output)},
    }
    args.summary.write_text(json.dumps(out, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
