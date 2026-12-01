#!/usr/bin/env python3
"""Pack and decode every chronological V stream from the pinned selective-lattice replay."""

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
from tempfile import NamedTemporaryFile
from time import perf_counter

import numpy as np

from kv_lattice_native import NativeLatticeCodec
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer


def digest(data):
    return sha256(data).hexdigest()


@cache
def native(path):
    return NativeLatticeCodec(path)


@cache
def manifest(artifacts, cohort):
    return cohort_manifest(artifacts, cohort)


@cache
def layer_hashes(root, artifacts, cohort, prompt):
    pinned = manifest(artifacts, cohort)
    local = json.loads((root / prompt / "prompt.json").read_bytes())
    if local["id"] != prompt or local["split"] != "evaluation":
        raise ValueError("wrong held-out capture")
    return prompt_layer_hashes(root / prompt, local, pinned)


def run_layer(job):
    cohort, root, prompt, layer, rows, args = job
    filename = f"layer_{layer:02}.npz"
    hashes = layer_hashes(root, args.artifacts, cohort, prompt)
    meta = manifest(args.artifacts, cohort)[prompt]
    with verified_layer(root / prompt / filename, hashes) as data:
        values = data["v"]
        positions = data["query_positions"].tolist()
        if (values.shape != (meta["length"], 2, 128) or values.dtype != np.uint16
                or positions != meta["query_positions"]):
            raise ValueError(f"incorrect BF16 capture in {root / prompt / filename}")
    out = []
    for group, audit in sorted(rows.items()):
        n = audit["rows"]
        ref = audit["79"]
        if (n != max(positions) or n != ref["rows"] or hashes[filename] != audit["source_layer_sha256"]):
            raise ValueError("stream source, length or group differs from archive")
        words = np.ascontiguousarray(values[:n, group])
        packed, wide = native(args.library).pack_with_stats(words)
        decoded = native(args.library).decode(packed)
        raw_hash = digest(words.astype("<u2", copy=False).tobytes())
        pack_hash = digest(packed.tobytes())
        decoded_hash = digest(decoded.astype("<f8", copy=False).tobytes())
        name = f"{cohort}__{prompt}__{layer}__{group}"
        if decoded_hash != ref["decoded_sha256"]:
            raise ArithmeticError(f"full decoded vectors differ for {name}")
        if ref["mode"] == "packed":
            if pack_hash != ref["payload_sha256"]:
                raise ArithmeticError(f"full Python-produced payload differs for {name}")
            spots = 0
        elif ref["mode"] == "exact_points":
            checks = ref["packed_spot_checks"]
            if (len(checks) != 2 or any(
                    not 0 <= int(i) < n or digest(packed[int(i)].tobytes()) != expected for i, expected in checks.items())):
                raise ArithmeticError(f"independently Python-ranked rows differ for {name}")
            spots = len(checks)
        else:
            raise ValueError(f"unknown archived representation {ref['mode']}")
        if args.payload_dir:
            with NamedTemporaryFile("wb", dir=args.payload_dir, delete=False, suffix=".partial") as tmp:
                tmp.write(packed.tobytes())
            Path(tmp.name).replace(args.payload_dir / (name + ".u8"))
        out.append({"cohort": cohort, "workload": meta["workload"], "prompt": prompt, "layer": layer,
                    "group": group, "rows": n, "source_layer_sha256": hashes[filename],
                    "bf16_le_sha256": raw_hash, "payload_sha256": pack_hash, "decoded_f64_le_sha256": decoded_hash,
                    "archive_mode": ref["mode"], "python_ranked_spot_rows": spots, "wide_integer_rows": wide})
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("original", type=Path)
    ap.add_argument("follow_up", type=Path)
    ap.add_argument("library", type=Path)
    ap.add_argument("ledger", type=Path)
    ap.add_argument("summary", type=Path)
    ap.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--payload-dir", type=Path, help="Optionally retain canonical .u8 streams for further replays.")
    args = ap.parse_args()
    if args.payload_dir:
        args.payload_dir.mkdir(parents=True, exist_ok=True)
    source = args.artifacts / "kv_decoder_selective_lattice_groups_16k.jsonl.gz"
    by_layer = defaultdict(dict)
    seen = defaultdict(set)
    root = {"original": args.original, "follow-up": args.follow_up}
    with gzip.open(source, "rt") as f:
        for row in map(json.loads, f):
            cohort, prompt, layer, group, pos = (row[k] for k in ("cohort", "prompt", "layer", "group", "position"))
            identity = cohort, prompt, layer
            queries = seen[(*identity, group)]
            if pos in queries:
                raise ValueError("duplicate archived query identity")
            queries.add(pos)
            if "stream_audit" in row:
                if group in by_layer[identity]:
                    raise ValueError("duplicate stream audit")
                by_layer[identity][group] = row["stream_audit"]
    expected = {(cohort, prompt, layer, group): set(meta["query_positions"]) for cohort in root
                for prompt, meta in manifest(args.artifacts, cohort).items() if meta["split"] == "evaluation"
                for layer in range(28) for group in range(2)}
    if (len(expected) != 1792 or set(seen) != set(expected)
            or any(seen[key] != positions for key, positions in expected.items()) or len(by_layer) != 896
            or any(set(g) != {0, 1} for g in by_layer.values())):
        raise ValueError("the query ledger does not cover the complete held-out cohort")
    jobs = [(cohort, root[cohort], p, layer, data, args) for (cohort, p, layer), data in sorted(by_layer.items())]
    entries, start = [], perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run_layer, job) for job in jobs]
        for i, future in enumerate(as_completed(futures), 1):
            entries.extend(future.result())
            if i == 1 or i % 100 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)} layers verified in {perf_counter() - start:.1f} s", flush=True)
    entries.sort(key=lambda r: tuple(r[k] for k in ("cohort", "workload", "prompt", "layer", "group")))
    with args.ledger.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as packed:
        with TextIOWrapper(packed, encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, list(entries[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(entries)
    n = sum(r["rows"] for r in entries)
    result = {"streams": len(entries), "prompts": len({r["prompt"] for r in entries}), "layers": len(jobs),
              "history_rows": n, "packed_bytes": 79 * n, "dense_bf16_bytes": 256 * n,
              "full_stream_decoded_hashes_matched": len(entries),
              "full_python_packed_stream_hashes_matched": sum(r["archive_mode"] == "packed" for r in entries),
              "full_python_packed_rows": sum(r["rows"] for r in entries if r["archive_mode"] == "packed"),
              "python_ranked_spot_rows_matched": sum(r["python_ranked_spot_rows"] for r in entries),
              "wide_integer_rows": sum(r["wide_integer_rows"] for r in entries),
              "archive_sha256": digest(source.read_bytes()), "ledger_sha256": digest(args.ledger.read_bytes()),
              "manifest_sha256": {p.name: digest(p.read_bytes()) for p in sorted(
                  args.artifacts.glob("kv_decoder_trace_manifest_16k*.json"))}}
    args.summary.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
