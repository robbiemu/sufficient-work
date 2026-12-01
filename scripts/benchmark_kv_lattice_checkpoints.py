#!/usr/bin/env python3
"""Profile and verify an order-preserving checkpoint decoder for 79-byte KV values."""

import argparse
import cProfile
from hashlib import sha256
import json
from pathlib import Path
import platform
import pstats
import random
from time import process_time
import tracemalloc

import numpy as np

from kv_lattice_checkpoints import CheckpointShellIndex, DirectShellIndex
from kv_lattice_finite import ShellIndex
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer


def timed(task):
    start = process_time()
    value = task()
    return value, process_time() - start


def sample(traces, artifacts, count):
    streams = []
    for cohort, root in zip(("original", "follow-up"), traces, strict=True):
        manifest = cohort_manifest(artifacts, cohort)
        for prompt in sorted(manifest.values(), key=lambda row: row["id"]):
            if prompt["split"] != "evaluation" or prompt["split_index"] != 0:
                continue
            folder = root / prompt["id"]
            local = json.loads((folder / "prompt.json").read_text())
            if local["id"] != prompt["id"]:
                raise ValueError(f"wrong pinned prompt at {folder}")
            hashes = prompt_layer_hashes(folder, local, manifest)
            filename = "layer_13.npz"
            with verified_layer(folder / filename, hashes) as data:
                v = data["v"]
                n = data["query_positions"].tolist()[0]
                if (v.dtype != np.uint16 or v.shape != (prompt["length"], 2, 128)
                        or data["query_positions"].tolist() != prompt["query_positions"] or not 0 < count <= n):
                    raise ValueError(f"unexpected BF16 capture at {folder}")
                raw = v[np.arange(count) * n // count, 0]
            streams.append(({"cohort": cohort, "workload": prompt["workload"], "prompt": prompt["id"],
                             "group": 0, "layer": 13, "rows": count, "source_sha256": hashes[filename]}, raw.tolist()))
    if len(streams) != 4:
        raise ValueError("expected one held-out stream per cohort/workload")
    return streams


def profile(task, names):
    run = cProfile.Profile()
    run.runcall(task)
    stats = pstats.Stats(run)
    return {"profile_total_seconds": stats.total_tt, "functions": {
        label: {"calls": sum(e[1] for e in matches), "self_seconds": sum(e[2] for e in matches),
                "cumulative_seconds": sum(e[3] for e in matches)}
        for label in names
        if (matches := [entry for key, entry in stats.stats.items() if key[-1] == label])
    }}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("follow_up", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--rows", type=int, default=1024, help="Uniformly spaced rows per held-out stream.")
    parser.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    args = parser.parse_args()

    samples = sample((args.original, args.follow_up), args.artifacts, args.rows)
    baseline, original_setup = timed(ShellIndex)
    indexed, checkpoint_setup = timed(CheckpointShellIndex)
    direct, direct_setup = timed(DirectShellIndex)
    runs, packed_samples = [], []
    for item, words in samples:
        payload, encode = timed(lambda: [baseline.encode(row) for row in words])
        decoded, decode = timed(lambda: [baseline.decode(row) for row in payload])
        first, cold = timed(lambda: [indexed.decode(row) for row in payload])
        second, warm = timed(lambda: [indexed.decode(row) for row in payload])
        regenerated, repack = timed(lambda: [indexed.encode(row) for row in words])
        direct_decode, direct_decode_time = timed(lambda: [direct.decode(row) for row in payload])
        direct_encode, direct_encode_time = timed(lambda: [direct.encode(row) for row in words])
        if (decoded != first or first != second or first != direct_decode
                or regenerated != payload or direct_encode != payload):
            raise ArithmeticError("checkpoint payload or reconstructed rows differ from the reference")
        runs.append({**item, "cpu_seconds": {"encode": encode, "decode": decode, "checkpoint_encode": repack,
                                           "checkpoint_decode_first": cold, "checkpoint_decode_second": warm,
                                           "direct_encode": direct_encode_time, "direct_decode": direct_decode_time},
                     "pack_sha256": sha256(b"".join(payload)).hexdigest(),
                     "decode_sha256": sha256(np.asarray(decoded, dtype="<f8").tobytes()).hexdigest()})
        packed_samples.append(payload)

    total = baseline.suffix[0][baseline.limit]
    rng = random.Random(168924)
    ranks = [0, 1, total - 2, total - 1] + [rng.randrange(total) for _ in range(64)]
    for rank in ranks:
        a, b = baseline.product_point(rank), indexed.product_point(rank)
        if a != b or indexed.product_rank(b) != rank or direct.product_point(rank) != a or direct.product_rank(a) != rank:
            raise ArithmeticError("checkpoint rank and unrank are not byte-identical")
    edge_rows = [
        [0] * 128, [0x8000] * 128, [0, 1, 0x8000, 0x8001] * 32,
        [0x7f7f, 0xff7f] * 64, [1, 0x7f7f] * 64,
    ]
    for row in edge_rows:
        packed = baseline.encode(row)
        if (indexed.encode(row) != packed or direct.encode(row) != packed
                or indexed.decode(packed) != baseline.decode(packed) or direct.decode(packed) != baseline.decode(packed)):
            raise ArithmeticError("checkpoint BF16 edge rows differ")

    names = ("nearest_block", "best_golay_mask", "product_rank", "product_point", "shell_point", "count")
    pack_profile = profile(lambda: [baseline.encode(row) for row in samples[0][1][:128]], names)
    unpack_profile = profile(lambda: [baseline.decode(row) for row in packed_samples[0][:128]], names)
    indexed.product_checkpoints.cache_clear()
    indexed.coordinate_checkpoints.cache_clear()
    memory_rows = packed_samples[0][:512]
    tracemalloc.start()
    for row in memory_rows:
        indexed.decode(row)
    current, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    result = {
        "machine": platform.machine(), "python": platform.python_version(),
        "index_setup_cpu_seconds": {"reference": original_setup, "checkpoint": checkpoint_setup, "direct": direct_setup},
        "cold_allocation_after_rows": len(memory_rows), "allocation_bytes_current": current,
        "allocation_bytes_peak": peak, "checkpoint_stride": indexed.stride,
        "product_cache": indexed.product_checkpoints.cache_info()._asdict(),
        "coordinate_cache": indexed.coordinate_checkpoints.cache_info()._asdict(),
        "encode_profile_first_128_rows": pack_profile, "decode_profile_first_128_rows": unpack_profile,
        "exact_rank_checks": len(ranks), "bf16_edge_rows": len(edge_rows), "streams": runs,
    }
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
