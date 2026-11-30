#!/usr/bin/env python3
"""Round-trip complete 79-byte value streams and lossless keys for four pinned 16K groups."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
from time import process_time

import numpy as np

from kv_cert_intervals import distance_upper, down, norm_bounds, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_lattice_finite import ShellIndex
from replay_kv_channel_bins import ChannelBins, bin_endpoints
from replay_kv_channel_rank_suffix import RankedKeys, base_lengths
from replay_kv_coded_value_scan import evaluate_group
from replay_kv_decoder_certificates import independent_dense
from replay_kv_decoder_headroom import expand_bf16


def select(ledger):
    with gzip.open(ledger, "rt", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 7168
    selected = []
    for pair in sorted({(r["cohort"], r["workload"]) for r in rows}):
        hard = [r for r in rows if (r["cohort"], r["workload"]) == pair and float(r["retention_floor"]) > .8]
        new = [r for r in hard if r["new_four_backing_at_half"] == "1"]
        selected.append(min(new or hard, key=lambda r: (-float(r["retention_floor"]), r["prompt"],
                            int(r["layer"]), int(r["position"]), int(r["group"]))))
    assert len(selected) == 4
    return selected


def load_trace(folder, manifest, row):
    meta = next(p for p in json.loads(manifest.read_text())["prompts"] if p["id"] == row["prompt"])
    assert meta["workload"] == row["workload"] and meta["split"] == "evaluation"
    folder = folder / row["prompt"]
    hashes = json.loads((folder / "complete.json").read_text())["layer_file_sha256"]
    assert len(hashes) == 28 and sha256(b"".join(bytes.fromhex(hashes[f"layer_{i:02}.npz"])
                                                for i in range(28))).hexdigest() == meta["layers_sha256"]
    filename = f"layer_{int(row['layer']):02}.npz"
    path = folder / filename
    assert sha256(path.read_bytes()).hexdigest() == hashes[filename]
    group, n = int(row["group"]), int(row["position"])
    slot = meta["query_positions"].index(n)
    with np.load(path, allow_pickle=False) as data:
        assert data["query_positions"].tolist() == meta["query_positions"]
        keys = np.ascontiguousarray(data["k"][:n + 1, group])
        values = np.ascontiguousarray(data["v"][:n + 1, group])
        queries = expand_bf16(data["q"][slot, 6 * group:6 * (group + 1)])
    return keys, values, queries, hashes[filename]


def key_roundtrip(words):
    n = len(words) - 1
    complete = n // 128
    sealed = words[:128 * complete]
    packed, _ = RankedKeys.encode(sealed, ChannelBins.encode(sealed, 8))
    valid = np.flatnonzero(~packed.raw_tag)
    restored = np.empty_like(words)
    records = restored[:len(sealed)].reshape(complete, 128, 128)
    records[packed.raw_tag] = packed.raw_exceptions
    lo, hi, codes = packed.fields.fields(slice(len(valid)))
    lower, upper = bin_endpoints(lo, hi, codes, 8)
    for i, record in enumerate(valid):
        records[record] = packed.suffix.read(record, lower[i], upper[i])
    restored[len(sealed):] = words[len(sealed):]  # raw tail and current key
    assert np.array_equal(restored, words)
    charge = sum(base_lengths(n, complete, len(valid), 8)) + sum(packed.suffix.storage_cost(complete))
    return expand_bf16(restored), charge


class DecodedStream:
    def __init__(self, decoded):
        self.decoded = decoded

    def values_for_query(self, count, current):
        assert count == len(self.decoded) - 1 and np.array_equal(self.decoded[-1], current)
        return self.decoded


def run(args):
    folder, manifest, row = args
    words, value_words, queries, source_hash = load_trace(folder, manifest, row)
    keys, key_bytes = key_roundtrip(words)
    assert key_bytes == int(row["full_key_bytes"])
    raw = expand_bf16(value_words)
    n = len(raw) - 1
    start = process_time()
    index = ShellIndex()
    built = process_time()
    payload = b"".join(index.encode(v.tolist()) for v in value_words[:-1])
    encoded = process_time()
    assert len(payload) == 79 * n
    decoded = np.empty_like(raw)
    for i in range(n):
        decoded[i] = index.decode(payload[79 * i:79 * (i + 1)])
    decoded[-1] = raw[-1]
    finished = process_time()
    lower, upper = norm_bounds(raw[:-1])
    residual = distance_upper(raw[:-1], decoded[:-1])
    row_bounds = up(np.divide(residual, lower, out=np.zeros_like(lower), where=lower > 0))
    assert np.all((lower > 0) | (residual == 0)) and row_bounds.max() < down(.044940)
    out, numeric, retry = evaluate_group(queries, keys, raw[-1], {"lattice": DecodedStream(decoded)},
                                         (lower.max(), upper.max()))["lattice"]
    total = up(up(.045) + numeric)
    assert out is not None and not retry and total < down(.05)
    dense = independent_dense(queries, keys, raw)
    reference = dense_reference_bounds(queries, keys, raw)
    error_lo, error_hi = reference_error_bounds(out, reference)
    assert len(error_hi) == 6 and np.all(error_hi <= total)
    return {
        **{k: row[k] for k in ("cohort", "workload", "prompt")},
        **{k: int(row[k]) for k in ("layer", "position", "group")},
        "retention_floor": float(row["retention_floor"]), "source_layer_sha256": source_hash,
        "value_payload_sha256": sha256(payload).hexdigest(), "full_key_bytes": key_bytes,
        "value_bytes": len(payload), "norm_bytes": 16, "backing_bytes": key_bytes + len(payload) + 16,
        "dense_bytes": 512 * n, "max_row_relative_error_upper": float(row_bounds.max()),
        "numeric_upper": numeric, "exact_shift_retry": retry, "certified_upper": float(total),
        "dense_error_lower_per_head": error_lo.tolist(), "dense_error_upper_per_head": error_hi.tolist(),
        "binary64_dense_error_per_head": (np.linalg.norm(out - dense, axis=1) /
                                          np.linalg.norm(raw, axis=1).max()).tolist(),
        "cpu_seconds": {"build_shared_index": built - start, "encode_rows": encoded - built,
                        "decode_rows": finished - encoded},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--follow-up", type=Path, required=True)
    parser.add_argument("--artifacts", type=Path, default=Path("artifacts"))
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    ledger = args.artifacts / "kv_decoder_lattice_finite_groups_16k.csv.gz"
    jobs = []
    for row in select(ledger):
        follow = row["cohort"] == "follow-up"
        suffix = "_follow_up" if follow else ""
        manifest = args.artifacts / f"kv_decoder_trace_manifest_16k{suffix}.json"
        jobs.append((args.follow_up if follow else args.traces, manifest, row))
    if args.workers == 1:
        output = [run(job) for job in jobs]
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            output = list(pool.map(run, jobs))
    report = {
        "selection": "One group per cohort/workload. Among retention floors above 80%, prefer new coverage "
                     "at 50% against the four backing policies. Within that set maximize retention floor, "
                     "breaking ties by prompt, layer, position, and KV group.",
        "ledger_sha256": sha256(ledger.read_bytes()).hexdigest(), "groups": output,
        "timing": "CPU process seconds for the Python/NumPy reference, excluding key reconstruction, attention "
                  "and independent dense checks. Index build is a one-time cost. These times vary by run.",
    }
    args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
