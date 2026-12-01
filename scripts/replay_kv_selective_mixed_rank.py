#!/usr/bin/env python3
"""Replay mixed-radix key refinements on the residual 44% lattice-value frontier."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
from statistics import median

import numpy as np

from analyze_kv_lattice_frontier import IDENTITY, identity, read_groups
from kv_bf16_rank_suffix import RankSuffix, bf16_bin_orders
from kv_cert_intervals import distance_upper, norm_bounds, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_selective_lattice_points import represented_rows
from kv_trace_provenance import cohort_manifest, prompt_layer_hashes, verified_layer
from replay_kv_channel_bins import ChannelBins
from replay_kv_channel_rank_suffix import RankedKeys
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_mixed_rank_suffix import pack_reference, unpack_reference
from replay_kv_selective_lattice import LATTICE_FACTOR, index, joint, lattice_scales


ROOT = Path(__file__).resolve().parents[1]
PAGE = 128
LIMIT = 44
INPUTS = ("kv_lattice_target_groups_16k.csv.gz",
          "kv_decoder_selective_lattice_groups_16k.jsonl.gz",
          "kv_decoder_mixed_rank_suffix_groups_16k.jsonl.gz")


@dataclass(frozen=True)
class MixedRankSuffix(RankSuffix):
    original: np.ndarray

    def read(self, record, lower, upper):
        start, stop = self.offsets[record:record + 2]
        first, last = bf16_bin_orders(lower, upper)
        words = unpack_reference(self.payload[start:stop].tobytes(), first, last)
        if not np.array_equal(words, self.original[record]):
            raise ArithmeticError("serving mixed-radix decode changed a source BF16 key")
        return words


def mixed_keys(words):
    sealed = words[:len(words) // PAGE * PAGE]
    records = sealed.reshape(-1, PAGE, PAGE)
    ordinary, (valid, lower, upper) = RankedKeys.encode(sealed, ChannelBins.encode(sealed, 8))
    payload = bytearray()
    offsets = [0]
    padding = 0
    packed_index = 0
    for p, record in enumerate(records):
        if not ordinary.raw_tag[p]:
            first, last = bf16_bin_orders(lower[packed_index], upper[packed_index])
            packed, bits = pack_reference(record, first, last)
            payload.extend(packed)
            padding += 8 * len(packed) - bits
            packed_index += 1
        offsets.append(len(payload))
    if packed_index != len(valid) or len(payload) > np.iinfo(np.uint32).max:
        raise ArithmeticError("mixed suffix directory has invalid offsets")
    if np.any(np.diff(offsets) > np.diff(ordinary.suffix.offsets.astype(np.int64))):
        raise ArithmeticError("a mixed suffix grew relative to separate ranks")
    return replace(ordinary, suffix=MixedRankSuffix(
        np.frombuffer(bytes(payload), dtype=np.uint8), np.array(offsets, dtype="<u4"), padding, records,
    ))


def targets(artifacts):
    old, original, mixed = (read_groups(artifacts / name) for name in INPUTS)
    if len(old) != 7168 or old.keys() != original.keys() or old.keys() != mixed.keys():
        raise ValueError("expected identical identities in all three 16K ledgers")
    jobs = {}
    excluded = []
    for key, item in old.items():
        if item["uncovered_44"] != "1":
            continue
        n = int(key[4])
        limit = LIMIT * 512 * n // 100
        prior = original[key]["79"]
        if len(prior["certified_per_head"]) != 6 or max(prior["certified_per_head"]) > .05:
            raise ArithmeticError("the selective lattice control was uncertified")
        if prior["backing_bytes"] <= limit:
            continue
        if prior["exact_integer_retry"] or prior["precision_completion_key_bytes"]:
            raise ValueError("the reprice requires no repeated visits to an opened key page")
        gains = mixed[key]
        if (gains["ordinary_key_bytes"] != int(item["full_key_bytes"])
                or prior["value_bytes"] != n * 79 or original[key]["dense_bytes"] != n * 512):
            raise ValueError("archived key or value bills disagree")
        shortfall = prior["backing_bytes"] - limit
        if shortfall > gains["compact_saving_bytes"]:
            excluded.append((*key, shortfall, gains["compact_saving_bytes"]))
        else:
            jobs[key] = (prior, gains)
    if len(jobs) + len(excluded) != 128:
        raise ValueError("the residual 44% target set changed")
    return jobs, excluded


def replay_stream(job):
    stream, rows, roots, artifacts, library = job
    cohort, workload, prompt, layer, group = stream
    manifest = cohort_manifest(artifacts, cohort)
    folder = roots[cohort] / prompt
    meta = json.loads((folder / "prompt.json").read_text())
    if meta["id"] != prompt or meta["workload"] != workload or meta["split"] != "evaluation":
        raise ValueError("an archived group is outside the pinned evaluation panel")
    hashes = prompt_layer_hashes(folder, meta, manifest)
    filename = f"layer_{int(layer):02d}.npz"
    g = int(group)
    stop = max(int(key[4]) for key, _ in rows)
    with verified_layer(folder / filename, hashes) as f:
        k, v, q, p = (f[name] for name in ("k", "v", "q", "query_positions"))
        if (p.tolist() != meta["query_positions"] or k.shape != v.shape or k.shape != (meta["length"], 2, PAGE)
                or q.shape != (len(p), 12, PAGE) or any(a.dtype != np.uint16 for a in (k, v, q))):
            raise ValueError("invalid pinned trace shape or dtype")
        words, value_words = (np.ascontiguousarray(a[:stop + 1, g]) for a in (k, v))
        queries = expand_bf16(q[:, 6*g:6*(g+1)])
    raw = expand_bf16(value_words)
    lo, hi = norm_bounds(raw)
    represented, codes, audit = represented_rows(value_words[:stop], lo[:stop], hi[:stop], library, index,
                                                  "/".join(stream))
    radius = np.where(codes == 0, 0., up(LATTICE_FACTOR * lattice_scales(codes)))
    decoded_norms = norm_bounds(represented)[1]
    if np.any(distance_upper(raw[:stop], represented) > radius):
        raise ArithmeticError("lattice covering bound failed before use of mixed keys")
    packed = mixed_keys(words[:stop])
    results = []
    for key, (prior, prices) in rows:
        n = int(key[4])
        query = queries[p.tolist().index(n)]
        adaptive, charge = joint(query, words, n, raw[n], (lo[:n].max(), hi[:n].max()), represented,
                                 decoded_norms, radius, packed, 79)
        if (charge["decoded_output_sha256"] != prior["decoded_output_sha256"]
                or charge["certified_per_head"] != prior["certified_per_head"]
                or any(charge[field] != prior[field] for field in (
                    "rank_directory_read", "refined_keys", "refinement_batches", "value_reread_bytes",
                    "bin_reread_bytes", "exact_integer_retry", "precision_completion_key_bytes"
                ))):
            raise ArithmeticError(f"changing key rank packing changed proof decisions at {key}")
        if (sum(packed.suffix.storage_cost(n // PAGE)) != prices["mixed_rank_bytes"] + 4 * (n // PAGE + 1)
                or prior["backing_bytes"] - charge["backing_bytes"] !=
                   prior["rank_payload_read"] - charge["rank_payload_read"]
                or not 0 <= prior["backing_bytes"] - charge["backing_bytes"] <= prices["compact_saving_bytes"]
                or not 0 <= prior["aligned_backing_bytes"] - charge["aligned_backing_bytes"] <= prices["padded_saving_bytes"]):
            raise ArithmeticError("replayed selective saving is inconsistent with the full compact suffix")
        ref = dense_reference_bounds(query, expand_bf16(words[:n + 1]), raw[:n + 1])
        directed = reference_error_bounds(adaptive.output, ref)[1]
        if np.any(directed < 0.) or np.any(directed > adaptive.upper):
            raise ArithmeticError("an independent dense head exceeded the mixed-key certificate")
        results.append({
            **dict(zip(IDENTITY, key, strict=True)), "dense_bytes": 512 * n, "source_sha256": hashes[filename],
            "old_backing_bytes": prior["backing_bytes"], "old_aligned_backing_bytes": prior["aligned_backing_bytes"],
            "full_mixed_compact_saving_bytes": prices["compact_saving_bytes"],
            "full_mixed_padded_saving_bytes": prices["padded_saving_bytes"],
            "lattice_payload_spot_checks": audit["packed_spot_checks"],
            "directed_dense_error_upper": directed.tolist(), **charge,
        })
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("follow_up", type=Path)
    parser.add_argument("library", type=Path)
    parser.add_argument("ledger", type=Path)
    parser.add_argument("summary", type=Path)
    parser.add_argument("--artifacts", type=Path, default=ROOT / "artifacts")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    jobs, excluded = targets(args.artifacts)
    by_stream = defaultdict(list)
    for key, job in sorted(jobs.items()):
        by_stream[key[:4] + key[5:]].append((key, job))
    roots = {"original": args.original, "follow-up": args.follow_up}
    tasks = [(stream, rows, roots, args.artifacts, args.library) for stream, rows in sorted(by_stream.items())]
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for batch in pool.map(replay_stream, tasks):
            results.extend(batch)
            print(f"{len(results)}/{len(jobs)} audited mixed-suffix groups", flush=True)
    results.sort(key=identity)
    if len(results) != len(jobs) or {identity(r) for r in results} != jobs.keys():
        raise ArithmeticError("the replay did not visit all and only the candidates")

    with args.ledger.open("wb") as out, gzip.GzipFile(filename="", fileobj=out, mode="wb", mtime=0) as zipped:
        with io.TextIOWrapper(zipped, encoding="utf-8", newline="") as f:
            for row in results:
                f.write(json.dumps(row, separators=(",", ":"), allow_nan=False) + "\n")
    summary = {
        "budget_percent": LIMIT,
        "remaining_after_old_portfolio_and_resident_79": len(jobs) + len(excluded),
        "excluded_by_full_compact_suffix_savings": len(excluded),
        "exclusions": excluded,
        "replayed_groups": len(results), "replayed_streams": len(tasks),
        "compact_saving_bytes_per_token_median": median(
            (r["old_backing_bytes"] - r["backing_bytes"]) / int(r["position"]) for r in results
        ),
        "recovered_compact": sum(100 * r["backing_bytes"] <= LIMIT * r["dense_bytes"] for r in results),
        "recovered_padded_on_replayed_compact_candidates": sum(
            100 * r["aligned_backing_bytes"] <= LIMIT * r["dense_bytes"] for r in results
        ),
        "full_value_reread_sensitivity_recovered_on_replayed_candidates": sum(
            100 * (r["backing_bytes"] + r["value_reread_bytes"]) <= LIMIT * r["dense_bytes"] for r in results
        ),
        "source_sha256": {name: sha256((args.artifacts / name).read_bytes()).hexdigest() for name in INPUTS},
        "ledger_sha256": sha256(args.ledger.read_bytes()).hexdigest(),
    }
    args.summary.write_text(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
