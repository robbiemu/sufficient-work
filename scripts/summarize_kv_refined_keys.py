#!/usr/bin/env python3
"""Pair the raw-plane and compact-exponent replay ledgers."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from replay_kv_refined_key_scan import describe, line_bytes, percentile, summarize


def load(path):
    rows = {}
    with path.open() as source:
        for line in source:
            row = json.loads(line)
            key = tuple(row[k] for k in ("prompt", "layer", "position", "group"))
            if key in rows:
                raise ValueError(f"duplicate group in {path}: {key}")
            rows[key] = row
    counts = Counter(row["workload"] for row in rows.values())
    if counts != {"pg19": 1792, "ruler": 1792}:
        raise ValueError(f"unexpected workload sizes in {path}: {counts}")
    return rows


def merge_rows(root, name):
    plane_path, exp_path, hybrid_path = (
        root / f"{name}{kind}.jsonl" for kind in ("", "-exp4", "-hybrid14")
    )
    raw, exp, hybrid_actual = map(load, (plane_path, exp_path, hybrid_path))
    if not raw.keys() == exp.keys() == hybrid_actual.keys():
        raise ValueError("replays do not have identical query groups")

    ledger_fields = {"key_bytes", "key_aligned_64_bytes", "key_aligned_128_bytes",
                     "logical_bytes", "exponent_escape_bytes"}
    for key, raw_row in raw.items():
        n = raw_row["history"]
        methods = raw_row["methods"]
        base = methods["exact_bf16_fixed_int8_values"]
        exponent_method = exp[key]["methods"]["bf16_row_exp_delta_4"]
        actual = hybrid_actual[key]["methods"]["bf16_exp_delta_prefix_14_block_128"]
        escape = exponent_method["exponent_escape_bytes"]
        if any(exponent_method[k] != base[k] for k in base.keys() - ledger_fields):
            raise ArithmeticError(f"exact exponent scan did not match exact BF16 scoring in {key}")
        methods["bf16_row_exp_delta_4"] = exponent_method
        for bits in (13, 14, 15):
            for block in (1, 128):
                method = methods[f"bf16_prefix_{bits}_block_{block}"]
                d = method.copy()
                extra_exponents = escape - 63 * n
                d["key_bytes"] += extra_exponents
                d["logical_bytes"] += extra_exponents
                d["exponent_escape_bytes"] = escape
                for align in (64, 128):
                    replacement = sum(line_bytes(length, align) for length in (n, 64 * n, escape))
                    d[f"key_aligned_{align}_bytes"] += replacement - 8 * line_bytes(16 * n, align)
                if (bits, block) == (14, 128) and d != actual:
                    mismatch = {f: (d.get(f), actual.get(f)) for f in set(d) | set(actual) if d.get(f) != actual.get(f)}
                    raise ArithmeticError(f"hybrid word/ledger equivalence failed for {key}: {mismatch}")
                methods[f"bf16_exp_delta_prefix_{bits}_block_{block}"] = d

    panels = summarize(list(raw.values()), 2048)
    for workload, panel in panels.items():
        rows = [row for row in raw.values() if row["workload"] == workload]
        clusters = [np.flatnonzero([row["prompt"] == p for row in rows]) for p in panel["prompts"]]
        rng = np.random.default_rng(20261130)
        resamples = [np.concatenate([clusters[i] for i in draw])
                     for draw in rng.integers(len(clusters), size=(2048, len(clusters)))]
        for bits in (13, 14, 15):
            for block in (1, 128):
                for codec in ("bf16_prefix", "bf16_exp_delta_prefix"):
                    method = f"{codec}_{bits}_block_{block}"
                    reread = []
                    for row in rows:
                        record = row["methods"][method]
                        n, refined = row["history"], record["refined_keys"]
                        if codec == "bf16_prefix":
                            extras = 16 * bits * refined
                        else:
                            extras = (16 * bits - 63) * refined + min(record["exponent_escape_bytes"], 127 * refined)
                        reread.append((record["key_bytes"] + extras) / n)
                    panel["methods"][method]["prefix_reread_upper_bytes_per_token"] = describe(reread)
                    sample_values = np.asarray(reread)
                    sample_p95 = [percentile(sample_values[draw], 0.95) for draw in resamples]
                    panel["methods"][method]["prefix_reread_upper_p95_cluster_interval"] = [
                        percentile(sample_p95, .025), percentile(sample_p95, .975)]
    return {
        "panels": panels,
        "inputs": {path.name: sha256(path.read_bytes()).hexdigest() for path in (plane_path, exp_path, hybrid_path)},
        "appended_rows": json.loads(exp_path.with_suffix(".json").read_text())["append_ledger"]["historical_appended_rows"],
        "groups_with_hybrid_equivalence_check": len(raw),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    summary = {
        "study": "Certified six-head grouped-query fixed-value replay at width 128 and nominal 16K history",
        "target_normalized_l2_error": 0.05,
        "baseline_historical_key_bytes_per_token": 256,
        "fixed_int8_value_bytes_per_historical_token": 132,
        "fixed_value_norm_metadata_bytes_per_group": 16,
        "current_key_and_value": "Exact and local",
        "key_descriptor_bytes_per_compressed_group": 16,
        "bootstrap_seed": 20261130,
        "bootstrap_draws": 2048,
        "prefix_reread_sensitivity": (
            "Add one full prefix fetch per refined key. For compressed exponents also add the smaller of all "
            "escape bytes and 127 per refined key, an upper bound on selected escapes. Scratch, alignment of "
            "escape revisits, and hypothetical exact-integer rereads are outside this sensitivity."
        ),
        "paired_hybrid_rule": (
            "Preserve all sign and fraction bits and only replace the eight raw exponent planes with row "
            "maximum exponents, packed deltas and implied chronological escapes. Each initial and refined "
            "key word and hence all scores, decisions and certificates remain the same. Derived comparisons "
            "include 13- and 15-bit hybrid widths and 14-bit token refinement. The 14-bit hybrid 128-token "
            "arm also ran directly on both entire rounds and was checked against the paired prediction."
        ),
        "rounds": {name: merge_rows(args.root, name) for name in ("original", "fresh")},
    }
    args.output.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
