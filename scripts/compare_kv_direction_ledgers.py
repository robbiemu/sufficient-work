#!/usr/bin/env python3
"""Pair exact-key and value-summary ledgers on the same decoder queries."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

from summarize_kv_certificate_rows import describe


def load(path):
    open_rows = gzip.open if path.suffix == ".gz" else open
    rows = {}
    with open_rows(path, "rt") as source:
        for line in source:
            row = json.loads(line)
            key = tuple(row[field] for field in ("prompt", "layer", "group", "history"))
            if key in rows or row.get("position", row["history"]) != row["history"]:
                raise ValueError(f"inconsistent query identity in {path}: {key}")
            rows[key] = row
    return rows


def compare(keys, values, joint, *, compact=None, rank=None):
    if any(keys.keys() != ledger.keys() for ledger in (values, joint, compact, rank) if ledger is not None):
        raise ValueError("all ledgers must describe the same evaluation groups")
    panels = {}
    for group, row in keys.items():
        base = row["methods"]["exact_bf16_fixed_int8_values"]
        lossless = row["methods"]["bf16_row_exp_delta_4"]
        prefix = row["methods"]["bf16_exp_delta_prefix_14_block_128"]
        dense = row["history"] * 512
        raw_key_bytes = dense // 2
        fixed = values[group]["methods"]["fixed_int8"]
        # The lossless control skips keys completely at zero value norm.
        # Without a measured full coded scan, substitute the raw cost.
        exact_scan_bytes = {"lossless_key": lossless["key_bytes"] or raw_key_bytes}
        if (base["logical_bytes"] - base["key_bytes"] != fixed["logical_bytes"] - fixed["key_bytes"]
                or not fixed["verified"]
                or not all(item["verified"] for item in (base, lossless, prefix))
                or joint[group]["dense_bytes"] != dense):
            raise ValueError(f"inconsistent dense or fixed-value controls for {group}")
        result = panels.setdefault(row["workload"], {})
        variant_bytes = {"fixed_int8": fixed["logical_bytes"], "lossless_key_fixed_int8": lossless["logical_bytes"],
                         "hybrid_key_fixed_int8": prefix["logical_bytes"]}
        if rank is not None:
            methods = rank[group]["methods"]
            if not all(methods[bits]["verified"] for bits in ("8", "9")):
                raise ValueError(f"uncertified rank-suffix key output for {group}")
            exact_scan_bytes["full_rank8_key"] = methods["8"]["stored_key_bytes"]
            for bits in ("8", "9"):
                variant_bytes[f"selective_rank{bits}_key_fixed_int8"] = methods[bits]["logical_kv_bytes"]
        for name in ("adaptive_4_6_8", "adaptive_4_6_8_records_128"):
            entry = values[group]["methods"][name]
            passes = entry.get("key_scans", 1 + int(entry["exact_shift_retry"]))
            if not entry["verified"] or entry["key_bytes"] != passes * raw_key_bytes:
                raise ValueError(f"adaptive value control disagrees for {group}")
            variant_bytes[name] = entry["logical_bytes"]
            for codec, encoded_bytes in exact_scan_bytes.items():
                variant_bytes[f"{codec}_{name}"] = entry["logical_bytes"] + passes * (encoded_bytes - raw_key_bytes)
        variants = {name: joint[group]["methods"][name] for name in ("mean_32_int8_score1", "mean_128_int8_score1")}
        if compact is not None:
            for name in ("classes16_32_int8_score1_half_headers", "classes16_128_int8_score1_half_headers"):
                variants[name] = compact[group]["methods"][name]
        for variant, entry in variants.items():
            if entry["key_bytes"] != raw_key_bytes or not 0. <= entry["certified_upper"] <= .05:
                raise ValueError(f"joint summary control disagrees for {group}")
            total = entry["modeled_total_bytes"]
            variant_bytes[variant] = total
            passes = 3 if entry["dense_retry_bytes"] else 1
            for codec, encoded_bytes in exact_scan_bytes.items():
                variant_bytes[f"{codec}_{variant}"] = total + passes * (encoded_bytes - raw_key_bytes)
        for name, cost in variant_bytes.items():
            result.setdefault(name, []).append(cost / dense)
    return {workload: {name: describe(shares) for name, shares in methods.items()}
            for workload, methods in panels.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refined_keys", type=Path)
    parser.add_argument("coded_values", type=Path)
    parser.add_argument("joint_summary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--compact-joint", type=Path)
    parser.add_argument("--rank-keys", type=Path)
    args = parser.parse_args()
    inputs = [args.refined_keys, args.coded_values, args.joint_summary]
    keys, values, joint = map(load, inputs)
    compact = None if args.compact_joint is None else load(args.compact_joint)
    rank = None if args.rank_keys is None else load(args.rank_keys)
    inputs.extend(path for path in (args.compact_joint, args.rank_keys) if path is not None)
    report = dict(groups=len(keys), panels=compare(keys, values, joint, compact=compact, rank=rank),
                  input_sha256=[sha256(path.read_bytes()).hexdigest() for path in inputs],
                  scope="A composed exact key scan replaces raw key bytes on every charged pass, including retries. "
                        "All other policy charges remain in the source ledgers. Each full rank pass charges all stored key bytes. "
                        "Reported quantities are shares of dense BF16 K/V.")
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
