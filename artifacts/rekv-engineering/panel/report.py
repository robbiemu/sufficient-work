"""Summarize paired GPU measurements at the case and prompt levels."""

import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path

import numpy as np


def distribution(values):
    x = np.asarray(values)
    if not x.size or not np.all(np.isfinite(x)):
        raise ValueError("expected finite, nonempty samples")
    p50, p95 = np.percentile(x, [50, 95])
    return {"p50": float(p50), "p95": float(p95), "max": float(x.max())}


def comparison(rows, cache, metric, candidate, reference):
    ratios = []
    tail_ratios = []
    latency = defaultdict(list)
    prompt_sum = defaultdict(lambda: np.zeros(2))
    for row in rows:
        measured = row["latency"][cache]
        x = np.asarray(measured[candidate][metric])
        y = np.asarray(measured[reference][metric])
        if x.shape != y.shape or np.any(x <= 0) or np.any(y <= 0):
            raise ValueError("the timing series must be positive and paired")
        p, q = np.median(x), np.median(y)
        latency[candidate].append(p)
        latency[reference].append(q)
        ratios.append(np.median(x / y))
        tail_ratios.append(np.percentile(x / y, 95))
        prompt_sum[row["prompt"]] += (p, q)
    return {
        "case_median_latency_us": {key: distribution(values) for key, values in latency.items()},
        "case_median_paired_ratio": distribution(ratios),
        "case_p95_paired_ratio": distribution(tail_ratios),
        "cases_with_median_paired_ratio_below_1": int(np.count_nonzero(np.asarray(ratios) < 1)),
        "prompts_with_lower_sum_of_case_medians": sum(bool(x < y) for x, y in prompt_sum.values()),
    }


def packed_traffic(row):
    ledger = row["directory_kv_bytes"]
    fixed = row["fixed"]
    compressed = (ledger["packed_payload_bytes"] + ledger["affine_bytes"]
                  + ledger["seal_header_bytes"] + ledger["raw_suffix_bytes"])
    replacement = len(fixed["selected_tiles"]) * 128 * 128 * 4
    fallback = ledger["dense_kv_bytes"] if fixed["fallback_heads"] else 0
    return compressed + replacement + fallback


def group_report(rows):
    if any(max(value) > .05 for row in rows for value in row["directed_normalized_error"].values()):
        raise ValueError("a reported output exceeded the directed cap")
    one = rows[0]
    competitors = [name for name in one["directed_normalized_error"] if name != "fixed"]
    paths = [row["fixed"] if isinstance(row["fixed"], list) else [row["fixed"]] for row in rows]
    fixed = [path for group in paths for path in group]
    result = {
        "cases": len(rows),
        "prompts": len({row["prompt"] for row in rows}),
        "case_fallbacks": sum(any(value["fallback_heads"] for value in group) for group in paths),
        "fallback_heads": sum(value["fallback_heads"] for value in fixed),
        "restored_tiles": distribution([len(value["selected_tiles"]) for value in fixed]),
        "restored_tile_total": sum(len(value["selected_tiles"]) for value in fixed),
        "max_directed_normalized_error": {
            name: float(max(max(row["directed_normalized_error"][name]) for row in rows))
            for name in one["directed_normalized_error"]
        },
        "comparisons": {
            cache: {
                metric: {name: comparison(rows, cache, metric, "fixed", name) for name in competitors}
                for metric in ("event_us", "wall_us")
            }
            for cache in one["latency"]
        },
    }
    if "directory_kv_bytes" in one:
        result["fixed_payload_and_seal_metadata_vs_raw_payload"] = distribution([
            packed_traffic(row) / row["directory_kv_bytes"]["dense_kv_bytes"] for row in rows
        ])
        result["fixed_payload_and_seal_metadata_vs_packed_payload"] = distribution([
            packed_traffic(row) / row["controls_ledger"]["packed_resident_kv_bytes"] for row in rows
        ])
    if "refresh" in one:
        refresh = [row["refresh"] for row in rows]
        reference = "sequential" if "sequential" in one else "fixed"
        matched_fixed = [row[reference] for row in rows]
        result["refresh"] = {
            "case_fallbacks": sum(bool(value["fallback_heads"]) for value in refresh),
            "fallback_heads": sum(value["fallback_heads"] for value in refresh),
            "restored_tile_total": sum(len(value["selected_tiles"]) for value in refresh),
            "frozen_restored_tile_total": sum(len(value["selected_tiles"]) for value in matched_fixed),
            "changed_paths": sum(a["selected_tiles"] != b["selected_tiles"]
                                 for a, b in zip(matched_fixed, refresh)),
            "comparisons": {
                cache: {metric: comparison(rows, cache, metric, "refresh", reference)
                        for metric in ("event_us", "wall_us")}
                for cache in one["latency"]
            },
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--expect", type=int, default=64)
    args = parser.parse_args()
    open_receipt = gzip.open if args.receipt.suffix == ".gz" else open
    with open_receipt(args.receipt, "rt", encoding="utf-8") as stream:
        run = json.loads(next(stream))["run"]
        rows = [json.loads(line) for line in stream]
    identities = {tuple(row[key] for key in ("prompt", "layer", "group", "offset")) for row in rows}
    if len(rows) != args.expect or len(identities) != len(rows):
        raise ValueError("incomplete or duplicated timing panel")
    subsets = defaultdict(list)
    for row in rows:
        workload, layer = row["workload"], row["layer"]
        for label in ("all", workload, f"layer {layer}", f"{workload} layer {layer}"):
            subsets[label].append(row)
        context = next((size for size in (8192, 16384, 24576, 32768, 65536)
                        if row["position"] < size), None)
        if context is not None:
            subsets[f"{context // 1024}K contexts"].append(row)
    print(json.dumps({"run": run, "groups": {key: group_report(value) for key, value in subsets.items()}},
                     allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
