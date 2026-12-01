#!/usr/bin/env python3
"""Summarize paired, prompt-clustered logical-read results from the KV replays."""

import argparse
from collections import defaultdict
import gzip
import hashlib
import json
from math import ceil
from pathlib import Path

import numpy as np


def percentile(values, p):
    q = min(len(values) - 1, ceil(len(values) * p) - 1)
    return np.partition(values, q)[q].item()


def describe(values):
    series = np.asarray(values)
    return {"p50": float(np.median(series)), "p95": percentile(series, 0.95)}


def read_rows(paths):
    groups = {}
    for path in paths:
        open_rows = gzip.open if path.suffix == ".gz" else open
        with open_rows(path, "rt") as rows:
            for line in rows:
                row = json.loads(line)
                key = tuple(row[name] for name in ("prompt", "layer", "position", "group"))
                if key in groups:
                    raise ValueError(f"duplicate replay group {key}")
                groups[key] = row
    return list(groups.values())


def summarize_panel(rows, bootstrap):
    by_prompt = defaultdict(list)
    by_layer = defaultdict(list)
    for ix, row in enumerate(rows):
        by_prompt[row["prompt"]].append(ix)
        by_layer[row["layer"]].append(ix)
    dense = np.array([row["dense_bytes"] for row in rows])
    prompt_index = [np.array(by_prompt[p]) for p in sorted(by_prompt)]
    rng = np.random.default_rng(20261130)
    prompt_draws = rng.integers(len(prompt_index), size=(bootstrap, len(prompt_index)))
    resamples = [np.concatenate([prompt_index[ix] for ix in draw]) for draw in prompt_draws]
    methods = {}
    for method in rows[0]["methods"]:
        entries = [row["methods"][method] for row in rows]
        byte_count = np.array([entry["logical_bytes"] for entry in entries])
        fraction = byte_count / dense
        p95_bootstrap = [percentile(fraction[index], 0.95) for index in resamples]
        panel = {
            "logical_bytes": describe(byte_count),
            "fraction_of_dense": describe(fraction),
            "prompt_clustered_p95_95_interval": (
                [percentile(p95_bootstrap, 0.025), percentile(p95_bootstrap, 0.975)]
                if p95_bootstrap else None
            ),
            "max_observed_error": max(entry["error"] for entry in entries),
            "dense_completions": sum(entry["dense_completion"] for entry in entries),
            "unverified_outputs": sum(not entry["verified"] for entry in entries),
            "groups_below_dense_bytes": int((byte_count < dense).sum()),
            "tokens": describe([entry["tokens"] for entry in entries]),
            "extents": describe([entry["extents"] for entry in entries]),
            "by_prompt": {p: describe(fraction[i]) for p, i in sorted(by_prompt.items())},
            "by_layer": {str(l): describe(fraction[i]) for l, i in sorted(by_layer.items())},
        }
        if method == "key_scan" or method.startswith("exact_values_"):
            # Sensitivity only. A materialized score writes all historical
            # weights once and reads back the selected weights. Current-token
            # weights and key-sidecar scratch are excluded.
            weights = np.array([row["history"] + entry["tokens"]
                                for row, entry in zip(rows, entries)])
            panel["modeled_fraction_with_weight_scratch"] = {
                fmt: describe((byte_count + 6 * width * weights) / dense)
                for fmt, width in (("binary32", 4), ("binary16", 2))
            }
        methods[method] = panel

    comparisons = {}
    for target, baseline in (("rich_split", "global"), ("rich_joint", "global"),
                             ("int8_refine_1", "exact_values_1"),
                             ("int8_refine_128", "exact_values_128"),
                             ("exact_values_128", "exact_values_1")):
        if target in methods and baseline in methods:
            difference = np.array([
                row["methods"][target]["logical_bytes"] - row["methods"][baseline]["logical_bytes"]
                for row in rows
            ])
            comparisons[f"{target}_minus_{baseline}"] = {
                "byte_difference": describe(difference),
                "less": int((difference < 0).sum()), "equal": int((difference == 0).sum()),
                "more": int((difference > 0).sum()),
            }
    diagnostics = {}
    for key in ("log10_box_mass_inflation_median", "value_radius_over_peak_median",
                "score_radius_p50", "score_radius_p95"):
        values = [row[key] for row in rows if row.get(key) is not None]
        if values:
            diagnostics[key] = describe(values)
    return {
        "groups": len(rows), "prompts": sorted(by_prompt),
        "historical_tokens_min_max": [min(row["history"] for row in rows),
                                      max(row["history"] for row in rows)],
        "methods": methods, "paired_comparisons": comparisons, "diagnostics": diagnostics,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("inputs", type=Path, nargs="+")
    parser.add_argument("--split", default="evaluation")
    parser.add_argument("--bootstrap", type=int, default=2048)
    args = parser.parse_args()
    by_workload = defaultdict(list)
    for row in read_rows(args.inputs):
        if row["split"] == args.split:
            by_workload[row["prompt"].split("-", 1)[0]].append(row)
    if not by_workload:
        raise ValueError(f"no groups for split {args.split}")
    report = {
        "split": args.split, "percentiles": "sample median and nearest-rank p95",
        "bootstrap_draws": args.bootstrap, "bootstrap_seed": 20261130,
        "inputs": [
            {"name": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
            for path in args.inputs
        ],
        "workloads": {name: summarize_panel(rows, args.bootstrap)
                      for name, rows in sorted(by_workload.items())},
    }
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
