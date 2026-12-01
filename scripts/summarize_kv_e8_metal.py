#!/usr/bin/env python3
"""Compare paired packed and dense GPU times separately from the host guard."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
from statistics import median


def stats(values):
    values = sorted(values)
    return {"p50": median(values), "p95": values[(95 * len(values) + 99)//100 - 1], "maximum": values[-1]}


def group_id(row):
    return tuple(row[k] for k in ("context", "cohort", "workload", "prompt", "layer", "group", "position"))


def aggregate(items):
    groups = [g for item in items for g in item["groups"]]
    if len({group_id(g) for g in groups}) != len(groups):
        raise ValueError("a benchmark panel used the same identity twice")
    modes = tuple(items[0]["latencies_ms"])
    tested = defaultdict(list)
    accurate = defaultdict(list)
    independently_checked = defaultdict(list)
    for row in groups:
        for mode, value in row["metal_bound_via_checked_host_vector"].items():
            maximum = max(value)
            if maximum < 0. or (mode.startswith("tile_e8") and maximum > .05):
                raise ArithmeticError("invalid required guarded Metal output")
            tested[mode].append(maximum)
        for mode, error in row["observed"].items():
            accurate[mode].append(max(error))
        for mode, error in (row["directed"] or {}).items():
            independently_checked[mode].append(max(error))
    read_model = []
    for row in groups:
        if row["model_bytes"]["exact_keys"] != 256*row["position"]:
            raise ValueError("GPU backing model omitted historical exact keys")
        read_model.append(sum(row["model_bytes"].values()) / (512*row["position"]))
    return {
        "queries": len(groups), "launch_batches": len(items), "queries_per_launch": items[0]["batch"],
        "latency_ms_by_mode": {m: stats([i["latencies_ms"][m]["p50"] for i in items]) for m in modes},
        "paired_latency_ratio_vs_mlx_bf16": {
            m: stats([i["latencies_ms"][m]["p50"]/i["latencies_ms"]["mlx_bf16"]["p50"] for i in items])
            for m in modes if m != "mlx_bf16"},
        "paired_deferred_ratio_vs_row_inverse": stats([
            i["latencies_ms"]["tile_e8_deferred_inverse"]["p50"] / i["latencies_ms"]["tile_e8_row_inverse"]["p50"]
            for i in items]),
        "host_guarded_max_by_mode": {m: max(v) for m, v in tested.items()},
        "host_guarded_hits_by_mode": {m: sum(x <= .05 for x in v) for m, v in tested.items()},
        "binary64_dense_error_max_by_mode": {m: max(v) for m, v in accurate.items()},
        "binary64_dense_error_above_target_by_mode": {m: sum(x > .05 for x in v) for m, v in accurate.items()},
        "independent_directed_max_by_mode": {m: max(v) for m, v in independently_checked.items()},
        "independent_directed_groups": max(map(len, independently_checked.values()), default=0),
        "max_deferred_vs_row_error": max(g["row_vs_deferred"] for g in groups),
        "cpu_mask_and_guard_seconds": stats([g["cpu_mask_and_output_guard_s"] for g in groups]),
        "cpu_seal_seconds": stats([g["cpu_seal_s"] for g in groups]),
        "packed_pages": stats([g["packed_pages"] for g in groups]),
        "raw_pages": stats([g["raw_pages"] for g in groups]),
        "mean_only_pages": stats([g["mean_only_pages"] for g in groups]),
        "historical_backing_fraction_of_dense": stats(read_model),
        "intermediate_partial_array_bytes": stats([i["partials_bytes"] for i in items]),
        "explicit_scores_and_weights_buffer_bytes_per_launch":
            [i["explicit_scores_and_weights_buffer_bytes"] for i in items if i["explicit_scores_and_weights_buffer_bytes"]],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("ledgers", type=Path, nargs="+")
    args = parser.parse_args()
    measurements = {}
    for path in args.ledgers:
        data = json.loads(path.read_text())
        variants = {}
        for mode in ("single", "batch_eight"):
            panels = defaultdict(list)
            for item in data[mode]:
                key = item["groups"][0]["context"]
                if any(g["context"] != key for g in item["groups"]):
                    raise ValueError("a GPU timing combined separate context panels")
                panels[key].append(item)
            for k, panel in panels.items():
                variants[f"{mode}/{k}"] = aggregate(panel)
        measurements[path.name] = {"sha256": sha256(path.read_bytes()).hexdigest(),
                                   "device": data["device"], "mlx": data["mlx"], "macos": data["macos"],
                                   "tile_rows": data["tile_rows"], "three_tier": data["three_tier"],
                                   "measurements": variants}
    args.output.write_text(json.dumps(measurements, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
