#!/usr/bin/env python3
"""Verify C2a device receipts against the frozen CPU and rational references."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check_rounds(rounds, hashes, pair_count, first_arm):
    def check(row, bank):
        wall, host, stream = (row[key] for key in ("wall_ms", "enqueue_ms", "stream_ms"))
        if (row["codes_sha256"] != hashes[bank] or not all(math.isfinite(t) for t in (wall, host, stream))
                or not (0 < host <= wall) or stream <= 0):
            raise ValueError(f"invalid order or timing for bank {bank}")

    order = [first_arm, "graph" if first_arm == "eager" else "eager"]
    for field in ("capture_ms", "common_workspace_ms"):
        if not math.isfinite(rounds[field]) or rounds[field] <= 0:
            raise ValueError(f"invalid timing for {field}")
    for arm in order:
        if len(rounds["warmups"][arm]) != 2:
            raise ValueError(f"incomplete warmup for {arm}")
        for row in (*rounds["warmups"][arm], rounds["first"][arm]):
            check(row, 0)
    pairs = rounds["pairs"]
    if len(pairs) != pair_count:
        raise ValueError("incomplete paired capture")
    for index, pair in enumerate(pairs):
        bank = index // 2 % 2
        scheduled_order = order if index % 2 == 0 else order[::-1]
        if (pair["pair"], pair["bank"], pair["order"]) != (index, bank, scheduled_order):
            raise ValueError(f"wrong bank or arm schedule at pair {index}")
        for arm in order:
            check(pair[arm], bank)
    return pairs


def check_panel(path, panel, cpu, probe_hash, cpu_hash):
    report = read(path)
    if (report.get("kind"), report.get("panel")) != ("cuda_comparison", panel):
        raise ValueError(f"wrong receipt for {panel}")
    if report["cpu_gate_sha256"] != cpu_hash or report["probe_sha256"] != probe_hash:
        raise ValueError(f"{panel} replay used a different CPU or probe receipt")
    bank_pins = cpu["panels"][panel]["banks"]
    expected = [row["codes_sha256"] for row in bank_pins]
    if len(set(expected)) != 2:
        raise ValueError(f"{panel} did not pin distinct input banks")
    rounds = report["rounds"]
    pairs = check_rounds(rounds, expected, 20, "eager" if panel == "p0" else "graph")
    common = report["common_placement_normalization_ms"] + report["common_factor_ms"] + rounds["common_workspace_ms"]
    derived = {}
    for arm in ("graph", "eager"):
        values = sorted(row[arm]["wall_ms"] for row in pairs)
        first = common + sum(row["wall_ms"] for row in rounds["warmups"][arm]) + rounds["first"][arm]["wall_ms"]
        if arm == "graph":
            first += rounds["capture_ms"]
        values_by_metric = {
            "resident_wall_p50_ms": median(values), "resident_wall_p95_nearest_rank_ms": values[18],
            "first_result_charged_ms": first, "all_returns_charged_ms": first + sum(values),
        }
        for metric, value in values_by_metric.items():
            if not math.isclose(value, report["summary"][arm][metric], rel_tol=1e-12):
                raise ValueError(f"{panel} {arm} {metric} differs from raw timing")
        derived[arm] = values_by_metric
    fraction = median(1 - row["graph"]["wall_ms"] / row["eager"]["wall_ms"] for row in pairs)
    if not math.isclose(fraction, report["summary"]["paired_wall_fraction_removed_p50"], abs_tol=1e-12):
        raise ValueError(f"{panel} fraction differs from raw timing")
    return {
        "sha256": digest(path), "device": report["device"], "torch": report["torch"], "cuda": report["cuda"],
        "verified_pairs": len(pairs), "verified_timed_codes": 2 * sum(bank_pins[pair["bank"]]["code_count"] for pair in pairs),
        "paired_wall_fraction_removed_p50": fraction, **derived,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu-gate", type=Path, required=True)
    parser.add_argument("--probe", type=Path, required=True)
    parser.add_argument("--p0", type=Path, required=True)
    parser.add_argument("--p1", type=Path, required=True)
    args = parser.parse_args()
    cpu, probe = read(args.cpu_gate), read(args.probe)
    if cpu.get("kind") != "cpu_gate" or probe.get("kind") != "cuda_probe" or probe["ties"] != cpu["ties"]:
        raise ValueError("invalid CPU or rational fixture pin")
    check_rounds(probe["rounds"], cpu["ties"]["code_hashes"], 4, "eager")
    cpu_hash, probe_hash = digest(args.cpu_gate), digest(args.probe)
    panels = {panel: check_panel(path, panel, cpu, probe_hash, cpu_hash)
              for panel, path in (("p0", args.p0), ("p1", args.p1))}
    print(json.dumps({"cpu_gate_sha256": cpu_hash, "probe_sha256": probe_hash, "panels": panels},
                     indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
