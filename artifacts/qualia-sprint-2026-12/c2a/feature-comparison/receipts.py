#!/usr/bin/env python3
"""Verify all switched-bank CUDA returns and recompute C2a comparison totals."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median


ARMS = ("sample", "feature")
PANELS = {"p0": (1152, 896, 16), "p1": (248, 4864, 16)}
PAIRS = 20
PROBE_PAIRS = 4
WARMUPS = 2
PROBE_SHAPE = (3, 134, 6)
CARRY_CODES = (
    "e6bc77db33e8051c2f62e430498bc6bb8a95c870e97f752168669de5931b5974",
    "1a60e1b0add7a520fdee1e45870524a35f06b107e0e3e761d19c2b78c176f4c0",
)


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def carry_fixture(ties):
    return {"base_ties": ties, "codes_sha256": list(CARRY_CODES), "code_count_per_bank": 6 * 134,
            "residual_column": 127, "corrected_column": 128, "block": 128}


def schedule(first_arm, index):
    order = list(ARMS if first_arm == "sample" else ARMS[::-1])
    return index // 2 % 2, order if index % 2 == 0 else order[::-1]


def check_trial(row, expected_code):
    wall, enqueue, code, complete = (row[key] for key in
                                     ("wall_ms", "enqueue_ms", "code_stream_ms", "return_stream_ms"))
    if (row["codes_sha256"] != expected_code or not all(math.isfinite(t) for t in (wall, enqueue, code, complete))
            or not (0 < enqueue <= wall and 0 < code <= complete)):
        raise ValueError("invalid return timing or switched-bank codes")


def check_rounds(rounds, hashes, shape, pair_count, first_arm):
    samples, width, rows = shape
    cells = width * rows
    common = {"resident_calibration": 8 * samples * width, "resident_banks": 16 * cells,
              "active_bank": 8 * cells, "pinned_host_return": cells}
    if len(hashes) != 2 or hashes[0] == hashes[1]:
        raise ValueError("distinct pinned banks required")
    if rounds["state_bytes"] != common or not (math.isfinite(rounds["workspace_ms"]) and rounds["workspace_ms"] > 0):
        raise ValueError("wrong placement footprint or workspace timing")
    for arm in ARMS:
        setup = rounds["setups"][arm]
        factor_bytes = 8 * width * (samples if arm == "sample" else width)
        calibration_bytes = common["resident_calibration"] if arm == "sample" else 0
        if (setup["factor_bytes"] != factor_bytes or setup["recurrence_calibration_bytes"] != calibration_bytes
                or setup["graph_output_bytes"] != cells or setup["factor_peak_allocated_above_live_bytes"] < factor_bytes
                or not all(math.isfinite(setup[key]) and setup[key] > 0 for key in ("factor_ms", "capture_ms"))
                or len(setup["warmups"]) != WARMUPS):
            raise ValueError(f"incomplete measured setup for {arm}")
        for row in (*setup["warmups"], rounds["first"][arm]):
            check_trial(row, hashes[0])
    if len(rounds["pairs"]) != pair_count:
        raise ValueError("incomplete paired returns")
    for index, pair in enumerate(rounds["pairs"]):
        bank, order = schedule(first_arm, index)
        if (pair["pair"], pair["bank"], pair["order"]) != (index, bank, order):
            raise ValueError(f"wrong schedule for pair {index}")
        for arm in ARMS:
            check_trial(pair[arm], hashes[bank])


def verify_probe(probe, preflight, cpu):
    fixture = preflight["carry_probe"]
    if (probe["kind"] != "feature_comparison_probe" or probe["carry_probe"] != fixture
            or tuple(preflight["probe_shape"]) != PROBE_SHAPE
            or fixture != carry_fixture(cpu["ties"])):
        raise ValueError("cross-block corrected ties did not match the CPU gate")
    check_rounds(probe["rounds"], fixture["codes_sha256"], PROBE_SHAPE, PROBE_PAIRS, "feature")


def summary(report):
    rounds = report["rounds"]
    common = report["cuda_init_ms"] + report["placement_normalization_ms"] + rounds["workspace_ms"]
    if not all(math.isfinite(value) and value > 0 for value in
               (report["cuda_init_ms"], report["placement_normalization_ms"])):
        raise ValueError("missing measured CUDA init or placement")
    pairs = rounds["pairs"]
    result = {}
    for arm in ARMS:
        setup = rounds["setups"][arm]
        warmups = sum(row["wall_ms"] for row in setup["warmups"])
        first = common + setup["factor_ms"] + warmups + setup["capture_ms"] + rounds["first"][arm]["wall_ms"]
        distances = sorted(pair[arm]["wall_ms"] for pair in pairs)
        result[arm] = {
            "factor_ms": setup["factor_ms"], "factor_bytes": setup["factor_bytes"],
            "retained_fp64_operands_bytes": setup["factor_bytes"] + setup["recurrence_calibration_bytes"],
            "factor_peak_allocated_above_live_bytes": setup["factor_peak_allocated_above_live_bytes"],
            "capture_reserved_delta_bytes": setup["capture_reserved_delta_bytes"],
            "capture_allocated_delta_bytes": setup["capture_allocated_delta_bytes"],
            "capture_ms": setup["capture_ms"], "warmup_ms": warmups,
            "first_graph_return_ms": rounds["first"][arm]["wall_ms"],
            "first_result_charged_ms": first, "all_21_returns_charged_ms": first + sum(distances),
            "resident_return_wall_p50_ms": median(distances),
            "resident_return_wall_p95_ms": distances[math.ceil(0.95 * len(distances)) - 1],
            "code_stream_p50_ms": median(pair[arm]["code_stream_ms"] for pair in pairs),
            "return_stream_p50_ms": median(pair[arm]["return_stream_ms"] for pair in pairs),
            "enqueue_p50_ms": median(pair[arm]["enqueue_ms"] for pair in pairs),
        }
    differences = [pair["feature"]["wall_ms"] - pair["sample"]["wall_ms"] for pair in pairs]
    result["paired_feature_minus_sample_p50_ms"] = median(differences)
    result["sample_resident_pair_wins"] = sum(delta > 0 for delta in differences)
    return result


def verify(args):
    cpu, preflight = read(args.cpu_gate), read(args.preflight)
    probe_path = args.run / "probe.json"
    if (preflight["kind"] != "feature_comparison_cpu" or preflight["cpu_gate_sha256"] != digest(args.cpu_gate)
            or preflight["capture_sha256"] != cpu["capture_sha256"] or preflight["trace_sha256"] != cpu["trace_sha256"]
            or preflight["operators"] != cpu["operator_sha256"]):
        raise ValueError("wrong preflight or public CPU gate")
    if (args.run / "probe.exit").read_text().strip() != "0":
        raise ValueError("CUDA cross-block tie probe did not exit successfully")
    probe = read(probe_path)
    verify_probe(probe, preflight, cpu)
    preflight_hash, probe_hash = digest(args.preflight), digest(probe_path)
    runtimes = {(probe["device"], probe["torch"], probe["cuda"])}
    panels = {}
    for panel, shape in PANELS.items():
        panel_pin = cpu["panels"][panel]
        cells = shape[1] * shape[2]
        if any(bank["code_count"] != cells for bank in panel_pin["banks"]):
            raise ValueError(f"wrong code count for {panel}")
        hashes = [bank["codes_sha256"] for bank in panel_pin["banks"]]
        treatments = {}
        for arm in ARMS:
            filename = args.run / f"{panel}-{arm}"
            if filename.with_suffix(".exit").read_text().strip() != "0":
                raise ValueError(f"worker failed: {filename.name}")
            json_path = filename.with_suffix(".json")
            report = read(json_path)
            if ((report["kind"], report["panel"], report["first_arm"]) != ("feature_comparison_panel", panel, arm)
                    or (report["preflight_sha256"], report["probe_sha256"]) != (preflight_hash, probe_hash)
                    or not math.isclose(report["ridge"], panel_pin["ridge"], rel_tol=1e-13, abs_tol=0)):
                raise ValueError(f"invalid public worker receipt: {filename.name}")
            check_rounds(report["rounds"], hashes, shape, PAIRS, arm)
            runtimes.add((report["device"], report["torch"], report["cuda"]))
            treatments[arm] = {"sha256": digest(json_path), **summary(report)}
        panels[panel] = {
            "shape": list(shape), "verified_paired_graph_codes": cells * PAIRS * len(ARMS)**2,
            "first_arm_only": {arm: treatments[arm][arm] for arm in ARMS},
            "first_arm_treatments": treatments,
        }
    if len(runtimes) != 1:
        raise ValueError("matched workers ran with different CUDA environments")
    device, torch_version, cuda_version = runtimes.pop()
    return {"cpu_gate_sha256": digest(args.cpu_gate), "preflight_sha256": preflight_hash,
            "probe_sha256": probe_hash, "device": device, "torch": torch_version, "cuda": cuda_version,
            "panels": panels}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cpu-gate", "preflight", "run"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    print(json.dumps(verify(parser.parse_args()), sort_keys=True, indent=2, allow_nan=False))
