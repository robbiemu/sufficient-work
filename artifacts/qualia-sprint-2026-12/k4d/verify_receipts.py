#!/usr/bin/env python3
"""Recompute K4d timing quantiles and verify the compact evidence receipts."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
LIMIT = 0.05
DENSE = "packed-dense-sdpa"
TILED = "tiled-int8-proposal"
FUSED = "fused-direct-bf16-return"
SEALED = "sealed-device-certificate"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(name):
    return json.loads((HERE / name).read_text())


def sample_field(arm, name):
    constant = arm.get("constant_sample_fields", {})
    if name in constant:
        return [constant[name]] * arm["sample_count"]
    return arm.get("varying_sample_fields", {}).get(name, [])


def p95(samples):
    return sorted(samples)[math.ceil(len(samples) * 0.95) - 1]


def bound_vector(bounds, label):
    require(len(bounds) == 6 and all(0 <= bound <= LIMIT for bound in bounds), label)


def receipt(run, name):
    require(run["physical_device_bytes"] is None, f"{name}: physical traffic unexpectedly present")
    checks = 0
    for case in run["cases"]:
        for method, arm in case["arms"].items():
            label = f"{name}/{method}"
            n = arm["sample_count"]
            for metric, summary in arm["timings"].items():
                samples = summary["samples_us"]
                require(len(samples) == n and all(math.isfinite(t) and t >= 0 for t in samples), label)
                require(math.isclose(statistics.median(samples), summary["p50_us"]), f"{label}/{metric}: p50")
                require(math.isclose(p95(samples), summary["p95_us"]), f"{label}/{metric}: p95")
                checks += 1
            audit = arm.get("directed_audit")
            if not audit:
                continue
            require(audit["complete"], f"{label}: incomplete audit")
            audited = audit.get("verified_sample_count", audit.get("ordinary_samples"))
            require(audited == n, f"{label}: sample/audit count mismatch")
            output_bounds = audit.get("directed_upper_by_bf16_sha256", audit.get("normalized_upper_by_sha256"))
            for field in ("return_sha256", "returned_bf16_sha256", "raw_proposal_sha256", "proposal_sha256"):
                for digest in sample_field(arm, field):
                    bound_vector(output_bounds[digest], f"{label}/{field}: six-head audit")
    return checks


def check_baseline():
    with (HERE / "l4-dense-baseline.csv").open(newline="") as source:
        rows = list(csv.DictReader(source))
    positions = {(history, group, slot) for history in (128, 16384) for group in (0, 1) for slot in range(4)}
    for row in rows:
        history, group, slot = (int(row[k]) for k in ("initial_history", "kv_group", "query_slot"))
        positions.remove((history, group, slot))
        require(int(row["position"]) == history + slot, "baseline query position")
        require(0 < float(row["p50_us"]) <= float(row["p95_us_nearest_rank"]), "baseline timing order")
        bound_vector([float(row[f"head_{h}_normalized_error"]) for h in range(6)], "baseline six-head audit")
    require(not positions, "missing dense baseline cells")


def check_calibration(run):
    cells = [c["arms"] for c in run["cases"] if c["phase"] == "calibration"]
    options = {r["method"] for r in run["calibration_ranking"]}
    control = [c["shipped-hybrid"]["timings"]["full_or_dense_wall_us"] for c in cells]
    ordered = []
    for method in options:
        candidates = [c[method]["timings"]["full_or_dense_wall_us"] for c in cells]
        center = math.sqrt(math.prod(a["p50_us"] / b["p50_us"] for a, b in zip(candidates, control)))
        tail = max(a["p95_us"] / b["p95_us"] for a, b in zip(candidates, control))
        ordered.append((center, tail, method))
    require(run["winner"] == min(ordered)[2] == "packed-flash-bf16", "frozen L4 selection changed")


def check_public(public):
    original = public["provenance"]["a100_initial_capture"]
    capture = public["provenance"]["a100_length_ladder"]
    require(original["checkpoint_sha256"] == capture["checkpoint_sha256"], "checkpoint file pins differ")
    for row in original["cases"]:
        if row["layer"] == 0:
            require(capture["anchors"][row["prompt"]] == [row["bf16_sha256"][k] for k in "qkv"], "16K anchor mismatch")
    manifest_path = ROOT / "artifacts" / "kv_decoder_context_ladder_manifest.json"
    require(hashlib.sha256(manifest_path.read_bytes()).hexdigest() == capture["manifest_sha256"], "wrong ladder manifest")
    source_rows = {r["id"]: r for r in json.loads(manifest_path.read_text())["prompts"]}
    for case in public["a100_public_length_ladder"]["cases"]:
        info = case["input"]
        pin = capture["cases"][info["id"]]
        require(info["rows"] == pin["length"] and info["position"] + 1 == info["rows"], "ladder length mismatch")
        require(info["token_sha256"] == pin["token_ids_sha256_le_u32"]
                == source_rows[info["id"]]["token_ids_sha256_le_u32"], "ladder token pins differ")
        require(info["bf16_sha256"] == pin["bf16_sha256"] and pin["independent_captures"] == 2, "ladder BF16 pins differ")
        arms = case["arms"]
        for method in (FUSED, SEALED):
            arm = arms[method]
            require(arm["sample_count"] == 32 and all(sample_field(arm, "accepted_on_device")), "ladder acceptance")
            for f in ("exact_shift", "midpoint_repair", "packed_retry_bytes"):
                require(sample_field(arm, f) == [0] * 32, f"unexpected ordinary ladder {f}")
        check_equal_fields(arms[FUSED], arms[SEALED], ("append_state_receipt_digest",))
        dense, fused = (arms[m]["timings"]["whole_step_us"] for m in (DENSE, FUSED))
        require(dense["p50_us"] < fused["p50_us"] and dense["p95_us"] < fused["p95_us"], "ladder winner changed")
        print(f'{info["id"]}: whole-step p95 dense {dense["p95_us"]/1000:.3f} ms, fused {fused["p95_us"]/1000:.3f} ms')

    for case in public["a100_public_tiled"]["cases"]:
        dense, tiled = (case["arms"][m]["timings"]["proposal_us"] for m in (DENSE, TILED))
        require(tiled["p50_us"] < dense["p50_us"] and tiled["p95_us"] < dense["p95_us"], "resident proposal winner changed")
    for case in public["a100_public_paired_heads"]["cases"]:
        arms = case["arms"]
        check_equal_fields(arms["device-directed-bound"], arms["paired-head-device-directed-bound"],
                           ("return_sha256", "append_state_sha256"))


def check_equal_fields(left, right, fields):
    for field in fields:
        values = sample_field(left, field)
        require(values and values == sample_field(right, field), f"paired {field} mismatch")


def replay_synthetic(synthetic):
    import numpy as np

    sys.path.insert(0, str(ROOT / "scripts"))
    from kv_cert_reference import dense_reference_bounds, reference_error_bounds

    arrays = {}
    for fixture in synthetic["fixture_manifest"]["fixtures"]:
        rng = np.random.Generator(np.random.PCG64(fixture["seed"]))
        case = {}
        for name in "qkv":
            pin = fixture["arrays"][name]
            grid = rng.integers(-127, 128, size=tuple(pin["shape"]), dtype=np.int16)
            value = grid.astype(np.float32) * np.float32(2 ** -6)
            words = (value.view(np.uint32) >> 16).astype("<u2")
            require(hashlib.sha256(words.tobytes()).hexdigest() == pin["sha256_le_bf16"], "synthetic word pin")
            case[name] = value
        arrays[fixture["history"]] = case["q"], case["k"], case["v"]

    returned = 0
    for run_name in ("l4_search", "l4_paired_guards"):
        for case in synthetic[run_name]["cases"]:
            history, slot, group = case["coordinates"] if "coordinates" in case else (
                case["history"], case["slot"], case["group"]
            )
            q, k, v = arrays[history]
            end = history + slot + 1
            reference = dense_reference_bounds(q[slot, group*6:(group+1)*6], k[:end, group], v[:end, group])
            for arm in case["arms"].values():
                for digest, info in arm["synthetic_outputs"].items():
                    payload = bytes.fromhex(info["bf16_le_hex"])
                    require(hashlib.sha256(payload).hexdigest() == digest, "synthetic output hash")
                    words = np.frombuffer(payload, dtype="<u2").reshape(6, 128).astype(np.uint32)
                    actual = (words << 16).view(np.float32)
                    _, upper = reference_error_bounds(actual, reference)
                    bound_vector(upper, f"{run_name}: directed six-head control")
                    require(np.allclose(upper, info["upper_by_head"], rtol=1e-12, atol=1e-15), "synthetic upper bound changed")
                output_ids = sample_field(arm, "return_sha256") or sample_field(arm, "returned_bf16_sha256")
                require(len(output_ids) == arm["sample_count"] and set(output_ids) <= arm["synthetic_outputs"].keys(),
                        "missing returned BF16 words")
                returned += len(output_ids)
    require(returned == 547, "synthetic return count")
    print(f"Verified directed bounds on six heads for {returned} synthetic CUDA returns.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directed-synthetic", action="store_true", help="recompute exact dense bounds using NumPy")
    args = parser.parse_args()
    public = read("public-a100.json")
    synthetic = read("synthetic-cuda.json")
    check_baseline()
    check_calibration(synthetic["l4_search"])
    for case in synthetic["l4_paired_guards"]["cases"]:
        a, b = case["arms"].values()
        check_equal_fields(a, b, ("returned_bf16_sha256",))
    checks = 0
    for runs in (public, synthetic):
        for name, run in runs.items():
            if "physical_device_bytes" in run:
                checks += receipt(run, name)
    check_public(public)
    print(f"Verified {checks} timing series and the saved public certificate associations.")
    if args.directed_synthetic:
        replay_synthetic(synthetic)


if __name__ == "__main__":
    main()
