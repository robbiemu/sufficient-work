#!/usr/bin/env python3
"""Verify the exact hinge replay and measure headroom from a matched A100 receipt."""

import argparse
from bisect import bisect_left
import json
import math
from pathlib import Path

import numpy as np
import torch

import run_hinge as run


require = run.receipts.require
public = run.receipts.public_gate


def independent_inputs(trace):
    with np.load(trace, allow_pickle=False) as archive:
        fp32 = np.asarray(archive["activations"], dtype="<f4", order="C").view("<u4")
    words = ((fp32 + 0x7FFF + ((fp32 >> 16) & 1)) >> 16).astype("<u2").ravel()
    magnitudes = [2 * public.units(code) for code in range(run.CODE_COUNT)]
    cuts = set(range(0, run.CODE_COUNT + 1, 128))
    for scale in run.receipts.scale_bank():
        numerator, denominator = float(scale).as_integer_ratio()
        step = (numerator << 149) // denominator
        for level in range(public.LEVELS):
            cuts.add(bisect_left(magnitudes, (2 * level + 1) * step))
    return words, sorted(cuts)


def verify_timing(phases):
    require(set(phases) == set(run.PHASES) and all(math.isfinite(ms) and ms >= 0 for ms in phases.values()),
            "invalid timing fields")
    require(phases["fallback_ms"] == 0 and
            math.isclose(phases["total_ms"], math.fsum(phases[k] for k in run.PHASES[:-1]),
                         rel_tol=1e-12, abs_tol=1e-12), "charged phase sum changed")


def stats(rows):
    p50, p95 = np.quantile(rows, [0.5, 0.95]).tolist()
    return {"p50_ms": p50, "p95_ms": p95}


def verify_case(case, pin, words, cuts):
    size = case["chunk_size"]
    chunks = [min(size, len(words) - start) for start in range(0, len(words), size)]
    require(case["chunk_count"] == len(chunks), "chunk count changed")
    expected = run.state_digests(*run.reference_states(words, chunks, cuts))
    require(case["audit"] == expected, "independent full counts, row partitions or exact cells disagree")
    expected_decision = {"winner": pin["winner"], "gain_sha256": pin["gain_sha256"],
                         "striped_certificate_margin_integer": pin["certificate_margin_integer"],
                         "reread_bf16_bytes": 0}
    require(case["decision"] == expected_decision, "decision or gain digest changed")
    rounds = case["rounds"]
    require(len(rounds) == run.REPEATS, "timed round count changed")
    for index, row in enumerate(rounds, start=run.WARMUPS):
        require(row["order"] == list(run.arm_order(index)) and set(row["ms"]) == set(run.ARMS), "arm order changed")
        for phases in row["ms"].values():
            verify_timing(phases)
    phases = {arm: {phase: stats([r["ms"][arm][phase] for r in rounds]) for phase in run.PHASES}
              for arm in run.ARMS}
    paired = {}
    for arm, reference in (("hinge_one_row", "exact_one_row"), ("hinge_eight_rows", "exact_eight_rows"),
                           ("hinge_one_row", "striped_moments"), ("hinge_eight_rows", "striped_moments")):
        delta = [r["ms"][arm]["total_ms"] - r["ms"][reference]["total_ms"] for r in rounds]
        paired[f"{arm}_minus_{reference}"] = {**stats(delta), "rounds_faster": sum(v < 0 for v in delta)}
    return {"chunk_size": size, "chunk_count": len(chunks), "audit": expected, "decision": expected_decision,
            "phase_ms": phases, "paired_total_ms": paired}


def matched_headroom(path, pins):
    baseline = json.loads(path.read_bytes())
    require(baseline["device"] == "cuda:0" and all(baseline[key] == pins[key] for key in
                                                   ("input_bf16_sha256", "bank_sha256")),
            "headroom requires same-word A100 exact histogram timing")
    require(all(baseline["sources"][key] == pins["source_sha256"][key] for key in
                ("stock", "packed", "public_gate", "striped")) and
            baseline["sources"]["verifier"] == pins["source_sha256"]["striped_verifier"],
            "headroom input used different reference source")
    require(tuple(c["chunk_size"] for c in baseline["cases"]) == run.receipts.CHUNK_SIZES,
            "headroom input used different chunk sizes")
    cases = []
    for earlier, now in zip(baseline["cases"], pins["cases"]):
        require(earlier["chunk_count"] == now["chunk_count"] and
                earlier["count_sha256"] == now["audit"]["counts_i64le_sha256"], "headroom count receipt changed")
        rounds = earlier["samples"]
        require(len(rounds) == run.histogram.REPEATS, "incomplete earlier matched timing")
        headroom = {}
        deltas = {}
        for row in rounds:
            require(set(row["timings"]) == set(run.histogram.ARMS), "headroom input lacks a timed arm")
            for phases in row["timings"].values():
                verify_timing({"fallback_ms": 0.0, **phases})
        for arm in ("cuda_exact_one_row", "cuda_exact_eight_rows"):
            headroom[arm] = stats([r["timings"]["striped_moments"]["total_ms"] -
                                   (r["timings"][arm]["setup_ms"] + r["timings"][arm]["build_ms"]) for r in rounds])
            deltas[arm] = stats([r["timings"][arm]["total_ms"] - r["timings"]["striped_moments"]["total_ms"]
                                 for r in rounds])
        unresolved = all(row["p50_ms"] >= 0 for row in deltas.values())
        positive_headroom = any(row["p50_ms"] > 0 for row in headroom.values())
        cases.append({"chunk_size": earlier["chunk_size"], "exact_minus_striped_ms": deltas,
                      "striped_minus_exact_setup_and_build_ms": headroom,
                      "query_could_change_paired_median_decision": unresolved and positive_headroom})
    return {"baseline_sha256": run.checksum(path), "cases": cases,
            "qualifies": any(row["query_could_change_paired_median_decision"] for row in cases)}


def verify(args):
    pin = run.check_pin(args.pin, args.trace, args.device)
    raw = json.loads(args.report.read_bytes())
    words, cuts = independent_inputs(args.trace)
    require(run.array_digest(words, "<u2") == pin["input_bf16_sha256"], "independent BF16 words differ")
    expected = {"source_sha256": run.source_digests(), "pin_sha256": run.checksum(args.pin),
                "input_bf16_sha256": pin["input_bf16_sha256"], "bank_sha256": pin["bank_sha256"],
                "samples": len(words), "input_bf16_bytes": 2 * len(words), "layout": run.layout_receipt(cuts)}
    require(all(raw[key] == value for key, value in expected.items()), "source, operand or layout receipt changed")
    require(raw["logical_device_bytes"] == run.device_ledger(expected["layout"]), "query byte ledger changed")
    setup = raw["setup"]
    required_setup = {"device": args.device, "threads": run.THREADS, "shape": list(public.SHAPE),
                      "levels": public.LEVELS, "cta_values": run.BLOCK, "query_cell_codes": run.EXPONENT_WIDTH,
                      "warmups": run.WARMUPS, "repeats": run.REPEATS,
                      "gpu": run.receipts.A100 if args.device == "cuda:0" else None}
    require(all(setup[key] == value for key, value in required_setup.items()) and setup["python"] and setup["torch"],
            "missing or changed runtime identity")
    require(tuple(case["chunk_size"] for case in raw["cases"]) == run.receipts.CHUNK_SIZES, "cadences changed")
    cases = [verify_case(case, pin, words, cuts) for case in raw["cases"]]
    output = {**expected, "report_sha256": run.checksum(args.report), "setup": setup, "cases": cases,
              "controls": raw["controls"], "logical_device_bytes": raw["logical_device_bytes"]}
    if args.device == "cuda:0":
        require(bool(setup["cuda"]) and bool(setup["triton"]) and args.cpu_reference is not None,
                "CUDA comparison requires an independently verified same-word CPU receipt")
        cpu = json.loads(args.cpu_reference.read_bytes())
        require(cpu["setup"]["device"] == "cpu" and all(cpu[key] == value for key, value in expected.items()) and
                cpu["controls"] == raw["controls"] and
                [row["audit"] for row in cpu["cases"]] == [row["audit"] for row in cases], "CPU parity changed")
        output["cpu_reference_sha256"] = run.checksum(args.cpu_reference)
    else:
        torch.set_num_threads(run.THREADS)
        require(raw["controls"] == run.controls(torch.device("cpu")), "signed, ragged or tie control changed")
    if args.exact_baseline is not None:
        require(args.device == "cpu" and expected["pin_sha256"] == run.QUALIA_PIN_SHA,
                "headroom uses the Workspace CPU result on the Qualia words")
        output["allocation_headroom"] = matched_headroom(args.exact_baseline, output)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=("cpu", "cuda:0"), required=True)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--pin", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--cpu-reference", type=Path)
    parser.add_argument("--exact-baseline", type=Path)
    print(json.dumps(verify(parser.parse_args()), indent=2, sort_keys=True), flush=True)
