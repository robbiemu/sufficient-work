#!/usr/bin/env python3
"""Compare complete C3a refinement with the four checked exact histogram arms."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
import sys

from audit_refinement import (BANK_RECEIPT_SHA, CELLS, HERE, LEVELS, PRIOR_PIN_SHAS, WIDTH,
                              digest, file_sha, load_bank, load_trace, require)
import numpy as np
import run_hinge as hinge
import torch


stock, striped, checks = hinge.stock, hinge.striped, hinge.receipts


def checked_decision(rows, pin):
    for arm in hinge.ARMS[:-1]:
        row = rows[arm]
        require(digest(row["gains"]) == pin["gain_sha256"] and row["winner"] == pin["winner"],
                f"{arm} changed a pinned exact gain or winner")
    row = rows["striped_moments"]
    state_bytes = checks.STATE_BYTES["striped"]
    require(row["winner"] == pin["winner"] and digest(row["bounds"]) == pin["bounds_sha256"] and
            digest(row["refined_gains"]) == pin["refined_gains_sha256"] and
            sorted(row["refined_gains"]) == pin["contenders"] and not row["certified"] and
            row["contenders"] == len(pin["contenders"]) and row["cells"] == CELLS and
            row["occupied_cells"] == pin["occupied_cells"] and row["refined_cells"] == len(pin["refined_cells"]) and
            row["refined_samples"] == pin["refined_samples"] and row["fallback_read_samples"] == pin["samples"] and
            row["fallback_read_bf16_bytes"] == pin["reread_bf16_bytes"] and
            row["fallback_lookup_bytes"] == 8 * CELLS and row["fallback_count_bytes"] == 8 * WIDTH * row["refined_cells"] and
            row["accumulator_bytes"] == state_bytes and
            row["peak_summary_bytes"] == state_bytes + row["fallback_lookup_bytes"] + row["fallback_count_bytes"],
            "striped bounds, exact refinement or charges differ from the independent oracle")
    return {"winner": pin["winner"], "gain_sha256": pin["gain_sha256"], "bounds_sha256": pin["bounds_sha256"],
            "refined_gains_sha256": pin["refined_gains_sha256"], **{
                key: row[key] for key in (*checks.FALLBACK_FIELDS[:-1], "contenders", "certified", "peak_summary_bytes")
            }}


def audit_selected(chunks, steps, device, pin):
    summary = striped.StripedMoments(WIDTH, pin["samples"], device)
    stock.ingest(summary, chunks)
    counts, hinges, bounds, contenders, cells = summary.plan(steps, LEVELS)
    require(contenders == pin["contenders"] and cells == pin["refined_cells"] and digest(bounds) == pin["bounds_sha256"],
            "selected cells or exact contender list changed")
    refine = stock.CellRefinement(summary, cells)
    stock.ingest(refine, chunks)
    gains = refine.gains(steps, hinges, contenders, counts)
    count_sha = hinge.array_digest(refine.counts.cpu().numpy())
    require(count_sha == pin["refined_count_words_sha256"] and digest(gains) == pin["refined_gains_sha256"],
            "selected per-code counts or their exact scores differ")
    return {"refined_cell_codes_count_sha256": count_sha, "refined_gains_sha256": digest(gains)}


def stats(values):
    p50, p95 = np.quantile(values, [0.5, 0.95])
    return {"p50_ms": float(p50), "p95_ms": float(p95)}


def compare(tensor, words, steps, layout, chunk_size, warmups, repeats, pin):
    device = tensor.device
    chunks = tensor.split(chunk_size)
    audit = {
        "exact": hinge.audit_case(chunks, words, layout, steps, pin["gain_sha256"]),
        "striped": striped.audit_moments(chunks, words, device),
        "refined": audit_selected(chunks, steps, device, pin),
    }
    print(f"C3A_CHARGED_STATE_PASS {chunk_size}", file=sys.stderr, flush=True)
    rounds = []
    for trial in range(warmups + repeats):
        order = hinge.arm_order(trial)
        rows = {arm: hinge.timing_arm(arm, chunks, steps, LEVELS, tensor.numel(), device) for arm in order}
        decision = checked_decision(rows, pin)
        timings = {arm: {phase: rows[arm][phase] for phase in hinge.PHASES} for arm in order}
        for arm, phases in timings.items():
            require(all(math.isfinite(v) and v >= 0 for v in phases.values()) and
                    (phases["fallback_ms"] > 0) == (arm == "striped_moments") and
                    math.isclose(phases["total_ms"], math.fsum(phases[p] for p in hinge.PHASES[:-1]), rel_tol=1e-12),
                    f"{arm} returned an invalid charged breakdown")
        if trial >= warmups:
            rounds.append({"order": list(order), "ms": timings})

    phase_ms = {arm: {phase: stats([r["ms"][arm][phase] for r in rounds]) for phase in hinge.PHASES}
                for arm in hinge.ARMS}
    deltas = {}
    for arm in hinge.ARMS[:-1]:
        delta = [r["ms"]["striped_moments"]["total_ms"] - r["ms"][arm]["total_ms"] for r in rounds]
        deltas[arm] = {**stats(delta), "rounds_striped_faster": sum(d < 0 for d in delta)}
    fastest = min(hinge.ARMS[:-1], key=lambda arm: phase_ms[arm]["total_ms"]["p50_ms"])
    print(f"C3A_CHARGED_ROUNDS_PASS {chunk_size}", file=sys.stderr, flush=True)
    return {"chunk_values": chunk_size, "chunk_count": len(chunks), "audit": audit, "decision": decision,
            "rounds": rounds, "phase_ms": phase_ms, "lowest_exact_p50_arm": fastest,
            "paired_striped_minus_exact": deltas}


def benchmark_sources():
    return {**hinge.source_digests(), **{name: file_sha(HERE / name)
                                        for name in ("bench.py", "audit_refinement.py", "protocol.json", "bank.json")}}


def same_gate_result(report, cpu):
    require(cpu["setup"]["device"] == "cpu" and cpu["setup"]["torch"] and
            all(report[key] == cpu[key] for key in
                ("bank_sha256", "pin_sha256", "source_sha256", "input_bf16_sha256", "layout", "controls")) and
            len(report["cases"]) == len(cpu["cases"]) and
            all(a[key] == b[key] for a, b in zip(report["cases"], cpu["cases"])
                for key in ("chunk_values", "chunk_count", "audit", "decision")),
            "the A100 replay differs from the same-word CPU gate")


@torch.inference_mode()
def run(args):
    bank, bank_sha = load_bank()
    protocol = json.loads((HERE / "protocol.json").read_bytes())
    pin = json.loads(args.pin.read_bytes())
    oracle = pin["cases"]["all_96"]
    sources = benchmark_sources()
    require(pin["qualifies_for_cpu_replay"] and pin["bank_sha256"] == bank_sha and
            pin["audit_source_sha256"] == sources["audit_refinement.py"] and
            PRIOR_PIN_SHAS.get(pin["runtime"]) == pin["prior_pin_sha256"], "held-out trial did not qualify")
    _, matrix = load_trace(args.trace)
    words = matrix.ravel()
    input_sha = sha256(words.tobytes()).hexdigest()
    require(input_sha == oracle["input_bf16_sha256"] and oracle["reread_bf16_bytes"] == 2 * words.size,
            "held-out input differs or needs no reread")
    device = torch.device(args.device)
    torch.set_num_threads(hinge.THREADS)
    pin_sha = file_sha(args.pin)
    if device.type == "cuda":
        require(args.cpu_reference is not None and pin["runtime"] == "workspace" and hinge.triton is not None and
                torch.cuda.device_count() == 1 and torch.cuda.get_device_name(device) == checks.A100,
                "the public Workspace CPU gate and exactly one pinned A100 are required")
        cpu = json.loads(args.cpu_reference.read_bytes())
        require(cpu["setup"]["device"] == "cpu" and cpu["pin_sha256"] == pin_sha and
                cpu["bank_sha256"] == bank_sha and cpu["source_sha256"] == sources,
                "the Workspace CPU gate does not match this run")
    else:
        require(args.cpu_reference is None, "the CPU gate itself takes no CPU reference")
        cpu = None
    scope = "device" if cpu is not None else "cpu"
    warmups, repeats = protocol[f"{scope}_warmups"], protocol[f"{scope}_rounds"]
    tensor = torch.from_numpy(words.view(np.int16)).view(torch.bfloat16).to(device)
    steps = [stock.integer_step(float(scale)) for scale in bank]
    layout = hinge.HingeLayout.build(steps, LEVELS)
    layout_info = hinge.layout_receipt(layout.cuts)
    controls = {"exact": hinge.controls(device), "striped": striped.sentinel(device)}
    print("C3A_CHARGED_CONTROLS_PASS", file=sys.stderr, flush=True)
    cases = [compare(tensor, words, steps, layout, cadence, warmups, repeats, oracle)
             for cadence in protocol["chunk_values"]]
    ledger = hinge.device_ledger(layout_info)
    ledger["striped_moments"].update({
        "reread_bf16_bytes": oracle["reread_bf16_bytes"],
        "fallback_lookup_upload_bytes": 8 * CELLS,
        "fallback_counts_download_bytes": 8 * WIDTH * len(oracle["refined_cells"]),
        "fallback_peak_retained_summary_bytes": cases[0]["decision"]["peak_summary_bytes"],
    })
    report = {
        "source_sha256": sources, "bank_receipt_sha256": BANK_RECEIPT_SHA, "bank_sha256": bank_sha,
        "pin_sha256": pin_sha, "input_bf16_sha256": input_sha, "input_bf16_bytes": 2 * words.size,
        "cpu_reference_sha256": file_sha(args.cpu_reference) if cpu is not None else None,
        "setup": {"device": args.device, "gpu": torch.cuda.get_device_name(device) if tensor.is_cuda else None,
                  "python": platform.python_version(), "torch": str(torch.__version__), "cuda": torch.version.cuda,
                  "triton": hinge.triton.__version__ if hinge.triton is not None else None, "threads": hinge.THREADS,
                  "warmups": warmups, "repeats": repeats, "levels": LEVELS, "width": WIDTH},
        "layout": layout_info, "logical_device_bytes": ledger, "controls": controls, "cases": cases,
    }
    if cpu is not None:
        same_gate_result(report, cpu)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=("cpu", "cuda:0"), required=True)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--pin", type=Path, required=True)
    parser.add_argument("--cpu-reference", type=Path)
    print(json.dumps(run(parser.parse_args()), indent=2, sort_keys=True), flush=True)
