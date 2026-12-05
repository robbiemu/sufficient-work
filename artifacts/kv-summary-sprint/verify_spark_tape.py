#!/usr/bin/env python3
"""Verify Spark timing summaries, BF16 append words, and directed dense errors."""

import argparse
import gzip
from hashlib import sha256
import json
from math import ceil, isfinite
from pathlib import Path
from statistics import median
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

from kv_cert_reference import DenseReference, reference_error_bounds
from replay_kv_decoder_headroom import expand_bf16


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read_json(path):
    if path.suffix == ".gz":
        return json.loads(gzip.decompress(path.read_bytes()))
    return json.loads(path.read_text())


def check_times(record, count):
    x = record["samples"]
    an = sorted(x)
    if (len(x) != count or any(t <= 0 or not isfinite(t) for t in x)
            or median(x) != record["p50"] or an[ceil(count * .95) - 1] != record["p95"]):
        raise ValueError("inconsistent timing series")
    return x


def check_run(receipt, references, captures):
    script = Path(__file__).with_name("benchmark_centered_tape.py")
    if (receipt["script_sha256"] != digest(script) or receipt["device"] != "NVIDIA GB10"
            or "FLASH_ATTENTION" not in receipt["dense_backend"]
            or receipt["repeats"] != 32 or receipt["warmup"] != 6
            or receipt["measured_dram_bytes"] is not None):
        raise ValueError("unexpected timing protocol")
    seen = set()
    rows = []
    for group in receipt["groups"]:
        name = group["file"]
        if name in seen:
            raise ValueError("repeated benchmark cell")
        seen.add(name)
        pin = references[name]
        if pin["sha256"] != group["sha256"]:
            raise ValueError("Spark input digest differs from the local pin")
        if (group["sealed_pages"] * 128 != pin["sealed"] or group["rows"] != pin["position"] + 1
                or group["rows"] - pin["sealed"] != group["suffix_rows"]):
            raise ValueError("lineage and timing shape disagree")
        if captures is not None:
            path = captures / name
            if digest(path) != pin["sha256"]:
                raise ValueError("local replay digest differs from the reference")
            with np.load(path) as npz:
                for operand in ("k", "v"):
                    if not np.array_equal(npz[operand][-1], group[f"appended_{operand}_words"]):
                        raise ValueError("staged BF16 append differs from the pinned row")
        ref = DenseReference(np.array(pin["dense_lower"]), np.array(pin["dense_upper"]),
                             int(pin["peak_square_units"]))
        returns, flash = (expand_bf16(np.array(group[key], dtype=np.uint16))
                          for key in ("words", "flash_words"))
        _, actual = reference_error_bounds(returns, ref)
        _, dense_actual = reference_error_bounds(flash, ref)
        issued = np.array(group["issued_error"])
        if (len(issued) != 6 or not np.all(np.isfinite(issued))
                or np.any(actual > issued) or np.any(issued >= .05)):
            raise ValueError("directed reference exceeds the issued BF16 error")
        nc, nf = (check_times(group[key], receipt["repeats"]) for key in ("candidate_ms", "flash_ms"))
        ratios = check_times(group["paired_ratio"], receipt["repeats"])
        if ratios != [c / f for c, f in zip(nc, nf)]:
            raise ValueError("paired timings differ from the per-arm samples")
        if len(set(group["initial_opened_page_ids"])) != len(group["initial_opened_page_ids"]):
            raise ValueError("repeated raw value page in one step")
        rows.append({
            "file": name, "opened": group["opened_pages"], "sealed": group["sealed_pages"],
            "fallback": group["fallback"], "worst_directed": float(actual.max()),
            "worst_flash_directed": float(dense_actual.max()), "worst_issued": float(issued.max()),
            "dense_p95_ms": group["flash_ms"]["p95"], "candidate_p95_ms": group["candidate_ms"]["p95"],
            "faster_pairs": sum(c < f for c, f in zip(nc, nf)),
        })
    if seen != set(references):
        raise ValueError("timing cells differ from the pinned panel")
    return rows


def check_stages(receipt, references):
    if receipt["device"] != "NVIDIA GB10" or receipt["repeats"] != 32 or receipt["warmup"] != 6:
        raise ValueError("unexpected stage timing protocol")
    expected = {"flash", "score_only", "weights_only", "weights_and_tape"}
    seen = set()
    for cell in receipt["groups"]:
        name = cell["file"]
        if (name in seen or cell["sha256"] != references[name]["sha256"]
                or cell["rows"] != references[name]["position"] + 1
                or set(cell["timings_ms"]) != expected):
            raise ValueError("stage timing provenance differs from the pinned panel")
        seen.add(name)
        for stage in cell["timings_ms"].values():
            check_times(stage, receipt["repeats"])
    if seen != set(references):
        raise ValueError("stage timing cells differ from the pinned panel")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("receipt", type=Path, nargs="+")
    parser.add_argument("--captures", type=Path)
    parser.add_argument("--stages", type=Path)
    args = parser.parse_args()
    reference = read_json(args.reference)
    references = {pin["file"]: pin for pin in reference["cells"]}
    runs = []
    outcomes = {}
    for path in args.receipt:
        receipt = read_json(path)
        rows = check_run(receipt, references, args.captures)
        runs.append({"pressure_mib": receipt["pressure_mib"], "cells": rows})
        for group in receipt["groups"]:
            key = group["file"]
            state = (group["words"], group["flash_words"], group["initial_opened_page_ids"],
                     group["issued_error"], group["fallback"])
            if outcomes.setdefault(key, state) != state:
                raise ValueError("pressure changed an emitted BF16 vector, bound, or open set")
    if args.stages is not None:
        check_stages(read_json(args.stages), references)
    print(json.dumps(runs, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
