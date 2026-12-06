#!/usr/bin/env python3
"""Independently recheck lossless control receipts and each returned BF16 head."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from benchmark import ROOT, compare_words, decode, digest, input_cases, operand_sha, stats, write
from exponent_codec import pack_pair, unpack_operand

ARMS = {"flash", "split_raw", "packed_fused", "packed_flash"}


def read_json(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def check_clock(clock, paired, repeats):
    if set(clock) != ARMS or set(paired) != ARMS - {"flash"}:
        raise ValueError("unmatched clock arms")
    for name, row in clock.items():
        samples = row["samples"]
        if (len(samples) != repeats or not all(np.isfinite(samples))
                or stats(samples) != row):
            raise ValueError(f"invalid timing samples for {name}")
        if name != "flash":
            ratios = [x / y for x, y in zip(samples, clock["flash"]["samples"])]
            if stats(ratios) != paired[name]:
                raise ValueError(f"invalid per-repetition Flash ratios for {name}")


def check_samples(row, cfg):
    if set(row["timing"]) != set(cfg["mode"]):
        raise ValueError("timing modes differ from the run configuration")
    for data in row["timing"].values():
        check_clock(data["event_us"], data["paired_event_ratio_to_flash"], cfg["repeats"])
        check_clock(data["synchronized_wall_us"], data["paired_wall_ratio_to_flash"], cfg["repeats"])
    outputs = {name: np.asarray(words) for name, words in row["return_words"].items()}
    if set(outputs) != ARMS or any(
        a.shape != (6, 128) or a.dtype.kind not in "iu" or (a < 0).any() or (a > 65535).any()
        for a in outputs.values()
    ):
        raise ValueError("receipt must contain valid BF16 words for every shared query head")
    return {name: a.astype(np.uint16) for name, a in outputs.items()}


def check_case(case, row, cfg):
    if any(row.get(key) != value for key, value in case.provenance().items()):
        raise ValueError("receipt case does not match input provenance")
    q, k, v, sealed, _ = case.operands()
    if (row["operand_sha256_le_u16"] != dict(zip(("q", "k", "v"), map(operand_sha, (q, k, v))))
            or row["sealed_prefill_rows"] != sealed or row["verified_gpu_unpacked_bf16_words"] != k.size + v.size):
        raise ValueError("receipt contains different BF16 operands")
    ledger = row["ledger"]
    packed = pack_pair(k, v, min(len(k) - 1, sealed), cfg["rows_per_tile"], cfg["bits"])
    storage = dict(zip(("k", "v"), (part.ledger() for part in packed)))
    expected_packed = sum(item["resident_bytes"] for item in storage.values())
    raw_bytes = k.nbytes + v.nbytes
    if (ledger["packed_format"] != storage or ledger["full_raw_kv_bytes"] != raw_bytes
            or ledger["packed_prefix_rows"] != len(packed[0].directory) * cfg["rows_per_tile"]
            or ledger["raw_suffix_rows"] != len(packed[0].suffix)
            or ledger["packed_resident_kv_bytes"] != expected_packed
            or ledger["packed_to_raw_resident_kv_ratio"] != expected_packed / raw_bytes
            or ledger["split_raw"]["rows_per_split"] != cfg["raw_rows_per_tile"]
            or ledger["packed_fused"]["rows_per_split"] != cfg["rows_per_tile"]
            or not all(np.array_equal(unpack_operand(x), orig) for x, orig in zip(packed, (k, v)))):
        raise ValueError("lossless cache receipt does not reproduce from BF16 words")
    outputs = check_samples(row, cfg)
    audit = compare_words(q, k, v, outputs, directed=True)
    if audit["packed_flash_words_differ_from_flash"] != 0:
        raise ArithmeticError("native Flash changed words after lossless decoding")
    if (row["validation"]["method"] == audit["method"]
            and any(row["validation"][key] != result for key, result in audit.items())):
        raise ArithmeticError("stored directed dense bounds differ from the independent replay")
    return {**case.provenance(), **audit, "packed_resident_kv_bytes": expected_packed,
            "full_raw_kv_bytes": raw_bytes}


def check_pinned_case(pin, row, cfg):
    from kv_cert_reference import DenseReference, reference_error_bounds

    if (row["capture_file_sha256"] != pin["sha256"] or row["position"] != pin["position"]
            or row["sealed_prefill_rows"] != pin["sealed"]):
        raise ValueError("input differs from the pinned independent dense reference")
    outputs = check_samples(row, cfg)
    if not np.array_equal(outputs["packed_flash"], outputs["flash"]):
        raise ArithmeticError("native Flash changed words after lossless decoding")
    reference = DenseReference(np.array(pin["dense_lower"]), np.array(pin["dense_upper"]),
                               int(pin["peak_square_units"]))
    errors = {name: reference_error_bounds(decode(words), reference)[1].tolist()
              for name, words in outputs.items()}
    if any(not all(np.isfinite(x)) or max(x) >= .05 for x in errors.values()):
        raise ArithmeticError("a control head exceeds the 5% normalized L2 error limit")
    raw_bytes = (pin["position"] + 1) * 4 * 128
    ledger = row["ledger"]
    if (row["verified_gpu_unpacked_bf16_words"] * 2 != raw_bytes
            or ledger["full_raw_kv_bytes"] != raw_bytes
            or ledger["packed_resident_kv_bytes"] != sum(
                part["record_payload_bytes"] + part["record_alignment_bytes"]
                + part["directory_bytes"] + part["raw_suffix_bytes"]
                for part in ledger["packed_format"].values()
            )):
        raise ValueError("inconsistent recorded word or byte counts")
    return {
        "file": row["file"],
        "capture_file_sha256": row["capture_file_sha256"],
        "method": "pinned independent exact integer dots and directed Decimal weights",
        "per_head_normalized_l2": errors,
        "verified_gpu_unpacked_bf16_words": row["verified_gpu_unpacked_bf16_words"],
        "packed_fused_words_differ_from_same_layout_raw": row["validation"][
            "packed_fused_words_differ_from_same_layout_raw"],
        "packed_resident_kv_bytes": ledger["packed_resident_kv_bytes"],
        "full_raw_kv_bytes": raw_bytes,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--pinned-reference", action="store_true",
                        help="Read a previous dense enclosure JSON as the inputs argument")
    args = parser.parse_args()
    receipt = read_json(args.receipt)
    cfg = receipt["configuration"]
    for path, expected in receipt["sources_sha256"].items():
        if digest(ROOT / path) != expected:
            raise ValueError(f"control source digest differs for {path}")
    listed = receipt["cases"]
    if args.pinned_reference:
        pins = {record["file"]: record for record in read_json(args.inputs)["cells"]}
        if not listed or len(listed) != len({row["file"] for row in listed}):
            raise ValueError("receipt must contain distinct pinned cases")
        audited = [check_pinned_case(pins[row["file"]], row, cfg) for row in listed]
    else:
        inputs = input_cases(args.inputs, cfg["manifest_sha256"], cfg["offsets"])
        audited = [check_case(case, row, cfg) for case, row in zip(inputs, listed)]
        if not audited or len(audited) != len(listed):
            raise ValueError("input and receipt case counts differ")
    for entry in audited:
        print(entry.get("file", entry.get("prompt")),
              max(max(x) for x in entry["per_head_normalized_l2"].values()), flush=True)
    write(args.output, {"schema": 1, "receipt_sha256": digest(args.receipt),
                        "verifier_sha256": digest(Path(__file__)),
                        "pinned_reference_sha256": digest(args.inputs) if args.pinned_reference else None,
                        "cases": audited})


if __name__ == "__main__":
    main()
