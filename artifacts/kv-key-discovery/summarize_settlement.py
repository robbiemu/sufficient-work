#!/usr/bin/env python3
"""Audit the matched format delta for a joint weighted-RMS continuation."""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def identity(r):
    return tuple(r[k] for k in ("prompt", "layer", "group", "position"))


def read(path):
    with gzip.open(path, "rt") as src:
        return json.load(src)


def p95(values):
    ranked = sorted(values)
    return float(ranked[(95 * len(ranked) - 1) // 100])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("masks", "formats", "refined", "output"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    masses = {identity(r): r for r in read(args.masks)["rows"]}
    fmt = read(args.formats)
    assert fmt["sha256"]["paid"] == sha(args.masks)
    formats = {identity(r): r for r in fmt["rows"]}
    refined = read(args.refined)
    assert refined["sha256"]["paired"] == sha(args.masks)
    rows = {identity(r): r for r in refined["rows"]}
    assert len(rows) == 256 and set(rows) == set(masses) == set(formats)
    summary = {}
    for workload in ("pg19", "ruler"):
        cohort = []
        for ident, row in rows.items():
            if row["workload"] != workload:
                continue
            mass, fmt = masses[ident], formats[ident]
            orig = fmt["treatments"]["original"]
            comp = fmt["treatments"]["deflate"]
            assert orig["packed"] == mass["packed_bytes"] == row["packed_bytes"]
            initial = mass["arms"]["40"]["joint"]["paid_key_bytes"]
            assert orig["keys"]["joint40"] == initial
            delta = comp["prefix_bytes"] - orig["prefix_bytes"]
            assert comp["keys"]["joint40"] == initial + delta
            assert comp["packed"] == orig["packed"] + delta
            assert row["paid_key_bytes"] == initial + 128 * row["extra_lines_for_rms"]
            kbytes = row["paid_key_bytes"] + delta
            assert kbytes <= comp["packed"]
            dense_k = fmt["dense"]
            assert dense_k == 256 * row["n"]
            total = row["joint_key_value_bytes"] + delta
            assert total == kbytes + 256 * (row["retained_value_rows"] +
                                            row["extra_sampled_value_rows"]) + 128
            cohort.append({
                "ordinary_keys_as_fraction_dense": Fraction(comp["keys"]["joint40"], dense_k),
                "ordinary_keys_as_fraction_same_full_pack": Fraction(comp["keys"]["joint40"], comp["packed"]),
                "rms_keys_as_fraction_dense": Fraction(kbytes, dense_k),
                "rms_keys_as_fraction_same_full_pack": Fraction(kbytes, comp["packed"]),
                "rms_kv_as_fraction_dense": Fraction(total, 2 * dense_k),
                "rms_kv_as_fraction_same_full_pack_plus_dense_values": Fraction(total, comp["packed"] + dense_k),
                "rms_kv_as_fraction_dense_with_li_draw_allowance": Fraction(
                    total + 8 * row["pool"], 2 * dense_k),
                "rms_kv_as_fraction_dense_with_float64_draw_staging": Fraction(
                    total + 16 * row["pool"], 2 * dense_k),
                "rms_retained_rows_fraction": Fraction(row["retained_value_rows"], row["n"]),
                "rms_both_outputs_value_rows_fraction": Fraction(row["retained_value_rows"] +
                                                                 row["extra_sampled_value_rows"], row["n"]),
            })
        assert len(cohort) == 128
        summary[workload] = {field: p95(c[field] for c in cohort) for field in cohort[0]}
    print(json.dumps(summary, indent=2))
    rev = {field: sha(getattr(args, field)) for field in ("masks", "formats", "refined")}
    rev["source"] = sha(Path(__file__))
    args.output.write_text(json.dumps({"sha256": rev, "p95": summary}, indent=2) + "\n")


if __name__ == "__main__":
    main()
