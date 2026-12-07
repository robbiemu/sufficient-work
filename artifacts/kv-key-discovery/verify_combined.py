#!/usr/bin/env python3
"""Independently compute the DEFLATE ledger from stored bytes and unopened rows."""
import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path


PACKET = Path(__file__).resolve().parent


def read_gzip(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def query(row):
    return row["prompt"], row["layer"], row["group"], row["position"]


def seal(row):
    return row["prompt"], row["layer"], row["group"], row["pool"]


def calculate(formats, masks, refined):
    layouts = {seal(layout): layout["layouts"]["deflate"] for layout in formats["layouts"]}
    mass = {query(row): row for row in masks["rows"]}
    outcomes = {query(row): row for row in refined["rows"]}
    columns = defaultdict(lambda: defaultdict(list))
    assert len(layouts) == 40 and len(outcomes) == len(mass) == 256 and set(mass) == set(outcomes)
    for ident, row in outcomes.items():
        layout = layouts[seal(row)]
        assert layout["raw_pages"] == 0
        n, pool = row["n"], row["pool"]
        exact_keys = layout["packed"] + 256 * (n - pool)
        ordinary_omitted = mass[ident]["arms"]["40"]["joint"]["omitted_rows"]
        rms_omitted = n - row["retained_value_rows"]
        assert ordinary_omitted % 2 == rms_omitted % 2 == 0
        ordinary_keys = exact_keys - 128 * (ordinary_omitted // 2)
        rms_keys = exact_keys - 128 * (rms_omitted // 2)
        values = 256 * (row["retained_value_rows"] + row["extra_sampled_value_rows"])
        joint = 128 + rms_keys + values
        dense_k = 256 * n
        dense_kv = 2 * dense_k
        cohort = columns[row["workload"]]
        cohort["ordinary_keys_as_fraction_dense"].append(Fraction(ordinary_keys, dense_k))
        cohort["ordinary_keys_as_fraction_same_full_pack"].append(Fraction(ordinary_keys, exact_keys))
        cohort["rms_keys_as_fraction_dense"].append(Fraction(rms_keys, dense_k))
        cohort["rms_keys_as_fraction_same_full_pack"].append(Fraction(rms_keys, exact_keys))
        cohort["rms_kv_as_fraction_dense"].append(Fraction(joint, dense_kv))
        cohort["rms_kv_as_fraction_same_full_pack_plus_dense_values"].append(
            Fraction(joint, exact_keys + dense_k))
        # Li models a four-byte write and read. Verbatim Float64 uses eight bytes each way.
        cohort["rms_kv_as_fraction_dense_with_li_draw_allowance"].append(
            Fraction(joint + 8 * pool, dense_kv))
        cohort["rms_kv_as_fraction_dense_with_float64_draw_staging"].append(
            Fraction(joint + 16 * pool, dense_kv))
        cohort["rms_retained_rows_fraction"].append(Fraction(row["retained_value_rows"], n))
        cohort["rms_both_outputs_value_rows_fraction"].append(Fraction(values, dense_k))
    result = {}
    for workload, fields in columns.items():
        assert all(len(items) == 128 for items in fields.values())
        result[workload] = {key: float(sorted(items)[121]) for key, items in fields.items()}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--formats", type=Path, default=PACKET / "formats.json.gz",
                        help="packed format receipt (default: committed formats.json.gz)")
    parser.add_argument("--masks", type=Path, default=PACKET / "paired.json.gz",
                        help="paid mask receipt (default: committed paired.json.gz)")
    parser.add_argument("--refined", type=Path, default=PACKET / "refined-rms.json.gz",
                        help="RMS continuation receipt (default: committed refined-rms.json.gz)")
    parser.add_argument("--summary", type=Path, default=PACKET / "combined-summary.json",
                        help="expected p95 summary (default: committed combined-summary.json)")
    args = parser.parse_args()
    for name, path in vars(args).items():
        if not path.is_file():
            parser.error(f"--{name} file is missing at {path}")

    summary = json.loads(args.summary.read_text())
    for name in ("formats", "masks", "refined"):
        path = getattr(args, name)
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != summary["sha256"][name]:
            raise SystemExit(f"--{name} SHA-256 differs from {args.summary}: {path}")
    result = calculate(read_gzip(args.formats), read_gzip(args.masks), read_gzip(args.refined))
    if result != summary["p95"]:
        raise SystemExit(f"Independent p95 calculation differs from {args.summary}")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
