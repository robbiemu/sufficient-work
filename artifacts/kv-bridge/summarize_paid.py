#!/usr/bin/env python3
"""Compare matched paid key and value ledgers with one norm metadata line."""
from fractions import Fraction
import gzip
import json
from pathlib import Path


NORM_LINE = 128


def p95(values):
    values = sorted(values)
    return float(values[(95 * len(values) - 1) // 100])


def total(ledger):
    return ledger["paid_key_bytes"] + ledger["exact_value_bytes"] + NORM_LINE


def main():
    base = Path(__file__).resolve().parent
    with gzip.open(base / "progressive_first_entry.json.gz", "rt") as src:
        rows = json.load(src)["rows"]
    summary = {}
    for workload in ("pg19", "ruler"):
        cohort = [row for row in rows if row["workload"] == workload]
        assert len(cohort) == 128
        data = []
        for row in cohort:
            n, m = row["n"], row["pool"]
            initial = row["methods"]["li_light_only"]
            entry = row["methods"]["first_entry_light_only"]
            initial_favorable = 84 * m + 2 * initial["exact_value_bytes"] + NORM_LINE
            entry_favorable = 84 * m + 2 * entry["exact_value_bytes"] + NORM_LINE
            data.append({
                "original_li_kv_fraction_bf16": Fraction(total(initial), 512 * n),
                "first_entry_key_fraction_bf16": Fraction(entry["paid_key_bytes"], 256 * n),
                "first_entry_key_fraction_full_packed": Fraction(entry["paid_key_bytes"], entry["complete_packed_key_scan_bytes"]),
                "first_entry_whole_page_key_fraction_bf16": Fraction(entry["whole_page_suffix_key_bytes"], 256 * n),
                "first_entry_kv_fraction_bf16": Fraction(total(entry), 512 * n),
                "first_entry_kv_fraction_bf16_with_materialized_draws": Fraction(total(entry) + 8*m, 512 * n),
                "first_entry_share_of_paired_li_kv": Fraction(total(entry), total(initial)),
                "favorable_original_li_kv_fraction_bf16": Fraction(initial_favorable, 512 * n),
                "favorable_first_entry_kv_fraction_bf16": Fraction(entry_favorable, 512 * n),
                "first_entry_excess_B_per_pool_row": Fraction(entry["excess_over_sample_floor"], m),
            })
        summary[workload] = {name: p95(r[name] for r in data) for name in data[0]}
        summary[workload]["calls_with_first_entry_lower_than_matched_li"] = sum(
            r["first_entry_share_of_paired_li_kv"] < 1 for r in data)
        summary[workload]["calls_with_key_excess_below_84"] = sum(
            r["first_entry_excess_B_per_pool_row"] < 84 for r in data)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
