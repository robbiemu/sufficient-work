#!/usr/bin/env python3
"""Summarize paired total and key bytes after the independent first-entry replay."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path


ARM_NAMES = ("li", "li_light_only", "bennett", "bennett_blind_light_only",
             "first_entry", "first_entry_light_only")


def stats(values):
    x = sorted(values)
    return {"p50": x[(len(x) - 1) // 2], "p95": x[(95 * len(x) - 1) // 100], "max": x[-1]}


def identity(row):
    return tuple(row[k] for k in ("prompt", "layer", "group", "position"))


def totals(entry):
    return entry["paid_key_bytes"] + entry["exact_value_bytes"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "extended", "stops", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    with gzip.open(args.original, "rt") as source:
        original = json.load(source)
    with gzip.open(args.extended, "rt") as source:
        extended = json.load(source)
    stop_rows = {identity(row): row for row in json.loads(args.stops.read_bytes())["rows"]}
    old = {identity(row): row for row in original["rows"]}
    new = {identity(row): row for row in extended["rows"]}
    assert len(old) == len(new) == len(stop_rows) == 256 and set(old) == set(new) == set(stop_rows)
    works = {}
    for key, row in new.items():
        assert all(entry == row["methods"][arm] for arm, entry in old[key]["methods"].items())
        stage = stop_rows[key]["methods"]["first_entry"]
        assert not stage["fallback"]
        assert row["methods"]["first_entry"]["exact_value_bytes"] == (stage["sampled_rows"] + row["n"] - row["pool"]) * 256
        works.setdefault(row["workload"], []).append(row)
    output = {}
    for workload, rows in works.items():
        output[workload] = {}
        for name in ARM_NAMES:
            arm = lambda row: row["methods"][name]
            control = lambda row: row["methods"]["li_light_only"]
            output[workload][name] = dict(
                calls=len(rows),
                key_fraction_dense=stats(arm(r)["paid_key_bytes"] / (256 * r["n"]) for r in rows),
                key_fraction_exact_packed=stats(arm(r)["paid_key_bytes"] / arm(r)["complete_packed_key_scan_bytes"]
                                                for r in rows),
                total_fraction_dense_kv=stats(totals(arm(r)) / (512 * r["n"]) for r in rows),
                total_fraction_exact_packed_key_plus_dense_v=stats(
                    totals(arm(r)) / (arm(r)["complete_packed_key_scan_bytes"] + 256 * r["n"]) for r in rows),
                total_fraction_paired_li_light_only=stats(totals(arm(r)) / totals(control(r)) for r in rows),
                total_lower_than_paired_li_light_only=sum(totals(arm(r)) < totals(control(r)) for r in rows),
                exact_sampled_pool_rows=stats(arm(r)["exact_value_bytes"] // 256 - (r["n"] - r["pool"])
                                               for r in rows),
                value_only_sample_rows=stats(arm(r)["value_only_sample_rows"] for r in rows),
                excess_over_raw_sample_key_floor_B_per_pool_row=stats(arm(r)["excess_over_sample_floor"] / r["pool"]
                                                                      for r in rows),
                calls_below_84_B_excess=sum(arm(r)["below_84_B_per_pool_row"] for r in rows),
            )
    for workload, rows in works.items():
        output[workload]["first_entry_max_error_over_rms"] = max(
            stop_rows[identity(row)]["methods"]["first_entry"]["max_error_over_rms"] for row in rows)
    output["sha256"] = {name: hashlib.sha256(getattr(args, name).read_bytes()).hexdigest()
                        for name in ("original", "extended", "stops")}
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
