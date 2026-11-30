#!/usr/bin/env python3
"""Reprice archived exact-score BF16 value selectors with exact packed rank keys."""

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import gzip
import io
from itertools import accumulate
import json
from math import inf
from pathlib import Path
from statistics import mean
import xml.etree.ElementTree as ET

from replay_kv_coverage import BANDS, FIELDS, IDENTITY, POLICIES, certified, group_rows


GROUPS = 7168
ROW_BYTES = 256
BLOCK = 128
HEADS = 6
NORM_BYTES = 8
EXACT = {"exact_v1": 1, "exact_v32": 32, "exact_v128": 128}
COMPACT = "compact_v128"
COMPOSITIONS = (*EXACT, COMPACT)
OUTPUT_FIELDS = (
    *IDENTITY, "rank8_full_key_bytes", "compact_v128_raw_key_scans",
    *(f"{name}_{field}" for name in COMPOSITIONS for field in ("backing_bytes", "certified")),
    "compact_v128_scratch_bytes", "compact_v128_derived_spill_bytes",
)
ACCOUNTING = {
    "backing": (False, False),
    "joint_and_compact_scratch": (True, False),
    "joint_and_compact_scratch_plus_rank_value_rereads": (True, True),
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def identity(row):
    return tuple(row[field] for field in IDENTITY)


def coverage_rows(path):
    rows = {}
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        check(tuple(reader.fieldnames or ()) == FIELDS, "unexpected coverage columns")
        integers = (*IDENTITY[3:], *(field for field in FIELDS[len(IDENTITY):] if field != "retention_floor"))
        for row in reader:
            row.update({field: int(row[field]) for field in integers})
            row["retention_floor"] = float(row["retention_floor"])
            key = identity(row)
            check(key not in rows and 0. <= row["retention_floor"] <= 1.
                  and 0 < row["dense_bytes"] == 2 * ROW_BYTES * row["position"]
                  and all(row[field] >= 0 for field in integers)
                  and all(row[f"{name}_certified"] in (0, 1) for name in POLICIES),
                  f"invalid coverage row {key}")
            rows[key] = row
    return rows


def value_rows(path):
    tables = {name: {} for name in ("key_scan", "compact_weight_scan")}
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            if row["run"] not in tables:
                continue
            table = tables[row["run"]]
            row["cohort"] = row["cohort"].replace("_", "-")
            row["workload"] = row["prompt"].split("-", 1)[0]
            key = identity(row)
            check(key not in table and row["split"] == "evaluation"
                  and row["history"] == row["position"] and row["workload"] in ("pg19", "ruler"),
                  f"invalid value row {key}")
            table[key] = row
    return tables["key_scan"], tables["compact_weight_scan"]


def full_rank_scan(rank, coverage, key):
    history = coverage["position"]
    complete, tail = divmod(history, BLOCK)
    raw_records = rank["raw_sealed_records"]
    coded = complete - raw_records
    raw_rows = raw_records * BLOCK + tail
    base = 64 + complete + 512 * coded + 128 * BLOCK * coded + ROW_BYTES * raw_rows
    directory = 4 * (complete + 1)
    suffix = rank["rank_stored_bytes"]
    check(0 <= raw_records <= complete and rank["tail_rows"] == tail
          and rank["rank_directory_stored_bytes"] == directory
          and 0 <= suffix <= coded * BLOCK * ROW_BYTES
          and rank["stored_key_bytes"] == base + directory + suffix
          and 0 <= rank["rank_payload_read"] <= suffix
          and rank["key_bytes"] == base + rank["rank_directory_read"] + rank["rank_payload_read"]
          and rank["logical_kv_bytes"] == rank["key_bytes"] + 132 * history + 16
          and rank["value_bytes"] == coverage["rank_values_per_scan_bytes"] == 132 * history
          and rank["refinement_batches"] == coverage["rank_refinement_batches"]
          and rank["logical_kv_bytes"] == coverage["k4a_backing_bytes"]
          and rank["verified"] is True and certified(rank["error"], rank["certified_upper"])
          and coverage["k4a_certified"] == 1, f"rank-suffix ledger mismatch for {key}")
    return rank["stored_key_bytes"]


def checked_selection(entry, history, block, key, *, compact=False):
    scans, retry, prior = 1, False, 0
    if compact:
        scans = entry["raw_key_scans"]
        retry = entry["dense_fallback"]
        prior = entry["prior_value_tokens"]
        check(type(retry) is bool and scans - 2 * retry in (0, 1)
              and entry["dense_reread"] is retry and (retry or prior == 0),
              f"compact scan accounting mismatch for {key}")
    tokens = entry["tokens"]
    extents = entry["extents"]
    check(0 <= tokens <= history and tokens % block in (0, history % block)
          and (tokens + BLOCK - 1) // BLOCK <= extents <= min(tokens, (history + BLOCK - 1) // BLOCK)
          and (block != BLOCK or extents == (tokens + BLOCK - 1) // BLOCK)
          and (not retry or tokens == history)
          and entry["dense_completion"] is (tokens == history)
          and entry["key_bytes"] == ROW_BYTES * history * scans
          and entry["value_bytes"] == ROW_BYTES * (tokens + prior)
          and entry["logical_bytes"] == entry["key_bytes"] + entry["value_bytes"] + NORM_BYTES
          and entry["verified"] is True and 0. <= entry["error"] <= .05,
          f"value selector {block} disagrees with its read model or tolerance for {key}")
    if "directed_error_upper" in entry:
        check(certified(entry["error"], entry["directed_error_upper"]), f"directed audit failed for {key}")
    return scans


def compact_scratch(entry, history, scans, key):
    first_scan = scans - 2 * entry["dense_fallback"]
    blocks = (history + BLOCK - 1) // BLOCK
    first_rows = entry["prior_value_tokens"] if entry["dense_fallback"] else entry["tokens"]
    first_blocks = (first_rows + BLOCK - 1) // BLOCK
    header = first_scan * 4 * 8 * HEADS * blocks
    weights_written = first_scan * 2 * HEADS * history
    weights_read = 2 * HEADS * first_rows
    scratch = weights_written + weights_read + 2 * header
    spill = first_scan * 8 * HEADS * (5 * blocks + first_blocks)
    check(0 <= first_rows <= history and first_rows % BLOCK in (0, history % BLOCK)
          and (first_scan or not first_rows)
          and entry["scratch_weight_write_bytes"] == weights_written
          and entry["scratch_weight_read_bytes"] == weights_read
          and entry["scratch_header_write_bytes"] == entry["scratch_header_read_bytes"] == header
          and entry["scratch_bytes"] == scratch
          and entry["modeled_total_bytes"] == entry["logical_bytes"] + scratch
          and entry["bytes_if_derived_scalars_spill"] == spill
          and entry["total_if_derived_scalars_spill"] == entry["modeled_total_bytes"] + spill,
          f"compact scratch mismatch for {key}")
    return scratch, spill


def audit_directed_samples(directory, exact, compact):
    # Both cohorts use disjoint prompts. The directed checks predate the key substitution.
    local = ("prompt", "layer", "position", "group")
    exact_local = {tuple(row[field] for field in local): row for row in exact.values()}
    compact_local = {tuple(row[field] for field in local): row for row in compact.values()}
    exact_audit = json.loads((directory / "kv_decoder_numerical_audits_16k.json").read_text())
    compact_audit = json.loads((directory / "kv_decoder_compact_weights_16k.json").read_text())
    exact_bounds = []
    compact_bounds = []
    for case in exact_audit["page_and_raw_value_scan_directed_samples"].values():
        row = exact_local[tuple(case[field] for field in local)]
        for block in EXACT.values():
            name = f"exact_values_{block}"
            sampled = case["key_variants"]["methods"][name]
            observed = row["methods"][name]
            check(sampled["verified"] is True and sampled["tokens"] == observed["tokens"]
                  and certified(observed["error"], sampled["directed_error_upper"]),
                  f"directed exact value audit mismatch for {identity(row)} / {block}")
            exact_bounds.append(sampled["directed_error_upper"])
    for cohort in compact_audit["cohorts"].values():
        for case in cohort["highest_direct_error_directed_audits"].values():
            row = compact_local[tuple(case[field] for field in local)]
            observed = row["methods"]["compact_weights_128"]["error"]
            check(case["verified"] is True and abs(observed - case["error"]) <= 1e-12
                  and certified(observed, case["directed_error_upper"]),
                  f"directed compact value audit mismatch for {identity(row)}")
            compact_bounds.append(case["directed_error_upper"])
    return {name: {"cases": len(bounds), "max_upper": max(bounds)}
            for name, bounds in (("exact_values", exact_bounds), ("compact", compact_bounds))}


def join(directory):
    coverage = coverage_rows(directory / "kv_decoder_coverage_groups_16k.csv.gz")
    ranks = (group_rows(directory / "kv_decoder_channel_rank_suffix_groups_16k.jsonl.gz", "original")
             | group_rows(directory / "kv_decoder_channel_rank_suffix_groups_16k_follow_up.jsonl.gz", "follow-up"))
    exact, compact = value_rows(directory / "kv_decoder_group_results_16k.jsonl.gz")
    check(len(coverage) == GROUPS and all(table.keys() == coverage.keys() for table in (ranks, exact, compact)),
          "coverage, rank and both value ledgers must describe the same 7,168 groups")
    rows = []
    audit = {name: {"max_observed_error": 0., "dense_completions": 0, "raw_key_scans": Counter()}
             for name in COMPOSITIONS}
    for key, row in sorted(coverage.items()):
        history, dense = row["position"], row["dense_bytes"]
        check(exact[key]["dense_bytes"] == compact[key]["dense_bytes"] == dense,
              f"value ledger dense denominator mismatch for {key}")
        rank_bytes = full_rank_scan(ranks[key]["methods"]["8"], row, key)
        row["rank8_full_key_bytes"] = rank_bytes
        entries = {name: exact[key]["methods"][f"exact_values_{block}"] for name, block in EXACT.items()}
        entries[COMPACT] = compact[key]["methods"]["compact_weights_128"]
        for name, entry in entries.items():
            scans = checked_selection(entry, history, EXACT.get(name, BLOCK), key, compact=name == COMPACT)
            row[f"{name}_backing_bytes"] = entry["logical_bytes"] - entry["key_bytes"] + scans * rank_bytes
            row[f"{name}_certified"] = int(entry["verified"])
            audit[name]["max_observed_error"] = max(audit[name]["max_observed_error"], entry["error"])
            audit[name]["dense_completions"] += entry["dense_completion"]
            audit[name]["raw_key_scans"][scans] += 1
            if name == COMPACT:
                row["compact_v128_raw_key_scans"] = scans
                row["compact_v128_scratch_bytes"], row["compact_v128_derived_spill_bytes"] = compact_scratch(
                    entry, history, scans, key)
        rows.append(row)
    return rows, {"compositions": audit, "directed_samples": audit_directed_samples(directory, exact, compact)}


def write_ledger(path, rows):
    with path.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as packed:
        with io.TextIOWrapper(packed, encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, OUTPUT_FIELDS, extrasaction="ignore", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


def backing(row, policy):
    return row[f"{policy}_backing_bytes"] if row[f"{policy}_certified"] else inf


def baseline_costs(row, joint_scratch, rank_value_rereads):
    costs = {name: backing(row, name) for name in POLICIES}
    if joint_scratch:
        costs["k1b"] += row["joint_temporary_bytes"]
        costs["combined"] += row["joint_temporary_bytes"]
    if rank_value_rereads:
        costs["k4a"] += row["rank_refinement_batches"] * row["rank_values_per_scan_bytes"]
    return {**costs, "union": min(costs.values())}


def dense_ratios(rows, costs):
    return [cost / row["dense_bytes"] for row, cost in zip(rows, costs, strict=True)]


def area(ratios):
    return mean(max(0., 1. - ratio) for ratio in ratios)


def p95(ratios):
    return sorted(ratios)[(95 * len(ratios) + 99) // 100 - 1]


def curve(rows, costs):
    counts = [0] * 101
    for row, cost in zip(rows, costs, strict=True):
        dense = row["dense_bytes"]
        if cost <= dense:
            counts[(100 * cost + dense - 1) // dense] += 1
    return list(accumulate(counts))


def added_metrics(rows, baseline, candidate, baseline_area, baseline_curve):
    combined = [min(left, right) for left, right in zip(baseline, candidate, strict=True)]
    combined_area = area(dense_ratios(rows, combined))
    combined_curve = curve(rows, combined)
    new_groups = [right - left for left, right in zip(baseline_curve, combined_curve, strict=True)]
    return {"incremental_area": combined_area - baseline_area, "new_groups_at_38": new_groups[38],
            "total_groups_at_38": combined_curve[38], "new_groups_at_each_integer_budget_percent": new_groups}


def scenarios(rows, candidates):
    report = {}
    for name, (joint_scratch, rank_value_rereads) in ACCOUNTING.items():
        baseline = [baseline_costs(row, joint_scratch, rank_value_rereads)["union"] for row in rows]
        baseline_area = area(dense_ratios(rows, baseline))
        baseline_curve = curve(rows, baseline)
        selected = (("compact_v128_with_scratch", "compact_v128_with_scratch_and_spill")
                    if joint_scratch else (*COMPOSITIONS, "any_composition"))
        report[name] = {"baseline_area": baseline_area, "baseline_at_38": baseline_curve[38],
                        "baseline_at_each_integer_budget_percent": baseline_curve,
                        "additions": {candidate: added_metrics(rows, baseline, candidates[candidate],
                                                               baseline_area, baseline_curve)
                                      for candidate in selected}}
    return report


def band(row):
    return BANDS[bisect_left((.5, .8), row["retention_floor"])]


def slices(rows):
    keys = defaultdict(list)
    for row in rows:
        keys["all"].append(row)
        keys[f"band/{band(row)}"].append(row)
        keys[f"workload/{row['workload']}"].append(row)
        keys[f"cohort_workload/{row['cohort']}/{row['workload']}"].append(row)
    return keys


def summarize(rows):
    candidates = {name: [backing(row, name) for row in rows] for name in COMPOSITIONS}
    candidates["any_composition"] = list(map(min, zip(*candidates.values(), strict=True)))
    compact = candidates[COMPACT]
    candidates["compact_v128_with_scratch"] = [cost + row["compact_v128_scratch_bytes"]
                                                for cost, row in zip(compact, rows, strict=True)]
    candidates["compact_v128_with_scratch_and_spill"] = [
        cost + row["compact_v128_derived_spill_bytes"]
        for cost, row in zip(candidates["compact_v128_with_scratch"], rows, strict=True)
    ]
    return {"groups": len(rows), "p95": {name: p95(dense_ratios(rows, costs)) for name, costs in candidates.items()},
            "conventions": scenarios(rows, candidates)}


def reproduce_prior_38(rows, figure):
    # At 38%, the historical published union coincides with K3 in every band.
    # Recover this slice without asking the historical SVG for per-group costs.
    k3 = [backing(row, "k3") for row in rows]
    baseline = curve(rows, k3)[38]
    report = {"baseline_at_38": baseline, "new_groups_at_38": {}}
    for name in (*EXACT, COMPACT):
        reads = [backing(row, name) + (row["compact_v128_scratch_bytes"] if name == COMPACT else 0)
                 for row in rows]
        total = curve(rows, list(map(min, zip(k3, reads, strict=True))))[38]
        report["new_groups_at_38"][name] = total - baseline
    if figure is None:
        return report

    published = json.loads(ET.parse(figure).getroot().find("{*}metadata").text)["coverage"]
    for panel in published["bands"]:
        subset = [row for row in rows if band(row) == panel["label"]]
        check(len(subset) == panel["groups"], f"prior figure size mismatch for {panel['label']}")
        for method, metadata in panel["methods"].items():
            costs = [baseline_costs(row, True, False)[method] for row in subset]
            counts = curve(subset, costs)
            shares = [round(100 * counts[budget] / len(subset), 2) for budget in published["budgets"]]
            check(shares == metadata["curve"] and round(100 * area(dense_ratios(subset, costs)), 4)
                  == metadata["area"], f"prior figure curve mismatch for {panel['label']} / {method}")
        index = published["budgets"].index(38)
        check(panel["methods"]["union"]["curve"][index] == panel["methods"]["k3"]["curve"][index],
              f"prior union differs from K3 at 38% for {panel['label']}")
    report["published_curve_verified"] = True
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", type=Path, default=Path("artifacts"))
    parser.add_argument("--ledger-out", type=Path, help="write the joined composition CSV.gz")
    parser.add_argument("--prior-figure", type=Path, help="verify the historical d6dc4ec SVG curves")
    args = parser.parse_args()
    rows, audit = join(args.artifacts)
    report = {"audit": audit, "prior_mixed_at_38": reproduce_prior_38(rows, args.prior_figure),
              "slices": {name: summarize(subset) for name, subset in slices(rows).items()}}
    if args.ledger_out:
        write_ledger(args.ledger_out, rows)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
