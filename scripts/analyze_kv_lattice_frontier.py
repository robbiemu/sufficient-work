#!/usr/bin/env python3
"""Join the certified 16K backing ledgers and price their remaining gaps."""

import argparse
import csv
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
from statistics import median


IDENTITY = ("cohort", "workload", "prompt", "layer", "position", "group")
INPUTS = {
    "finite": "kv_decoder_lattice_finite_groups_16k.csv.gz",
    "coverage": "kv_decoder_coverage_groups_16k.csv.gz",
    "pages": "kv_decoder_page_value_residuals_groups_16k.jsonl.gz",
    "compositions": "kv_decoder_rank_value_composition_groups_16k.csv.gz",
    "anchors": "kv_decoder_query_lattice_groups_16k.csv.gz",
    "mixtures": "kv_decoder_query_lattice_refinement_groups_16k.csv.gz",
}
BUDGETS = (44, 46, 48)
PAGE = 128
SHORT_ROW = 66
RAW_ROW = 256
PAGE_HEADER = 272
NORM_PAIR = 16


def identity(row):
    return tuple(str(row[field]) for field in IDENTITY)


def read_groups(path):
    groups = {}
    with gzip.open(path, "rt", newline="") as stream:
        rows = csv.DictReader(stream) if path.name.endswith(".csv.gz") else map(json.loads, stream)
        for row in rows:
            key = identity(row)
            if key in groups:
                raise ValueError(f"duplicate group in {path}: {key}")
            groups[key] = row
    return groups


def selected_anchor_cost(anchor, mixture):
    state = 49152 + 512 + 6304 * int(anchor["state_attempted"])
    if anchor["served"] == "1":
        return state
    if mixture.get("new_hit") == "1":
        return state + 158 * RAW_ROW + sum(int(mixture[name]) for name in
                                          ("support_bytes", "historical_tail_bytes", "state_bytes"))
    return None


def build_ledger(groups):
    identities = groups["finite"].keys()
    if len(identities) != 7168 or any(table.keys() != identities for name, table in groups.items()
                                     if name != "mixtures") or not groups["mixtures"].keys() <= identities:
        raise ValueError("expected the same 7,168 group identities and a subset of mixture trials")
    for key in sorted(identities, key=lambda row: (*row[:3], *map(int, row[3:]))):
        f, c, p, v, a = (groups[n][key] for n in ("finite", "coverage", "pages", "compositions", "anchors"))
        n = int(key[4])
        dense = 2 * RAW_ROW * n
        if any(int(row["dense_bytes"]) != dense for row in (f, c, p)):
            raise ValueError(f"unmatched dense cost at {key}")
        if float(f["retention_floor"]) != float(c["retention_floor"]) or float(f["retention_floor"]) != p["retention_floor"]:
            raise ValueError(f"unmatched retention floor at {key}")
        e8, scalar = (p["methods"][f"{kind}/spectral"] for kind in ("e8", "scalar"))
        if any(method["key_passes"] != 1 or method["upper"] > .05 for method in (e8, scalar)):
            raise ValueError(f"expected certified one-scan page controls at {key}")
        full_pages, tail = divmod(n, PAGE)
        floor = int(p["key_bytes"]) + full_pages * (PAGE_HEADER + SHORT_ROW * PAGE) + tail * RAW_ROW + NORM_PAIR
        page_saving = PAGE * (RAW_ROW - SHORT_ROW)
        if any(method["backing_bytes"] != floor + page_saving * method["raw_pages"] for method in (e8, scalar)):
            raise ValueError(f"unmatched single-scan page cost at {key}")

        policies = {"prior_seven": int(f["seven_backing"]), "finite_79": int(f["lattice79_backing_bytes"]),
                    "page_e8": e8["backing_bytes"], "page_scalar": scalar["backing_bytes"]}
        for name in ("exact_v1", "exact_v32", "exact_v128", "compact_v128"):
            if v[f"{name}_certified"] == "1":
                policies[name] = int(v[f"{name}_backing_bytes"])
        anchor = selected_anchor_cost(a, groups["mixtures"].get(key, {}))
        if anchor is not None:
            policies["anchor"] = anchor
        winner = min(policies, key=lambda name: (policies[name], name))

        if c["k4a_certified"] != "1" or int(c["rank_values_per_scan_bytes"]) != 132 * n:
            raise ValueError(f"unmatched fixed-INT8 key control at {key}")
        fixed = int(c["k4a_backing_bytes"])
        metrics = {**dict(zip(IDENTITY, key, strict=True)), "dense_bytes": dense,
                   "retention_floor": p["retention_floor"], "best_archived_backing": policies[winner],
                   "best_archived_policy": winner, "all_short_page_floor": floor,
                   "full_key_bytes": int(p["key_bytes"]), "e8_raw_pages": e8["raw_pages"],
                   "scalar_raw_pages": scalar["raw_pages"], "selective_fixed79_bytes": fixed - (132 - 79) * n,
                   "selective_fixed100_bytes": fixed - (132 - 100) * n}
        for budget in BUDGETS:
            limit = budget * dense // 100
            metrics[f"uncovered_{budget}"] = int(policies[winner] > limit)
            metrics[f"page_allowance_{budget}"] = (limit - floor) // page_saving
        yield metrics


def summaries(rows):
    outputs = {}
    for budget in BUDGETS:
        misses = [row for row in rows if row[f"uncovered_{budget}"]]
        possible = [row for row in misses if row[f"page_allowance_{budget}"] >= 0]
        above_floor = [row for row in misses if row[f"page_allowance_{budget}"] < 0]
        limit = lambda row: budget * row["dense_bytes"] // 100
        needed = [min(row["e8_raw_pages"], row["scalar_raw_pages"]) - row[f"page_allowance_{budget}"]
                  for row in possible]
        outputs[str(budget)] = {
            "missed": len(misses),
            "feasible_at_all_short_floor": len(possible),
            "above_page_floor": len(above_floor),
            "above_floor_median_shortfall_per_sealed_row": median(
                (row["all_short_page_floor"] - limit(row)) / (int(row["position"]) // PAGE * PAGE)
                for row in above_floor) if above_floor else None,
            "raw_page_reductions_needed": {str(n): needed.count(n) for n in sorted(set(needed))},
            "fixed_decision_79_under_budget": sum(row["selective_fixed79_bytes"] <= limit(row) for row in rows),
            "fixed_decision_100_under_budget": sum(row["selective_fixed100_bytes"] <= limit(row) for row in rows),
            "misses_projected_to_fit_79": sum(row["selective_fixed79_bytes"] <= limit(row) for row in misses),
            "misses_projected_to_fit_100": sum(row["selective_fixed100_bytes"] <= limit(row) for row in misses),
            "misses_79_median_headroom_per_historical_row": median(
                (limit(row) - row["selective_fixed79_bytes"]) / int(row["position"]) for row in misses),
            "misses_79_min_headroom_per_historical_row": min(
                (limit(row) - row["selective_fixed79_bytes"]) / int(row["position"]) for row in misses),
        }
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ledger", type=Path, help="output per-group gzip CSV")
    parser.add_argument("summary", type=Path, help="output JSON for the three operating points")
    parser.add_argument("--artifacts", type=Path, default=Path("artifacts"))
    args = parser.parse_args()
    inputs = {name: args.artifacts / path for name, path in INPUTS.items()}
    rows = list(build_ledger({name: read_groups(path) for name, path in inputs.items()}))
    with args.ledger.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as packed:
        with io.TextIOWrapper(packed, encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    summary = {"denominator": "historical BF16 K/V backing reads, 512 bytes per token",
               "groups": len(rows), "budgets": summaries(rows),
               "ledger_sha256": sha256(args.ledger.read_bytes()).hexdigest(),
               "inputs": {path.name: sha256(path.read_bytes()).hexdigest() for path in inputs.values()}}
    args.summary.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
