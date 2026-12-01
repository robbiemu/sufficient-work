#!/usr/bin/env python3
"""Reprice the archived full-key scan decisions with exact mixed-radix record costs."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from statistics import median

from analyze_kv_lattice_frontier import (
    BUDGETS, INPUTS, NORM_PAIR, PAGE, PAGE_HEADER, RAW_ROW, SHORT_ROW, identity, read_groups,
)
from audit_kv_lattice_finite import layout_cost
from replay_kv_rank_value_composition import COMPOSITIONS, COMPACT, NORM_BYTES
from replay_kv_refined_key_scan import line_bytes


SPECTRAL = ("e8/spectral", "scalar/spectral")
PAGE_CHANGE = PAGE * (RAW_ROW - SHORT_ROW)
LAYOUTS = ("compact", "padded_128")


def price(key, mixed, base, page, lattice, compositions):
    count = int(key[4])
    dense = 2 * RAW_ROW * count
    sealed, tail = divmod(count, PAGE)
    old_key, new_key = mixed["ordinary_key_bytes"], mixed["mixed_key_bytes"]
    old_padded, new_padded = mixed["ordinary_key_128_bytes"], mixed["mixed_key_128_bytes"]
    compact_gain, padded_gain = old_key - new_key, old_padded - new_padded
    if (any(int(row["dense_bytes"]) != dense for row in (mixed, base, page, lattice))
            or old_key != page["key_bytes"] or old_padded != page["padded_key_bytes"]
            or old_key != int(base["full_key_bytes"]) or old_key != int(lattice["full_key_bytes"])
            or old_padded != int(lattice["padded_full_key_bytes"])
            or old_key != int(compositions["rank8_full_key_bytes"])
            or compact_gain != mixed["compact_saving_bytes"] or padded_gain != mixed["padded_saving_bytes"]
            or float(base["retention_floor"]) != page["retention_floor"]
            or float(lattice["retention_floor"]) != page["retention_floor"]):
        raise ValueError(f"unmatched rank8 or dense cost at {key}")

    headers = sealed * PAGE_HEADER
    values = sealed * PAGE * SHORT_ROW + tail * RAW_ROW
    old_floors = (old_key + headers + values + NORM_PAIR,
                  old_padded + line_bytes(headers, 128) + values + 128)
    if old_floors[0] != int(base["all_short_page_floor"]):
        raise ValueError(f"unmatched all-short floor at {key}")
    page_floors = tuple(a - b for a, b in zip(old_floors, (compact_gain, padded_gain)))
    policies = {}
    for name in SPECTRAL:
        entry = page["methods"][name]
        raw_pages = entry["raw_pages"]
        if (entry["key_passes"] != 1 or not 0 <= entry["max_error"] <= entry["upper"] + 1e-12
                or not 0 <= entry["upper"] <= .05 or not 0 <= raw_pages <= sealed
                or entry["raw_rows"] != raw_pages * PAGE + tail
                or entry["header_bytes"] != headers or entry["value_payload_bytes"] != values + raw_pages * PAGE_CHANGE
                or entry["backing_bytes"] != old_floors[0] + raw_pages * PAGE_CHANGE
                or entry["aligned_backing_bytes"] != old_floors[1] + raw_pages * PAGE_CHANGE):
            raise ValueError(f"invalid archived {name} decision at {key}")
        policies[name] = tuple(floor + raw_pages * PAGE_CHANGE for floor in page_floors)

    # The retained 79-byte projection has one whole key scan and a
    # sequential value stream. Price the same layout with the new keys.
    old_lattice = {"position": count, "full_key_bytes": old_key, "padded_full_key_bytes": old_padded}
    if layout_cost(old_lattice, 79, "logical_tight") != int(lattice["lattice79_backing_bytes"]):
        raise ValueError(f"unmatched finite lattice cost at {key}")
    policies["finite_79"] = (layout_cost(old_lattice, 79, "logical_tight") - compact_gain,
                             layout_cost(old_lattice, 79, "streams128_tight") - padded_gain)

    for name in COMPOSITIONS:
        if compositions[f"{name}_certified"] != "1":
            continue
        passes = int(compositions["compact_v128_raw_key_scans"]) if name == COMPACT else 1
        value_payload = int(compositions[f"{name}_backing_bytes"]) - passes * old_key - NORM_BYTES
        if passes not in (0, 1, 2, 3) or value_payload < 0 or value_payload % RAW_ROW:
            raise ValueError(f"invalid archived {name} read price at {key}")
        # The selected BF16 value rows are each two 128-byte lines.
        policies[name] = (passes * new_key + value_payload + NORM_BYTES,
                          passes * new_padded + value_payload + 128)
    return {"identity": key, "dense": dense, "sealed_rows": sealed * PAGE, "tail_rows": tail,
            "base": base, "old_floors": old_floors, "page_floors": page_floors,
            "gains": (compact_gain, padded_gain), "policies": policies}


def within(cost, row, budget):
    return 100 * cost <= budget * row["dense"]


def describe_subset(rows, budget, index):
    floor_before = sum(within(r["old_floors"][index], r, budget) for r in rows)
    floor_after = sum(within(r["page_floors"][index], r, budget) for r in rows)
    possible = [r for r in rows if within(r["page_floors"][index], r, budget)]
    page = [r for r in rows if any(within(r["policies"][name][index], r, budget) for name in SPECTRAL)]
    any_policy = [r for r in rows if any(within(cost[index], r, budget) for cost in r["policies"].values())]
    previous = [r for r in rows if within(r["old_floors"][index], r, budget)]
    above = [r for r in rows if not within(r["old_floors"][index], r, budget)]
    allowance = Counter((budget * r["dense"] // 100 - r["page_floors"][index]) // PAGE_CHANGE
                        for r in possible)
    winners = Counter(min(r["policies"], key=lambda name: (r["policies"][name][index], name))
                      for r in any_policy)
    return {
        "groups": len(rows), "all_short_fits_before": floor_before,
        "all_short_fits_after": floor_after, "above_previous_floor_now_fits": floor_after - floor_before,
        "above_previous_compact_floor_now_fits": sum(not within(r["old_floors"][0], r, budget) for r in possible),
        "previously_possible_still_fit_floor": sum(within(r["page_floors"][index], r, budget) for r in previous),
        "fixed_page_decision_fits": len(page),
        "fixed_page_decision_fits_above_previous_floor": sum(not within(r["old_floors"][index], r, budget) for r in page),
        "fixed_page_decision_fits_above_previous_compact_floor": sum(not within(r["old_floors"][0], r, budget) for r in page),
        "fixed_page_decision_fits_by_stratum": dict(sorted(Counter("/".join(r["identity"][:2]) for r in page).items())),
        "any_full_scan_candidate_fits": len(any_policy),
        "any_full_scan_candidate_fits_by_stratum": dict(sorted(
            Counter("/".join(r["identity"][:2]) for r in any_policy).items())),
        "any_full_scan_candidate_fits_winner": dict(sorted(winners.items())),
        "fits_by_policy": {name: sum(name in r["policies"] and within(r["policies"][name][index], r, budget)
                                     for r in rows)
                           for name in (*SPECTRAL, "finite_79", *COMPOSITIONS)},
        "raw_page_allowance_after_where_feasible": dict(sorted(allowance.items())),
        "median_saving_bytes_per_sealed_row": median(r["gains"][index] / r["sealed_rows"] for r in rows) if rows else None,
        "above_previous_floor_median_saving_bytes_per_sealed_row": (
            median(r["gains"][index] / r["sealed_rows"] for r in above) if above else None),
    }


def summarize(rows):
    reports = {}
    for budget in BUDGETS:
        missed = [r for r in rows if not within(int(r["base"]["best_archived_backing"]), r, budget)]
        if any(int(r["base"][f"uncovered_{budget}"]) !=
               int(not within(int(r["base"]["best_archived_backing"]), r, budget)) for r in rows):
            raise ValueError(f"unmatched original {budget}% coverage flags")
        entry = {"previous_logical_union_coverage": len(rows) - len(missed), "previous_logical_union_misses": len(missed)}
        for index, layout in enumerate(LAYOUTS):
            entry[layout] = describe_subset(missed, budget, index)
        compact = entry["compact"]
        entry["logical_union_with_mixed_rank_full_scan_candidates"] = (
            entry["previous_logical_union_coverage"] + compact["any_full_scan_candidate_fits"])
        reports[str(budget)] = entry
    near = [r for r in rows if int(r["base"]["uncovered_46"])]
    ordered_near = sorted(near, key=lambda r: (
        (int(r["base"]["best_archived_backing"]) * 100 - 46 * r["dense"]) / r["dense"], r["identity"]))
    examples = []
    for r in ordered_near[:5]:
        examples.append({
            "identity": r["identity"], "budget_bytes": 46 * r["dense"] // 100,
            "archived_best_policy": r["base"]["best_archived_policy"],
            "archived_best": int(r["base"]["best_archived_backing"]),
            "archived_spectral_raw_pages": {name: int(r["base"][f"{name}_raw_pages"]) for name in ("e8", "scalar")},
            "all_short_floor_compact_before_and_after": [r["old_floors"][0], r["page_floors"][0]],
            "saving_compact_and_padded": r["gains"], "mixed_policy_costs_compact_and_padded": r["policies"],
        })
    return reports, examples


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key_ledger", type=Path)
    parser.add_argument("frontier_ledger", type=Path)
    parser.add_argument("summary", type=Path)
    parser.add_argument("--artifacts", type=Path, default=Path("artifacts"))
    args = parser.parse_args()
    sources = (args.key_ledger, args.frontier_ledger,
               *(args.artifacts / INPUTS[n] for n in ("pages", "finite", "compositions")))
    mixed, base, pages, lattice, values = (read_groups(path) for path in sources)
    if len(mixed) != 7168 or any(t.keys() != mixed.keys() for t in (base, pages, lattice, values)):
        raise ValueError("expected identical 7,168-group keys in mixed and archived ledgers")
    rows = [price(k, mixed[k], base[k], pages[k], lattice[k], values[k]) for k in sorted(mixed)]
    budgets, nearest = summarize(rows)
    result = {"denominator": "historical BF16 K/V backing reads, 512 bytes per token", "groups": len(rows),
              "padded_128_scope": "per-record rank padding and independently aligned streams, over the original logical misses",
              "budgets": budgets, "nearest_46_pct_archived_misses": nearest,
              "input_sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in sources}}
    args.summary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
