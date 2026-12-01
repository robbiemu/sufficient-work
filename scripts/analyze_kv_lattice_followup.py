#!/usr/bin/env python3
"""Join the follow-up KV coverage by the complete frozen group identity."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from analyze_kv_lattice_frontier import BUDGETS, read_groups
from analyze_kv_mixed_rank_coverage import price, within


ARTIFACTS = Path(__file__).resolve().parents[1] / "artifacts"
INPUTS = {
    "frontier": "kv_lattice_target_groups_16k.csv.gz",
    "joint": "kv_decoder_selective_lattice_groups_16k.jsonl.gz",
    "joint_mixed": "kv_decoder_selective_mixed_rank_groups_16k.jsonl.gz",
    "page_controls": "kv_decoder_page_value_residuals_groups_16k.jsonl.gz",
    "page_search": "kv_decoder_page_search_groups_16k.jsonl.gz",
    "neighborhood": "kv_decoder_e8_neighborhood_groups_16k.jsonl.gz",
    "mixed_keys": "kv_decoder_mixed_rank_suffix_groups_16k.jsonl.gz",
    "mixed_page_search": "kv_decoder_mixed_page_frontier_groups_16k.jsonl.gz",
    "finite": "kv_decoder_lattice_finite_groups_16k.csv.gz",
    "compositions": "kv_decoder_rank_value_composition_groups_16k.csv.gz",
}


def run(artifacts):
    t = {k: read_groups(artifacts / v) for k, v in INPUTS.items()}
    base = t["frontier"]
    joined = ("joint", "page_controls", "mixed_keys", "finite", "compositions")
    if len(base) != 7168 or any(t[name].keys() != base.keys() for name in joined):
        raise ValueError("the complete frozen group identities must agree")
    if any(not t[name].keys() <= base.keys() for name in set(t) - set(joined) - {"frontier"}):
        raise ValueError("a replay group is outside the frozen census")

    global_pages = {**t["page_search"], **t["mixed_page_search"]}
    if len(global_pages) != len(t["page_search"]) + len(t["mixed_page_search"]):
        raise ValueError("duplicate fresh page-search group")
    costs = {k: price(k, *(t[name][k] for name in (
        "mixed_keys", "frontier", "page_controls", "finite", "compositions"))) for k in base}
    ledgers = {
        "resident_lattice79": {k: r["79"]["backing_bytes"] for k, r in t["joint"].items()},
        "lattice79_with_full_value_rereads": {
            k: r["79"]["backing_bytes"] + r["79"]["value_reread_bytes"] for k, r in t["joint"].items()},
        "mixed_selective_lattice79": {k: r["backing_bytes"] for k, r in t["joint_mixed"].items()},
        "searched_original_page_codecs": {
            k: min(m["backing_bytes"] for m in r["methods"].values()) for k, r in t["page_search"].items()},
        "searched_guarded_e8": {k: r["methods"]["guarded"]["backing_bytes"] for k, r in t["neighborhood"].items()},
        "archived_full_key_policies_at_mixed_cost": {k: min(c[0] for c in r["policies"].values())
                                                   for k, r in costs.items()},
        "searched_page_codecs_at_mixed_cost": {
            k: min(m["backing_bytes"] for m in r["methods"].values()) - costs[k]["gains"][0]
            for k, r in global_pages.items()},
    }
    budgets = {}
    for budget in BUDGETS:
        misses = {k for k, row in base.items() if row[f"uncovered_{budget}"] == "1"}
        recovered = {name: {k for k in misses & bills.keys() if within(bills[k], costs[k], budget)}
                     for name, bills in ledgers.items()}
        direct = set().union(*(recovered[n] for n in (
            "resident_lattice79", "mixed_selective_lattice79", "searched_original_page_codecs", "searched_guarded_e8")))
        full_key_alternatives = set().union(*(recovered[n] for n in (
            "searched_original_page_codecs", "searched_guarded_e8", "archived_full_key_policies_at_mixed_cost",
            "searched_page_codecs_at_mixed_cost")))
        all_compact = direct | full_key_alternatives
        budgets[str(budget)] = {
            "baseline_covers": len(base) - len(misses), "baseline_misses": len(misses),
            "new_old_misses_by_candidate": {name: len(group) for name, group in recovered.items()},
            "direct_resident_union_covers": len(base) - len(misses - direct),
            "full_key_alternative_union_adds": len(full_key_alternatives),
            "union_with_exact_layout_repricing_covers": len(base) - len(misses - all_compact),
            "compact_misses_after_all_alternatives": [list(k) for k in sorted(misses - all_compact)],
        }
    return {"historical_bf16_bytes_per_token": 512,
            "scope": "retrospective per-group compact backing union, separate from a runtime policy",
            "budgets": budgets,
            "input_sha256": {k: sha256((artifacts / v).read_bytes()).hexdigest() for k, v in INPUTS.items()}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.artifacts), indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
