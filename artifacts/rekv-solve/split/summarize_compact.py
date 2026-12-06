"""Compare frozen compact split policies with matched fixed orders and dense."""
import argparse
import gzip
import json
from math import ceil
from pathlib import Path


def read_rows(path):
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as stream:
            return [json.loads(line) for line in stream]
    return [json.loads(line) for line in path.read_text().splitlines()]


def p95(values):
    ranked = sorted(values)
    return ranked[ceil(.95 * len(ranked)) - 1]


def workload(row):
    return row["id"][0].split("-")[0]


def dense_cost(row):
    return min(row["packed_fixed"], row["packed_first"]) + 2048


def policy_cost(row, name, waive=False):
    result = row["pol"][name]
    return result["charged"] - (result["recost"] if waive else 0)


def pairs(primary, outcome):
    return {
        "bytes_saved": sum(outcome) - sum(primary),
        "wins": sum(a < b for a, b in zip(primary, outcome)),
        "ties": sum(a == b for a, b in zip(primary, outcome)),
        "losses": sum(a > b for a, b in zip(primary, outcome)),
    }


def compare(rows, plan, fixed, waiver):
    adaptive = plan["adaptive_primary"]
    primary = [policy_cost(r, adaptive) for r in rows]
    gated = [policy_cost(r, plan["layer_gated_secondary"][str(r["id"][1])]) for r in rows]
    dense = [dense_cost(r) for r in rows]

    def baseline_costs(name):
        return [policy_cost(r, name, waiver) for r in rows]

    costs = {name: baseline_costs(name) for name in fixed}
    best = min(costs, key=lambda name: (sum(costs[name]), name))
    strongest = costs[best]
    envelope = list(map(min, zip(*costs.values())))
    named = costs[plan["named_global_forecast"]]
    matched = costs[plan["matched_forecast"]]

    def ratios(amounts):
        return p95(a / b for a, b in zip(amounts, dense))

    by_prompt = {}
    for i, row in enumerate(rows):
        name = row["id"][0]
        by_prompt[name] = by_prompt.get(name, 0) + strongest[i] - primary[i]
    return {
        "groups": len(rows), "packed_dense_bytes": sum(dense), "adaptive_bytes": sum(primary),
        "gated_bytes": sum(gated), "strongest_fixed": best, "strongest_fixed_bytes": sum(strongest),
        "adaptive_p95_ratio_to_packed_dense": ratios(primary),
        "fixed_p95_ratio_to_packed_dense": ratios(strongest),
        "gated_p95_ratio_to_packed_dense": ratios(gated),
        "dense": pairs(primary, dense), "matched": pairs(primary, matched),
        "named": pairs(primary, named), "best_single_fixed": pairs(primary, strongest),
        "per_query_fixed_envelope": pairs(primary, envelope),
        "gated_best_fixed": pairs(gated, strongest),
        "per_prompt_saving_vs_best_single_fixed": by_prompt,
        "max_bound": max(r["pol"][adaptive]["bound"] for r in rows),
        "dense_fallbacks": sum(r["pol"][adaptive]["checked_dense_fallback"] for r in rows),
        "wide_checkpoints": sum(r["pol"][adaptive]["wide_checkpoints"] for r in rows),
        "changed_action_sets_vs_matched": sum(
            r["pol"][adaptive].get("ids") != r["pol"][plan["matched_forecast"]].get("ids")
            for r in rows),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipts", type=Path)
    parser.add_argument("--choices", type=Path, default=Path(__file__).with_name("compact-final-freeze.json"))
    args = parser.parse_args()
    rows = read_rows(args.receipts)
    plan = json.loads(args.choices.read_text())
    fixed = [p for p in plan["methods"] if p.startswith(("lpv", "lps", "lpw")) and not p.endswith(":16")]
    assert len({tuple(r["id"]) for r in rows}) == len(rows)
    assert all(set(plan["methods"]) <= set(r["pol"]) for r in rows)
    assert all(m["bound"] <= .05 for row in rows for m in row["pol"].values())
    panels = {"all": rows}
    for w in ("pg19", "ruler"):
        panels[w] = [r for r in rows if workload(r) == w]
        for layer in (0, 27):
            panels[f"{w}-layer{layer}"] = [r for r in panels[w] if r["id"][1] == layer]
    summary = {}
    for name, group in panels.items():
        summary[name] = {label: compare(group, plan, fixed, waive)
                         for label, waive in (("full_charge", False), ("waive_fixed_planning", True))}
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
