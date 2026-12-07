#!/usr/bin/env python3
"""Audit the deterministic line ledger and aggregate matched development calls."""
import argparse
import gzip
import json
import math
from pathlib import Path


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def nearest_rank(xs, fraction):
    return sorted(xs)[math.ceil(len(xs) * fraction) - 1]


def actual_pages(group):
    mask = bytes.fromhex(group["opened_page_mask"])
    return [x for x in range(group["all_pages"]) if mask[x//8] & (1 << (x%8))]


def audit(report):
    for history in report["histories"]:
        for call in history["calls"]:
            control = call["methods"]["full"]
            assert control["layer_bytes"] <= call["published_full_bytes"]
            for name, arm in call["methods"].items():
                bill_total = value_total = key_total = 0
                for i, group in enumerate(arm["groups"]):
                    components = group["components"]
                    facts = history["keys_by_group"][i]
                    assert components["header"] == 128
                    assert components["ids"] == history["id_stream_bytes"]
                    for shared in ("header", "ids", "exact_tail", "value_norms"):
                        assert components[shared] == control["groups"][i]["components"][shared]
                    assert components["exact_tail"] == 512 * (call["n"] - history["pool"])
                    assert components["value_norms"] == facts["norms_bytes"]
                    assert all(0 <= observed <= bound + 1e-13
                               for observed, bound in zip(group["observed"], group["bound"]))
                    assert all(0 <= bound <= .05 for bound in group["bound"])
                    assert components["values"] == group["read_value_bytes"]
                    if name == "full":
                        keys = components["keys"]
                        assert keys == min(facts["published_keys"], *facts["control_layout_keys"].values())
                    else:
                        layout = facts["staged"][name.split("-budget")[0]]
                        assert layout["coarse_bytes"] == components["coarse_keys"]
                        pages = actual_pages(group)
                        assert len(pages) == group["opened_pages"]
                        residual = sum(min(layout["page_bytes"], layout["complete_residual_bytes"]
                                           - page * layout["page_bytes"]) for page in pages)
                        assert residual == components["residual_keys"]
                        keys = components["coarse_keys"] + residual
                        assert group["oracle_headroom_before_low_bit_reads"] == (
                            facts["full_comparator_keys"] - components["coarse_keys"])
                        assert group["oracle_headroom_at_this_key_price"] == facts["full_comparator_keys"] - keys
                        pclass = layout["page_classes"]
                        opened = sum(min(pclass, facts["classes"] - page*pclass) for page in pages)
                        assert group["unopened_classes"] == facts["classes"] - opened
                        assert 0 <= group["unopened_repeating_classes"] <= group["unopened_classes"]
                    bill_total += sum(components.values())
                    value_total += components["values"]
                    key_total += keys
                assert (bill_total - 128 - history["id_stream_bytes"], value_total, key_total) == (
                    arm["layer_bytes"], arm["value_bytes"], arm["key_bytes"])


def aggregate(histories, method):
    deltas = []
    per_hist = {}
    full_rates, cand_rates, paired_rates = [], [], []
    lower_key_oracle, key_savings, value_excess = [], [], []
    partial_reads = {i: {"opened": [], "unopened": [], "repeat": [], "prepaid": [], "residual": []}
                     for i in range(2)}
    bound = observed = 0.
    for h in histories:
        parts = {p: [] for p in ("delta", "key", "value", "oracle")}
        for call in h["calls"]:
            full, candidate = call["methods"]["full"], call["methods"][method]
            dense = call["dense_bytes"]
            d = candidate["layer_bytes"] - full["layer_bytes"]
            k = full["key_bytes"] - candidate["key_bytes"]
            v = candidate["value_bytes"] - full["value_bytes"]
            assert d == v-k
            parts["delta"].append(d)
            parts["key"].append(k)
            parts["value"].append(v)
            full_rates.append(100 * full["layer_bytes"] / dense)
            cand_rates.append(100 * candidate["layer_bytes"] / dense)
            paired_rates.append(100 * d / dense)
            deltas.append(d)
            key_savings.append(k)
            value_excess.append(v)
            oracle = sum(group["oracle_headroom_before_low_bit_reads"] for group in candidate["groups"])
            lower_key_oracle.append(oracle)
            parts["oracle"].append(oracle)
            for g, entry in enumerate(candidate["groups"]):
                partial_reads[g]["opened"].append(entry["opened_pages"] / entry["all_pages"])
                partial_reads[g]["unopened"].append(entry["unopened_classes"])
                partial_reads[g]["repeat"].append(entry["unopened_repeating_classes"])
                partial_reads[g]["prepaid"].append(entry["components"]["coarse_keys"])
                partial_reads[g]["residual"].append(entry["components"]["residual_keys"])
                bound = max(bound, *entry["bound"])
                observed = max(observed, *entry["observed"])
        stage_code = method.split("-budget")[0]
        stage_publication = sum(
            (facts["staged"][stage_code]["coarse_bytes"] +
             facts["staged"][stage_code]["complete_residual_bytes"] - facts["full_comparator_keys"])
            for facts in h["keys_by_group"])
        per_hist[h["id"]] = {
            "wins": sum(x<0 for x in parts["delta"]),
            "ties": sum(x==0 for x in parts["delta"]),
            "calls": len(parts["delta"]),
            "paired_mean_bytes": sum(parts["delta"])/len(parts["delta"]),
            "paired_best_bytes": min(parts["delta"]),
            "paired_worst_bytes": max(parts["delta"]),
            "paired_p95_bytes": nearest_rank(parts["delta"], .95),
            "key_savings_median": nearest_rank(parts["key"], .5),
            "extra_value_median": nearest_rank(parts["value"], .5),
            "free_exact_mass_before_refinement_median_savings": nearest_rank(parts["oracle"], .5),
            "incremental_key_publication_bytes": stage_publication,
            "sum_call_deltas_plus_one_publication_bytes": sum(parts["delta"])+stage_publication,
        }
    return {
        "wins": sum(x<0 for x in deltas),
        "ties": sum(x==0 for x in deltas),
        "calls": len(deltas),
        "full_p95_dense_pct": nearest_rank(full_rates, .95),
        "candidate_p95_dense_pct": nearest_rank(cand_rates, .95),
        "paired_p95_dense_pp": nearest_rank(paired_rates, .95),
        "paired_median_dense_pp": nearest_rank(paired_rates, .5),
        "paired_mean_bytes": sum(deltas)/len(deltas),
        "key_savings_median_bytes": nearest_rank(key_savings, .5),
        "extra_value_median_bytes": nearest_rank(value_excess, .5),
        "free_exact_mass_before_refinement_median_savings": nearest_rank(lower_key_oracle, .5),
        "maximum_certified_error": bound,
        "maximum_observed_error": observed,
        "by_group": {g: {n: dict(min=min(a), median=nearest_rank(a,.5), max=max(a))
                        for n,a in reads.items()} for g,reads in partial_reads.items()},
        "by_history": per_hist,
    }


def main(args):
    report = load(args.input)
    audit(report)
    methods = args.method or [name for name in report["histories"][0]["calls"][0]["methods"] if name!="full"]
    parts = {"all": report["histories"]}
    for name in ("pg19", "ruler"):
        relevant = [h for h in report["histories"] if h["workload"]==name]
        if relevant:
            parts[name] = relevant
    result = {n: {k:aggregate(h, n) for k,h in parts.items()} for n in methods}
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    for name, ms in result.items():
        print(name)
        for workload, m in ms.items():
            print(" ",workload, f'{m["wins"]}/{m["calls"]}', f'({m["ties"]} ties)',
                "p95 pp",round(m["paired_p95_dense_pp"],4), "mean B", round(m["paired_mean_bytes"]),
                "K saved",m["key_savings_median_bytes"],"V extra",m["extra_value_median_bytes"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--method", nargs="+")
    main(p.parse_args())
