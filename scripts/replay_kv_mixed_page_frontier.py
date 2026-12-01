#!/usr/bin/env python3
"""Extend certified page selection to the exact mixed-radix key cost frontier."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path

import numpy as np

from analyze_kv_lattice_frontier import BUDGETS, INPUTS, identity, read_groups
from analyze_kv_mixed_rank_coverage import price, within
from kv_e8_short import ShortCodec
from kv_trace_provenance import cohort_manifest
from probe_kv_page_value_streaming import read_choices
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_e8_neighborhood import read_trace
from replay_kv_page_value_residuals import PAGE, seal
from replay_kv_shared_page_search import PAGE_SAVING, group_row


ARTIFACTS = Path(__file__).resolve().parents[1] / "artifacts"
COST = ("backing_bytes", "aligned_backing_bytes")


def select(artifacts):
    names = ("kv_decoder_mixed_rank_suffix_groups_16k.jsonl.gz", "kv_lattice_target_groups_16k.csv.gz",
             INPUTS["pages"], INPUTS["finite"], INPUTS["compositions"])
    tables = [read_groups(artifacts / name) for name in names]
    earlier = read_groups(artifacts / "kv_decoder_page_search_groups_16k.jsonl.gz")
    if len(tables[0]) != 7168 or any(t.keys() != tables[0].keys() for t in tables[1:]) or len(earlier) != 44:
        raise ValueError("missing matched 16K key costs or page controls")
    prices = {k: price(k, *(t[k] for t in tables)) for k in tables[0]}
    jobs = defaultdict(dict)
    for k, row in prices.items():
        allowances = {}
        if k in earlier:
            continue
        for budget in BUDGETS:
            if row["base"][f"uncovered_{budget}"] != "1":
                continue
            for i, layout in enumerate(("compact", "padded")):
                floor = row["page_floors"][i]
                if within(floor, row, budget) and not any(within(c[i], row, budget) for c in row["policies"].values()):
                    allowances[f"{budget}/{layout}"] = (budget * row["dense"] // 100 - floor) // PAGE_SAVING
        if allowances:
            jobs[k[:4] + k[5:]][k] = (allowances, tables[2][k])
    hashes = {name: sha256((artifacts / name).read_bytes()).hexdigest()
              for name in (*names, "kv_decoder_page_search_groups_16k.jsonl.gz")}
    return jobs, prices, earlier, hashes


def replay(task):
    stream, jobs, roots, artifacts, library = task
    cohort, workload, prompt, layer, group = stream
    manifest = cohort_manifest(artifacts, cohort)
    meta = manifest[prompt]
    if meta["split"] != "evaluation" or meta["workload"] != workload:
        raise ValueError("the replay target does not match the pinned split")
    (v, positions, q, k), source = read_trace(roots[cohort], meta, int(layer), manifest, attention=True)
    maximum = max(int(key[4]) for key in jobs)
    g = int(group)
    codec = ShortCodec(library.resolve())
    choices = read_choices(artifacts / "kv_decoder_e8_short_calibration_16k.json")
    words = np.ascontiguousarray(k[:maximum + 1, g])
    values = np.ascontiguousarray(v[:maximum + 1, g])
    sealed = expand_bf16(values[:maximum // PAGE * PAGE])
    prepared = {}
    for name, choice in choices.items():
        packed = codec.encode(sealed, choice)
        prepared[name] = (packed, choice, seal(sealed, codec.decode(packed, choice)))
    out = []
    for key, policy in jobs.items():
        slot = positions.tolist().index(int(key[4]))
        query = expand_bf16(q[slot, 6*g:6*(g+1)])
        row = group_row(key, policy, query, words, values, prepared, codec, True)
        row["source_layer_sha256"] = source
        out.append(row)
    return out


def summarize(new, earlier, prices):
    actual = {**earlier, **new}
    summary = {}
    for budget in BUDGETS:
        old = {k for k, r in prices.items() if r["base"][f"uncovered_{budget}"] == "1"}
        summary[str(budget)] = {}
        for i, layout in enumerate(("compact", "padded")):
            by_archived = {k for k in old
                           if any(within(c[i], prices[k], budget) for c in prices[k]["policies"].values())}
            by_search = {k for k in old & actual.keys() if any(
                within(m[COST[i]], prices[k], budget) for m in actual[k]["methods"].values())}
            paired = {k for k in old & actual.keys() if any(
                within(m[COST[i]] - prices[k]["gains"][i], prices[k], budget)
                for m in actual[k]["methods"].values())}
            union = by_archived | by_search
            additional = paired - union
            uncertain = old - union - paired
            both_proved = sum(all(m["optimal"] for m in row["methods"].values()) for row in new.values())
            if any(within(prices[k]["page_floors"][i], prices[k], budget) and k not in actual for k in uncertain):
                raise ArithmeticError("a relevant mixed-key frontier remains unsearched")
            summary[str(budget)][layout] = {
                "original_logical_misses": len(old), "archived_policies_with_mixed_keys": len(by_archived),
                "ordinary_keys_searched_pages": len(by_search), "paired_policy_additions": len(additional),
                "paired_additions_from_new_search": len(additional & new.keys()),
                "retrospective_union_recoveries": len(union | paired), "new_both_optimal_groups": both_proved,
                "paired_addition_ids": [list(k) for k in sorted(additional)],
            }
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("follow_up", type=Path)
    parser.add_argument("library", type=Path)
    parser.add_argument("ledger", type=Path)
    parser.add_argument("summary", type=Path)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    jobs, prices, earlier, hashes = select(args.artifacts)
    roots = {"original": args.original, "follow-up": args.follow_up}
    tasks = [(key, rows, roots, args.artifacts, args.library) for key, rows in sorted(jobs.items())]
    new = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for results in pool.map(replay, tasks):
            new.update((identity(r), r) for r in results)
            print(f"{len(new)} new mixed-floor candidate groups replayed", flush=True)
    if new.keys() != {key for rows in jobs.values() for key in rows}:
        raise ArithmeticError("mixed-floor replay failed to complete its fixed panel")
    with args.ledger.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as zipped:
        with io.TextIOWrapper(zipped, encoding="utf-8", newline="") as out:
            for _, row in sorted(new.items()):
                out.write(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")
    summary = {"replayed_groups": len(new), "replayed_streams": len(tasks), "source_sha256": hashes,
               "ledger_sha256": sha256(args.ledger.read_bytes()).hexdigest(),
               "budget_percent": summarize(new, earlier, prices)}
    args.summary.write_text(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
