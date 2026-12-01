#!/usr/bin/env python3
"""Audit and summarize capped-bin staging on the frozen query panels."""

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
from statistics import median

from analyze_kv_lattice_frontier import identity, read_groups
from kv_bf16_rank_suffix import DIRECTORY_BYTES
from kv_progressive_key_plane import PLANE_BYTES
from replay_kv_capped_staging import ARTIFACTS, BIN_BYTES, KEY_WIDTHS, PLANE_QUOTAS, VARIANTS, fixed_rows
from replay_kv_channel_rank_suffix import ALIGNMENT, DESCRIPTOR_BYTES, RECORD


def rounded(n):
    return (n + ALIGNMENT - 1)//ALIGNMENT*ALIGNMENT


def quantile(x, q):
    x = sorted(x)
    return x[max(0, (len(x)*q + 99)//100 - 1)]


def combine(rows, budget):
    panels = {}
    for name in rows[0]["methods"]:
        m = [r["methods"][name] for r in rows]
        logical = [e["logical"]/r["dense_bytes"] for r, e in zip(rows, m, strict=True)]
        padded = [e["padded"]/r["dense_bytes"] for r, e in zip(rows, m, strict=True)]
        misses = [j for j, r in enumerate(rows) if r["uncovered_44"] == 1]
        policy, mixed = VARIANTS[name]
        panels[name] = {
            "groups": len(rows), "tag_stream": name.endswith("-tags"), "policy": {
                "key_packing": "mixed_rank" if mixed else "ordinary",
                "bin_bits": 7 if name in PLANE_QUOTAS else KEY_WIDTHS.get(name, 8),
                "budget": budget, "maximum_cached_key_records": policy.records,
                "mass_significand": policy.precision, "initial_eviction_order": policy.retention,
                "fraction_allowed_eighth_plane_prepromotions": PLANE_QUOTAS.get(name),
            },
            "covers_logical": {str(b): sum(100 * e["logical"] <= b * r["dense_bytes"]
                                          for r, e in zip(rows, m, strict=True)) for b in (44, 46, 48)},
            "covers_padded": {str(b): sum(100 * e["padded"] <= b * r["dense_bytes"]
                                         for r, e in zip(rows, m, strict=True)) for b in (44, 46, 48)},
            "original_44_percent_misses": len(misses),
            "original_44_percent_misses_recovered": {measure: sum(
                100*m[j][measure] <= 44*rows[j]["dense_bytes"] for j in misses
            ) for measure in ("logical", "padded")},
            "p95_logical": quantile(logical, 95), "p95_padded": quantile(padded, 95),
            "p50_padded": median(padded), "p99_padded": quantile(padded, 99),
            "p95_query_explicit_state_bytes": quantile([e["explicit_state_bytes"] for e in m], 95),
            "max_query_explicit_state_bytes": max(e["explicit_state_bytes"] for e in m),
            "p95_cache_write_bytes": quantile([e["cache_writes"] for e in m], 95),
            "cold_bin_records": sum(len(e["cold_records"]) for e in m),
            "queries_with_cold_bin_records": sum(bool(e["cold_records"]) for e in m),
            "minimum_cold_records_for_own_mask": sum(max(0, sum(map(len, e["batches"]))-policy.records) for e in m),
            "first_value_pass_certified": sum(e["certified_at_first_value_pass"] for e in m),
            "p95_value_records_reopened": quantile([e["reopened_value_records"] for e in m], 95),
            "p95_eighth_plane_reads": quantile([len(e.get("plane_ids", ())) for e in m], 95),
            "p95_eighth_plane_prefetches": quantile([len(e.get("prepass_plane_ids", ())) for e in m], 95),
            "fallback_counts": dict(Counter(e["completion"] for e in m if e["completion"])),
            "p50_query_cpu_seconds": median(e["query_cpu_seconds"] for e in m),
            "max_output_upper": max(max(e["certified"]) for e in m),
            "max_binary64_observed": max(max(e["observed"]) for e in m),
            "max_independent_directed": max((max(e["directed"]) for e in m if e["directed"]), default=None),
            "independent_directed_groups": sum(e["directed"] is not None for e in m),
        }
        if m[0].get("rank_meter") == "packed-offsets":
            payload_sizes = [e["suffix_offsets"][-1] for e in m if "suffix_offsets" in e]
            panels[name]["tight_suffix"] = {
                "meter": "packed-offsets",
                "rank_payload_open_bytes": sum(e["rank_bytes"] - PLANE_BYTES * len(e.get("plane_ids", ())) for e in m),
                "rank_payload_open_line_bytes": sum(e["padded_rank_bytes"] - PLANE_BYTES * len(e.get("plane_ids", ())) for e in m),
                "directory_read_line_bytes": sum((1 + bool(e["completion"])) * rounded(e.get("directory_bytes", 0)) for e in m),
                "p95_rank_payload_storage_bytes": quantile(payload_sizes, 95) if payload_sizes else None,
                "p95_rank_payload_storage_line_bytes": quantile([rounded(b) for b in payload_sizes], 95) if payload_sizes else None,
            }
    return panels


def audit_tight_suffix(m, pages, n):
    offsets = m["suffix_offsets"]
    complete = n // RECORD
    if (len(offsets) != complete + 1 or any(type(x) is not int for x in offsets)
            or offsets[0] != 0 or offsets[-1] >= 2**32
            or any(a > b for a, b in zip(offsets[:-1], offsets[1:], strict=True))
            or m["directory_bytes"] != len(offsets) * DIRECTORY_BYTES):
        raise ArithmeticError("invalid cumulative offsets or directory size for a tight suffix")
    lengths, lines = [], []
    for a, b in zip(offsets[:-1], offsets[1:], strict=True):
        lengths.append(b - a)
        lines.append(ALIGNMENT * len(range(a//ALIGNMENT, (b-1)//ALIGNMENT + 1)) if a < b else 0)
    plane_bytes = len(m.get("plane_ids", ())) * PLANE_BYTES
    if (m["rank_bytes"] != sum(lengths[b] for b in pages) + plane_bytes
            or m["padded_rank_bytes"] != sum(lines[b] for b in pages) + plane_bytes):
        raise ArithmeticError("suffix reads disagree with the physical offsets of the fetched records")
    completion = aligned_completion = 0
    if m["completion"]:
        extra = 0
        if "plane_ids" in m:
            raw_record = 256 * RECORD
            coded, remainder = divmod(DESCRIPTOR_BYTES + complete + 256*n - m["base_bytes"],
                                      raw_record - m["bin_tile_bytes"])
            if remainder or not 0 <= coded <= complete:
                raise ArithmeticError("invalid coded record count for full refinement-plane read")
            extra = coded * PLANE_BYTES
        completion = m["base_bytes"] + extra + m["directory_bytes"] + offsets[-1]
        aligned_completion = m["aligned_base_bytes"] + extra + rounded(m["directory_bytes"]) + sum(lines)
    if (m["completion_key_bytes"], m["completion_key_line_bytes"]) != (completion, aligned_completion):
        raise ArithmeticError("the completion reread disagrees with the physical suffix and directory")
    before = pages[:m["pivot_records"]]
    before_planes = set(before) | set(m["prepass_plane_ids"]) if "plane_ids" in m else ()
    pivot_rank = sum(lines[b] for b in before) + len(before_planes) * PLANE_BYTES
    return pivot_rank, completion, aligned_completion


def audit_rows(args, rows):
    if len(rows) != len({identity(r) for r in rows}):
        raise ValueError("duplicate results")
    jobs, audited = fixed_rows(args)
    if {identity(r) for r in rows} != jobs.keys():
        raise ValueError("result does not match the frozen group panel")
    old = read_groups(args.artifacts / "kv_lattice_target_groups_16k.csv.gz")
    union = defaultdict(dict)
    meters = {m.get("rank_meter", "independent-records") for r in rows for m in r["methods"].values()}
    if meters not in ({"packed-offsets"}, {"independent-records"}):
        raise ValueError("results mix incompatible suffix meters")
    for r in rows:
        n = int(r["position"])
        if r["dense_bytes"] != 512*n or len(r["source_layer_sha256"]) != 64:
            raise ValueError("invalid source or dense denominator")
        for name, m in r["methods"].items():
            threshold = r["dense_bytes"]*args.budget//100
            if len(m["certified"]) != 6 or not all(0 <= v <= .05 for v in m["certified"]):
                raise ArithmeticError("uncertified output recorded")
            if identity(r) in audited and m["directed"] is None:
                raise ValueError("a frozen audit group is missing")
            if m["directed"] is not None and any(d > u for d, u in zip(m["directed"], m["certified"], strict=True)):
                raise ArithmeticError("directed output exceeded certificate")
            # The prefix policy met its visible cap or pivoted even with zero refinements.
            if m["fast_possible_under_cap"] and not m["completion"] and m["padded_at_pivot"] > threshold:
                raise ArithmeticError("the budgeted pivot exceeds its stated cap")
            pages = [b for mask in m["batches"] for b in mask]
            if (len(pages) != len(set(pages)) or any(b < 0 or b >= n//RECORD for b in pages)
                    or not 0 <= m["pivot_records"] <= len(pages)):
                raise ArithmeticError("rank fetches visit an invalid block or read the same rank twice")
            if not set(m["cold_records"]) <= set(pages) or len(m["cold_records"]) != len(set(m["cold_records"])):
                raise ArithmeticError("bin misses do not correspond to opened rank records")
            if name in PLANE_QUOTAS:
                fine = m["plane_ids"]
                if len(fine) != len(set(fine)) or set(fine) != set(pages) | set(m["prepass_plane_ids"]):
                    raise ArithmeticError("fine plane fetches do not match the staged promotion plan")
            tile_bytes = m.get("bin_tile_bytes", BIN_BYTES)
            if m["cache_bytes"] > VARIANTS[name][0].records * tile_bytes:
                raise ArithmeticError("cache exceeded its intended cap")
            physical = m.get("rank_meter") == "packed-offsets"
            if physical and "base_bytes" not in m and (m["logical"], m["padded"], pages) != (16, ALIGNMENT, []):
                raise ArithmeticError("a packed reader can skip its streams only for a zero norm")
            if "base_bytes" in m and (physical or not m["completion"]):
                cold = tile_bytes * len(m["cold_records"])
                header = 2*n
                tag_bytes = (n+3)//4 if name.endswith("-tags") else 0
                completion_key = aligned_completion_key = 0
                if physical:
                    pivot_rank, completion_key, aligned_completion_key = audit_tight_suffix(m, pages, n)
                expected = (m["base_bytes"] + m["directory_bytes"] + m["rank_bytes"]
                            + header + tag_bytes + m["value_ranks"] + cold + 16 + completion_key)
                if expected != m["logical"]:
                    raise ArithmeticError("value, key, directory and cold-bin bytes do not sum to the bill")
                if "padded_value_ranks" in m:
                    after_pivot = pages[m["pivot_records"]:]
                    value_scans = 1
                    if m["completion"]:
                        value_scans += int(bool(m["padded_at_pivot"]))
                        repeated = m["reopened_value_ids"]
                        if repeated != after_pivot[:len(repeated)]:
                            raise ArithmeticError("value rereads are out of order after the pivot")
                        after_pivot = repeated
                    if name.endswith("-tags"):
                        payload = (614*n+7)//8
                        per_record = 614 * RECORD // 8
                        extra = sum(rounded((b + 1) * per_record) - (b * per_record // ALIGNMENT) * ALIGNMENT
                                    for b in after_pivot)
                    else:
                        payload = 77*n
                        per_record = 77 * RECORD
                        extra = len(after_pivot) * per_record
                    if m["padded_value_ranks"] != value_scans*rounded(payload)+extra:
                        raise ArithmeticError("value rank line counts disagree with actual pivot and repeat fetches")
                    if physical and (m["value_ranks"] != value_scans*payload + len(after_pivot)*per_record
                                     or m["reopened_value_records"] != len(after_pivot)):
                        raise ArithmeticError("logical value bytes disagree with the actual rereads")
                    expected_padded = (m["aligned_base_bytes"] + rounded(m["directory_bytes"])
                            + m["padded_rank_bytes"] + rounded(header) + rounded(tag_bytes)
                            + m["padded_value_ranks"] + cold + 128 + aligned_completion_key)
                    if expected_padded != m["padded"]:
                        raise ArithmeticError("128-byte read ledger does not sum")
                    if physical:
                        pivot_cold = tile_bytes * len(set(pages[:m["pivot_records"]]) & set(m["cold_records"]))
                        initial = (m["aligned_base_bytes"] + rounded(m["directory_bytes"]) + rounded(header)
                                   + rounded(tag_bytes) + rounded(payload) + ALIGNMENT)
                        if m["fast_possible_under_cap"] != (initial <= threshold):
                            raise ArithmeticError("initial value and key scans disagree with the stated cap")
                        if m["padded_at_pivot"] and m["padded_at_pivot"] != initial + pivot_rank + pivot_cold:
                            raise ArithmeticError("the pivot did not use tight suffix line charges")
            key = identity(r)
            if key in old:
                for budget in (44, 46, 48):
                    if old[key][f"uncovered_{budget}"] == "1":
                        entry = union[name].setdefault(str(budget), {"old_misses_in_panel": 0, "logical": 0, "padded": 0})
                        entry["old_misses_in_panel"] += 1
                        entry["logical"] += int(100*m["logical"] <= budget*r["dense_bytes"])
                        entry["padded"] += int(100*m["padded"] <= budget*r["dense_bytes"])
    return union


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--scope", choices=("calibration", "frontier", "misses46", "heldout", "ladder", "unresolved44"), required=True)
    parser.add_argument("--context", type=int, choices=(8192, 16384, 32768), help="select one context in the ladder")
    parser.add_argument("--budget", type=int, choices=(44, 46, 48), default=44)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--audit-per-prompt", type=int, default=1)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    args = parser.parse_args()
    with gzip.open(args.input, "rt") as file:
        rows = list(map(json.loads, file))
    old_hits = audit_rows(args, rows)
    panels = defaultdict(list)
    for r in rows:
        panels[f"{r['context']}/{r['workload']}"].append(r)
    info = {
        "scope": args.scope, "budget": args.budget, "groups": len(rows), "old_misses": old_hits,
        "selected_context": args.context,
        "input_sha256": sha256(args.input.read_bytes()).hexdigest(),
        "pooled": combine(rows, args.budget),
        "panels": {name: combine(items, args.budget) for name, items in sorted(panels.items())},
    }
    if next(iter(rows[0]["methods"].values())).get("rank_meter") == "packed-offsets":
        cohorts = defaultdict(list)
        for row in rows:
            cohorts[row["cohort"]].append(row)
        info["cohorts"] = {name: combine(items, args.budget) for name, items in sorted(cohorts.items())}
    args.output.write_text(json.dumps(info, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
