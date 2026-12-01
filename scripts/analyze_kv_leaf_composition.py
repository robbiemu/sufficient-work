#!/usr/bin/env python3
"""Join certified replay bills on full query identities and count measured overlaps."""

import argparse
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path


ARTIFACTS = Path(__file__).resolve().parents[1] / "artifacts"
IDENTITY = ("cohort", "workload", "prompt", "layer", "position", "group")


def identity(g):
    return tuple(str(g[k]) for k in IDENTITY)


def read(path, source):
    if path.suffix == ".json":
        sequential = json.loads(path.read_text())["groups"]
    else:
        with gzip.open(path, "rt", encoding="utf-8") as file:
            sequential = list(csv.DictReader(file) if path.name.endswith(".csv.gz") else map(json.loads, file))
    rows = {}
    for row in sequential:
        k = identity(row)
        if k in rows:
            raise ValueError(f"duplicate identity in {source}: {k}")
        rows[k] = row
    return rows


def bill(group, method, field):
    if method is None:
        return int(group[field])
    row = group["methods"].get(method)
    if row is None or field is None:
        return None
    if isinstance(field, tuple):
        return sum(int(row[x]) for x in field)
    return int(row[field])


def quantify(keys, measured, dense, limit):
    valid = keys & measured.keys()
    hits = {k for k in valid if 100*measured[k] <= limit*dense[k]}
    if not valid:
        return {"tested": 0, "hits": 0, "p50_percent_dense": None, "p95_percent_dense": None}, hits
    ratio = sorted(measured[k]*100/dense[k] for k in valid)
    result = {"tested": len(valid), "hits": len(hits),
              "p50_percent_dense": ratio[(len(ratio)*50-1)//100],
              "p95_percent_dense": ratio[(len(ratio)*95-1)//100]}
    return result, hits


def measure_panel(keys, measured, dense, threshold):
    stats, hits, pairwise = {}, {}, {}
    covered = set()
    for name, after in measured.items():
        stat, fit = quantify(keys, after, dense, threshold)
        if not stat["tested"]:
            continue
        stats[name] = stat
        hits[name] = fit
        covered.update(fit)
    for a, b in combinations(stats, 2):
        both = keys & measured[a].keys() & measured[b].keys()
        if both:
            pairwise[f"{a} + {b}"] = {
                "paired": len(both), "hit_by_both": len(hits[a] & hits[b]),
                "only_first": len((hits[a] - hits[b]) & both),
                "only_second": len((hits[b] - hits[a]) & both),
            }
    return {"panel_size": len(keys), "percent_threshold": threshold, "policies": stats,
            "pairwise": pairwise, "covered_by_any_tested_policy": len(covered),
            "uncovered_identities": sorted(keys-covered)}, hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--residual", help="published compressed-mean residual replay ledger basename")
    parser.add_argument("--arena", help="published split-arena redecision ledger basename")
    parser.add_argument("--spectral", help="published spectral key-uncertainty ledger basename")
    args = parser.parse_args()
    names = {
        "archive": "kv_lattice_target_groups_16k.csv.gz",
        "guarded": "kv_decoder_guarded_e8_groups_16k.jsonl.gz",
        "boxed": "kv_decoder_boxed_value_pages_groups_16k.jsonl.gz",
        "boxed_state": "kv_decoder_compact_boxed_state_groups_16k.jsonl.gz",
        "boxed_middle": "kv_decoder_compact_boxed_state_middle_groups_16k.jsonl.gz",
        "capped": "kv_decoder_capped_staging_heldout_groups_16k.jsonl.gz",
        "old46": "kv_decoder_capped_staging_old46_groups_16k.jsonl.gz",
        "precision": "kv_decoder_capped_staging_precision_groups_16k.jsonl.gz",
        "progressive": "kv_decoder_capped_staging_progressive_groups_16k.jsonl.gz",
        "residue": "kv_decoder_residue_capped_groups_16k.jsonl.gz",
        "integrated": "kv_decoder_integrated_capped_groups_16k.jsonl.gz",
        "ternary": "kv_decoder_three_value_pages_groups_16k.jsonl.gz",
    }
    if args.residual:
        names["residual"] = args.residual
    if args.arena:
        names["arena"] = args.arena
    if args.spectral:
        names["spectral"] = args.spectral
    ledgers = {k: read(args.artifacts / v, k) for k, v in names.items()}
    old = ledgers["archive"]
    if len(old) != 7168 or any(ledgers[key].keys() != old.keys() for key in ("guarded", "capped")):
        raise ValueError("expected the complete paired 7,168-group census")
    dense = {k: int(g["dense_bytes"]) for k, g in old.items()}
    for source, ledger in ledgers.items():
        if not ledger.keys() <= dense.keys() or any(int(g["dense_bytes"]) != dense[k] for k, g in ledger.items()):
            raise ValueError(f"source {source} differs from the archived query or dense byte definition")

    modes = {
        "archive baseline": ("archive", None, "best_archived_backing", None),
        "calibrated tagged 79 + grouped keys": ("guarded", "rank4_calibrated", "mixed_backing_bytes",
                                               "mixed_aligned_backing_bytes"),
        "guarded 66/79 + grouped keys": ("guarded", "refit_page_calibrated", "mixed_backing_bytes",
                                       "mixed_aligned_backing_bytes"),
        "capped 64 + split tags": ("capped", "mixed64-f16-tags", "logical", "padded"),
        "resident + grouped keys": ("capped", "mixed-full-f32", "logical", "padded"),
        "capped 64 + split tags at 46% plan": ("old46", "mixed64-f16-tags", "logical", "padded"),
        "capped 64 + split tags with tagged direct wire": ("residue", "direct/mixed64-f16-tags", "logical", "padded"),
        "capped 64 + integrated scale/tag wire": ("integrated", "integrated/mixed64-f16-tags", "logical", "padded"),
        "resident + integrated scale/tag wire": ("integrated", "integrated/mixed-full-f32-tags", "logical", "padded"),
        "resident + split tags on hard groups": ("precision", "mixed-full-f32-tags", "logical", "padded"),
        "resident + uniform seven-bit prefix": ("precision", "mixed-full-f32-key7-tags", "logical", "padded"),
        "capped 64 + uniform seven-bit prefix": ("precision", "mixed64-f16-key7-tags", "logical", "padded"),
        "progressive 7-plus-plane at 67% quota": ("progressive", "mixed-full-f32-plane67-tags", "logical", "padded"),
        "page bound + all values": ("boxed", "decoded_box", "backing_bytes", None),
        "joint interleaved page upgrades": ("boxed", "free_joint", "backing_bytes", None),
        "joint split allowance": ("boxed", "split_joint", "backing_bytes", None),
        "joint interleaved + cold value rereads": ("boxed", "free_joint",
                                                 ("backing_bytes", "packed_value_reread_bytes"), None),
        "streamed joint with retained tiles": ("boxed_state", "f16_full", "backing_bytes", "aligned_backing_bytes"),
        "streamed joint with 128 bins and one projected V tile": ("boxed_state", "f16_128_bins_project45",
                                                                 "backing_bytes", "aligned_backing_bytes"),
        "streamed joint with 64 bins and 64 released V tiles": ("boxed_middle", "f16_64_bins_64_values_release",
                                                                "backing_bytes", "aligned_backing_bytes"),
        "global three-tier mask": ("ternary", "global_lp_mask", "backing_bytes", "aligned_bytes"),
        "chronological four-slot three-tier": ("ternary", "tail_window4", "backing_bytes", "aligned_bytes"),
    }
    if args.residual:
        modes["compact mean + finer upgrades"] = ("residual", "compact_fine_joint", "backing_bytes", None)
        modes["ordinary mean + finer upgrades"] = ("residual", "fine_joint", "backing_bytes", None)
    if args.arena:
        modes["capped 64 + separated header and body arenas"] = ("arena", "arena/mixed64-f16-tags", "logical", "padded")
        modes["resident + separated header and body arenas"] = ("arena", "arena/mixed-full-f32-tags", "logical", "padded")
    if args.spectral:
        modes["spectral key uncertainty + compact means"] = (
            "spectral", "spectral_compact_fine_joint", "backing_bytes", None)
    books = {"logical": {}, "aligned": {}}
    for name, (source, mode, logical, aligned) in modes.items():
        for layout, field in (("logical", logical), ("aligned", aligned)):
            if field is None:
                continue
            books[layout][name] = {k: b for k, row in ledgers[source].items()
                                   if (b := bill(row, mode, field)) is not None}
    previous_path = args.artifacts / "kv_lattice_followup_union_16k.json"
    previous = json.loads(previous_path.read_text())["budgets"]
    hard = {tuple(row) for row in previous["44"]["compact_misses_after_all_alternatives"]}
    if len(hard) != 106 or not hard <= old.keys() or not hard <= ledgers["boxed"].keys():
        raise ValueError("expected complete verification of the 106 previously unresolved identities")
    panels = {
        "census_44": (set(old), 44),
        "old_union_44_remaining": (hard, 44),
        "original_46_misses": ({k for k, v in old.items() if v["uncovered_46"] == "1"}, 46),
        "original_48_misses": ({k for k, v in old.items() if v["uncovered_48"] == "1"}, 48),
    }
    if tuple(len(p[0]) for p in panels.values()) != (7168, 106, 473, 35):
        raise ValueError("frontier size changed")
    res = {layout: {} for layout in books}
    for layout, variants in books.items():
        for panel, (keep, threshold) in panels.items():
            info, hits = measure_panel(keep, variants, dense, threshold)
            if panel == "old_union_44_remaining":
                by_stratum = defaultdict(int)
                for k in keep:
                    by_stratum["/".join(k[:2])] += 1
                info["panel_by_cohort_workload"] = dict(by_stratum)
                if layout == "logical":
                    uncovered = set(map(tuple, info["uncovered_identities"]))
                    orphan_covers = {k for v in hits.values() for k in v}
                    if keep - uncovered != orphan_covers:
                        raise ArithmeticError("inconsistent exact join")
                    info["archive_plus_new_retrospective_count"] = int(
                        previous["44"]["union_with_exact_layout_repricing_covers"]) + len(orphan_covers)
                    info["policies_that_hit_by_identity"] = [
                        {"identity": k, "hit": sorted(name for name, covered in hits.items() if k in covered)}
                        for k in sorted(keep)
                    ]
            # The census contains mostly solved identities and partial new panels.
            # Only the pinned residual above warrants serializing per-identity lists.
            if panel != "old_union_44_remaining":
                info.pop("uncovered_identities")
            res[layout][panel] = info
    args.output.write_text(json.dumps({
        "scope": "retrospective union of measured certified backing bills; presence and paired denominators are explicit",
        "input_sha256": {name: sha256((args.artifacts / name).read_bytes()).hexdigest()
                         for name in (*names.values(), previous_path.name)},
        "panels": res,
    }, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
