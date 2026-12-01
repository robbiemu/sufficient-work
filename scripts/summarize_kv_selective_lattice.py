#!/usr/bin/env python3
"""Audit the matched selective-key ledgers, price cache assumptions, and publish the replay."""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
from io import TextIOWrapper
import json
from math import isfinite
from pathlib import Path

import numpy as np

from kv_cert_intervals import down
from kv_trace_provenance import cohort_manifest
from replay_kv_refined_key_scan import TARGET
from replay_kv_selective_lattice import (
    ARTIFACTS, BUDGETS, NORM_BYTES, STEPS, STREAM, digest, identity, panels, source_rows, stream_name,
)
from summarize_kv_certificate_rows import percentile


def describe(v):
    a = np.asarray(v)
    return {"min": float(np.min(a)), "p50": float(np.median(a)), "p95": percentile(a, .95),
            "max": float(np.max(a))} if len(a) else {}


def cost(entry, model):
    if model == "resident":
        return entry["backing_bytes"]
    if model == "aligned":
        return entry["aligned_backing_bytes"]
    if model == "bin_rereads":
        return entry["backing_bytes"] + entry["bin_reread_bytes"]
    total = entry["backing_bytes"] + entry["value_reread_bytes"]
    if model == "packed_value_rereads":
        return total
    if model == "packed_value_bin_and_key_rereads":
        return total + entry["bin_reread_bytes"] + entry["exact_key_spill_bytes"]
    raise ValueError(model)


MODELS = ("resident", "aligned", "bin_rereads", "packed_value_rereads", "packed_value_bin_and_key_rereads")


def check_row(row, fixed, base_stored):
    if any(row[k] != v for k, v in fixed.items()) or row["dense_bytes"] != 512 * row["position"]:
        raise ValueError(f"an identity, target flag or fixed-decision control changed at {identity(row)}")
    base, stored = base_stored
    for width in STEPS:
        e = row[str(width)]
        heads = e["certified_per_head"]
        if (len(heads) != 6 or any(not 0. <= h <= TARGET for h in heads)
                or not 0. <= e["numeric_upper_max"] <= down(.005)
                or len(e["decoded_output_sha256"]) != 64):
            raise ValueError(f"uncertified output for {identity(row)} at width {width}")
        err = e["binary64_dense_error_per_head"]
        direct = e.get("directed_dense_error_per_head")
        if (len(err) != 6 or any(not isfinite(h) or h < 0. for h in err)
                or (direct is None and any(h > cap + 1.e-12 for h, cap in zip(err, heads, strict=True)))
                or (direct is not None and (len(direct) != 6
                    or any(not 0. <= h <= cap for h, cap in zip(direct, heads, strict=True))))):
            raise ValueError("dense numerical checks disagree with the certificate")
        extra = e["precision_completion_key_bytes"]
        scans = e["refinement_batches"] + int(e["exact_integer_retry"]) + int(extra > 0)
        if (e["norm_bytes"] != NORM_BYTES or e["value_bytes"] != row["position"] * width
                or e["refined_keys"] % 128 or not 0 <= e["refined_keys"] <= row["position"]
                or extra not in (0, stored)
                or e["key_bytes"] != base + e["rank_payload_read"] + e["rank_directory_read"] + extra
                or e["backing_bytes"] != e["key_bytes"] + e["value_bytes"] + NORM_BYTES
                or e["bin_reread_bytes"] != 132 * e["refined_keys"]
                or e["exact_key_spill_bytes"] != int(e["exact_integer_retry"]) * stored
                or e["value_reread_bytes"] != scans * e["value_bytes"]
                or e["aligned_backing_bytes"] % 128 or e["aligned_backing_bytes"] < e["backing_bytes"]):
            raise ValueError(f"inconsistent read charges at {identity(row)} width {width}")


def archive_keys(artifacts):
    base_stored = {}
    for cohort, suffix in (("original", ""), ("follow-up", "_follow_up")):
        with gzip.open(artifacts / f"kv_decoder_channel_rank_suffix_groups_16k{suffix}.jsonl.gz", "rt") as f:
            for r in map(json.loads, f):
                e = r["methods"]["8"]
                base = e["key_bytes"] - e["rank_directory_read"] - e["rank_payload_read"]
                base_stored[identity(dict(r, cohort=cohort))] = (base, e["stored_key_bytes"])
    return base_stored


def collect(args):
    expected = source_rows(args.artifacts)
    streams, pilots = panels(expected)
    fixed = {identity(r): r for r in expected}
    archived = archive_keys(args.artifacts)
    if args.scratch:
        rows = []
        for key, group in sorted(streams.items()):
            record = json.loads((args.scratch / (stream_name(group[0]) + ".json")).read_text())
            items = sorted(record["groups"], key=identity)
            if list(map(identity, items)) != list(map(identity, group)) or record["rows"] != items[-1]["position"]:
                raise ValueError(f"expected all four matched positions for {key}")
            items[-1]["stream_audit"] = {k: v for k, v in record.items() if k not in ("stream", "groups")}
            rows.extend(items)
    else:
        with gzip.open(args.ledger, "rt") as f:
            rows = list(map(json.loads, f))
    rows.sort(key=identity)
    if list(map(identity, rows)) != list(map(identity, expected)):
        raise ValueError("expected 7,168 matching identities, including each original and follow-up group once")
    old = {}
    with gzip.open(args.artifacts / "kv_lattice_target_groups_16k.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            k = tuple(r[x] for x in ("cohort", "workload", "prompt")) + tuple(int(r[x]) for x in ("layer", "position", "group"))
            old[k] = (float(r["retention_floor"]), int(r["best_archived_backing"]))
    audits = {}
    prompts = defaultdict(list)
    for row in rows:
        check_row(row, fixed[identity(row)], archived[identity(row)])
        floor, prior = old[identity(row)]
        if (not 0. <= floor <= 1. or any(row[f"uncovered_{b}"] != (100 * prior > b * row["dense_bytes"])
                                         for b in BUDGETS)):
            raise ValueError("archived thresholds or retention floor are inconsistent")
        if (row.get("retention_floor", floor), row.get("best_archived_backing", prior)) != (floor, prior):
            raise ValueError("the published prior changed")
        row.update(retention_floor=floor, best_archived_backing=prior)
        prompts[row["prompt"]].append(row)
        key = identity(row, STREAM)
        if "stream_audit" in row:
            a = row["stream_audit"]
            if key in audits or a["rows"] != streams[key][-1]["position"] or a["rows"] != row["position"]:
                raise ValueError(f"expected a single append audit at the latest position for {key}")
            for width in STEPS:
                mode = "packed" if width == 100 or key in pilots else "exact_points"
                z = a[str(width)]
                if (z["mode"] != mode or z["rows"] != a["rows"] or len(a["source_layer_sha256"]) != 64
                        or not 0. <= z["max_relative_row_residual_upper"] < (.044940 if width == 79 else .044671)
                        or (mode == "packed" and len(z["payload_sha256"]) != 64)
                        or (mode == "exact_points" and len(z["packed_spot_checks"]) != 2)):
                    raise ValueError(f"invalid stored value or point-synthesis audit for {key}")
            audits[key] = a
        if key in pilots and row["position"] == pilots[key]:
            if any("directed_dense_error_per_head" not in row[str(w)] for w in STEPS):
                raise ValueError("a selected pilot lacks its mathematical dense reference")
    if set(audits) != set(streams):
        raise ValueError("an append stream audit is absent")
    manifests = {c: cohort_manifest(args.artifacts, c) for c in ("original", "follow-up")}
    for group in prompts.values():
        first = group[0]
        pinned = manifests[first["cohort"]][first["prompt"]]
        layers = defaultdict(set)
        for row in group:
            if "stream_audit" in row:
                layers[row["layer"]].add(row["stream_audit"]["source_layer_sha256"])
        if sorted(layers) != list(range(28)) or any(len(values) != 1 for values in layers.values()):
            raise ValueError("the two KV heads must use the same captured layer")
        combined = b"".join(bytes.fromhex(next(iter(layers[i]))) for i in range(28))
        if digest(combined) != pinned["layers_sha256"]:
            raise ValueError("ledger layer digests do not reproduce the pinned complete-prompt hash")
        selected = min(group, key=lambda r: sha256(repr(identity(r)).encode()).digest())
        if any("directed_dense_error_per_head" not in selected[str(w)] for w in STEPS):
            raise ValueError("an identity-hashed per-prompt dense reference is absent")
    return rows, audits


def panel(rows, width):
    entries = [r[str(width)] for r in rows]
    dense = np.array([r["dense_bytes"] for r in rows])
    n = np.array([r["position"] for r in rows])
    fixed = np.array([r["fixed_key_bytes"] + int(width) * r["position"] + NORM_BYTES for r in rows])
    actual = np.array([e["backing_bytes"] for e in entries])
    key_delta = actual - fixed
    comparisons = [(e["key_bytes"], e["refined_keys"], e["refinement_batches"]) !=
                   (r["fixed_key_bytes"], r["fixed_refined_keys"], r["fixed_batches"])
                   for r, e in zip(rows, entries, strict=True)]
    output = {"groups": len(rows), "heads": len(rows) * 6,
              "coverage": {}, "dense_share": {},
              "extra_key_bytes_per_token_vs_fixed": describe(key_delta / n),
              "groups_with_changed_key_charge_batch_or_count": int(sum(comparisons)),
              "groups_with_more_refined_keys": sum(e["refined_keys"] > r["fixed_refined_keys"]
                                                  for r, e in zip(rows, entries, strict=True)),
              "groups_with_fewer_refined_keys": sum(e["refined_keys"] < r["fixed_refined_keys"]
                                                   for r, e in zip(rows, entries, strict=True)),
              "groups_by_refinement_batches": dict(sorted(Counter(e["refinement_batches"] for e in entries).items())),
              "max_certified_upper": max(max(e["certified_per_head"]) for e in entries),
              "max_numeric_upper": max(e["numeric_upper_max"] for e in entries),
              "max_binary64_dense_error": max(max(e["binary64_dense_error_per_head"]) for e in entries),
              "directed_dense_groups": sum("directed_dense_error_per_head" in e for e in entries),
              "max_directed_dense_error": max((max(e["directed_dense_error_per_head"]) for e in entries
                                               if "directed_dense_error_per_head" in e), default=None),
              "exact_integer_retries": sum(e["exact_integer_retry"] for e in entries),
              "exact_grid_completions": sum(e["precision_completion_key_bytes"] > 0 for e in entries)}
    all_costs = {name: np.array([cost(e, name) for e in entries]) for name in MODELS}
    all_costs["fixed_decisions_projection"] = fixed
    for name, spent in all_costs.items():
        output["dense_share"][name] = describe(spent / dense)
        output["coverage"][name] = {str(b): int(np.sum(100 * spent <= b * dense)) for b in range(44, 51)}
    return output


def budget_panel(rows):
    output = {}
    for b in BUDGETS:
        target = [r for r in rows if r[f"uncovered_{b}"]]
        methods = {}
        for w in STEPS:
            if not target:
                continue
            entries = [r[str(w)] for r in target]
            n = np.array([r["position"] for r in target])
            dense = np.array([r["dense_bytes"] for r in target])
            fixed = np.array([r["fixed_key_bytes"] + int(w) * r["position"] + NORM_BYTES for r in target])
            direct = np.array([e["backing_bytes"] for e in entries])
            saved = 100 * direct <= b * dense
            margin = (b * dense - 100 * direct) / (100 * n)
            methods[str(w)] = {
                "resident_new": int(saved.sum()), "resident_union_with_archived": len(rows) - len(target) + int(saved.sum()),
                "fixed_projection_at_budget": int(np.sum(100 * fixed <= b * dense)),
                "aligned_new": sum(100 * cost(e, "aligned") <= b * int(d) for e, d in zip(entries, dense, strict=True)),
                "bin_reread_new": sum(100 * cost(e, "bin_rereads") <= b * int(d)
                                      for e, d in zip(entries, dense, strict=True)),
                "packed_reread_new": sum(100 * cost(e, "packed_value_rereads") <= b * int(d)
                                          for e, d in zip(entries, dense, strict=True)),
                "all_rereads_new": sum(100 * cost(e, "packed_value_bin_and_key_rereads") <= b * int(d)
                                       for e, d in zip(entries, dense, strict=True)),
                "fixed_room_per_token": describe((b * dense - 100 * fixed) / (100 * n)),
                "extra_key_bytes_per_token": describe((direct - fixed) / n),
                "remaining_room_per_token": describe(margin),
                "missed_groups_deficit_per_token": describe(-margin[~saved]),
            }
        output[str(b)] = {"old_misses": len(target), "old_covered": len(rows) - len(target), "method": methods}
    return output


def report(rows, audits, artifacts):
    by_pair = defaultdict(list)
    for row in rows:
        by_pair[f"{row['cohort']}/{row['workload']}"].append(row)
    pilot = [x for x in audits.values() if x["79"]["mode"] == "packed"]
    actual = [x for x in audits.values() if x["79"]["mode"] == "exact_points"]
    audit_sources = ["kv_lattice_target_groups_16k.csv.gz", "kv_decoder_channel_rank_suffix_groups_16k.jsonl.gz",
                     "kv_decoder_channel_rank_suffix_groups_16k_follow_up.jsonl.gz",
                     "kv_decoder_trace_manifest_16k.json", "kv_decoder_trace_manifest_16k_follow_up.json"]
    hard = [r for r in rows if r["retention_floor"] > .8]
    return {
        "groups": len(rows), "prompts": len({r["prompt"] for r in rows}), "streams": len(audits),
        "history": "All four captured query positions, all 28 layers and both KV heads of each held-out prompt.",
        "target_cohort": "Freeze the old resident, retrospective best-policy ledger at 44%, 46%, 48% before this replay.",
        "packed_panel": ("In each workload/cohort choose the largest archived fixed-key plus 79-byte projected "
                         "dense share; break ties by group identity, then actually pack the entire chronological "
                         "stream through its last query. Other streams compute identical closest-point coordinates "
                         "and pack/unpack two identity-hashed rows per stream. Every scalar historical row is packed."),
        "percentiles": "p50 is the sample median; p95 is the ceiling-rank empirical quantile.",
        "accounting": ("Each model shares its reads across six heads. Resident reads base keys, revealed suffix "
                       "directories and rank payloads, all packed historical V once and one 16-byte norm pair. "
                       "The packed-value sensitivity rereads the full V stream after each refinement batch or "
                       "precision retry. Aligned backing covers separate key/value/norm streams in 128-byte lines. "
                       "All models assume resident lattice count and scalar grid tables."),
        "input_sha256": {f: digest((artifacts / f).read_bytes()) for f in audit_sources},
        "pooled": {str(w): panel(rows, w) for w in STEPS}, "targeted": budget_panel(rows),
        "retention_floor_above_80pct": {"methods": {str(w): panel(hard, w) for w in STEPS},
                                       "targeted": budget_panel(hard)},
        "strata": {k: {"methods": {str(w): panel(v, w) for w in STEPS}, "targeted": budget_panel(v)}
                   for k, v in sorted(by_pair.items())},
        "query_array_bytes_at_16384_history": {
            "historical_decoded_V_float64": 16384 * 128 * 8,
            "V_including_current_float64": 16385 * 128 * 8,
            "two_score_endpoints_6_heads_including_current": 2 * 16385 * 6 * 8,
            "known_BF16_key_buffer_including_current": 16385 * 128 * 2,
            "decoded_norms_and_value_radii_including_current": 2 * 16385 * 8,
            "coordinatewise_distance_work_when_head_near_threshold": 16385 * 128 * 8,
            "two_expanded_key_cell_endpoints_if_all_128_pages_coded": 2 * 16384 * 128 * 8,
            "unit": "bytes for each named array or pair; excludes additional temporaries and the codec tables",
        },
        "append": {
            "historical_rows": sum(a["rows"] for a in audits.values()), "lattice_fully_packed_streams": len(pilot),
            "lattice_fully_packed_rows": sum(a["rows"] for a in pilot),
            "lattice_exact_point_rows": sum(a["rows"] for a in actual),
            "lattice_point_spot_checks": sum(len(a["79"]["packed_spot_checks"]) for a in actual),
            "lattice_point_integer_fallback_rows": sum(a["79"]["full_integer_fallback_rows"] for a in actual),
            "lattice_point_ambiguous_scale_checks": sum(a["79"]["ambiguous_scale_checks"] for a in actual),
            "max_relative_row_residual_upper": {str(w): max(a[str(w)]["max_relative_row_residual_upper"]
                                                           for a in audits.values()) for w in STEPS},
            "cpu_seconds_per_stream": {
                "lattice_reference_pack_pilot": describe([a["79"]["pack_cpu_s"] for a in pilot]),
                "lattice_reference_decode_pilot": describe([a["79"]["decode_cpu_s"] for a in pilot]),
                "lattice_coordinate_synthesis_only": describe([a["79"]["point_reconstruction_cpu_s"] for a in actual]),
                "scalar_reference_pack_pilot": describe([a["100"]["pack_cpu_s"] for a in pilot]),
                "scalar_reference_decode_pilot": describe([a["100"]["decode_cpu_s"] for a in pilot]),
                "scalar_reference_pack_all": describe([a["100"]["pack_cpu_s"] for a in audits.values()]),
                "scalar_reference_decode_all": describe([a["100"]["decode_cpu_s"] for a in audits.values()]),
                "key_append_and_word_verification": describe([a["key_pack_cpu_s"] for a in audits.values()]),
            },
        },
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    ap.add_argument("--scratch", type=Path, help="assemble fresh replay shards; omit to audit the existing ledger")
    ap.add_argument("--ledger", required=True, type=Path)
    ap.add_argument("--summary", required=True, type=Path)
    args = ap.parse_args()
    rows, audits = collect(args)
    result = report(rows, audits, args.artifacts)
    if args.scratch:
        with args.ledger.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
            with TextIOWrapper(gz, encoding="utf-8", newline="\n") as stream:
                for row in rows:
                    stream.write(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")
    result["group_ledger_sha256"] = digest(args.ledger.read_bytes())
    args.summary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
