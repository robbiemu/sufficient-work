#!/usr/bin/env python3
"""Join physical guarded-value replays and reconstruct their read bills and coverage."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path

import numpy as np

from kv_guarded_e8_values import BY_NAME
from replay_kv_guarded_e8_values import AUDIT, BASELINE, CALIBRATION, FINITE, LADDER, RADIUS_CALIBRATION, UNION, jobs_for
from replay_kv_selective_lattice import ARTIFACTS, IDENTITY, identity, stream_name


OUTPUTS = ("kv_decoder_guarded_e8_groups_16k.jsonl.gz", "kv_decoder_guarded_e8_groups_context_ladder.jsonl.gz")
SUMMARY = "kv_decoder_guarded_e8.json"
MODES = ("backing_bytes", "aligned_backing_bytes", "full_value_reread", "cold_values_bins_keys",
         "packed_complete_keys", "mixed_backing_bytes", "mixed_aligned_backing_bytes", "mixed_full_value_reread")


def price(v, mode):
    if mode == "full_value_reread":
        return v["backing_bytes"] + v["value_reread_bytes"]
    if mode == "cold_values_bins_keys":
        return v["backing_bytes"] + v["value_reread_bytes"] + v["bin_reread_bytes"] + v["exact_key_spill_bytes"]
    if mode == "mixed_full_value_reread":
        return v["mixed_backing_bytes"] + v["value_reread_bytes"]
    if mode == "packed_complete_keys":
        return v["complete_key_backing_bytes"]
    return v[mode]


def cuts(values):
    if not len(values):
        return None
    v = np.asarray(values)
    return {k: float(x) for k, x in zip(("min", "p50", "p95", "max"),
                                        np.quantile(v, (0., .50, .95, 1.), method="inverted_cdf"), strict=True)}


def audit_group(g):
    n = g["position"]
    if g["dense_bytes"] != 512*n or type(g["group"]) != int or g["group"] not in (0, 1):
        raise ValueError("invalid group identity or dense byte count")
    for name, v in g["methods"].items():
        p = BY_NAME[name]
        s = v["short_rows"]
        fields = dict(descriptor=0 if name == "fixed79" else 16, tags=(n+7)//8 if p.encoder else 0,
                      directory=4*(n//128) if p.encoder else 0, short_payload=66*s, long_payload=79*(n-s),
                      radius_words=2*s if p.encoder and p.short_radius == "word" else 0,
                      page_headers=n//128 if p.encoder and p.short_radius == "page" else 0)
        if (s > n or (not p.encoder and s) or v["value_fields"] != fields or
                v["value_bytes"] != sum(fields.values()) or v["norm_bytes"] != 16 or
                v["backing_bytes"] != v["key_bytes"] + v["value_bytes"] + 16 or
                (g["archived_cost"] is not None and name == "fixed79" and v["backing_bytes"] != g["archived_cost"])):
            raise ArithmeticError("a physical byte bill did not reconcile")
        reps = v["refinement_batches"] + int(v["exact_integer_retry"]) + int(v["precision_completion_key_bytes"] != 0)
        if (v["value_reread_bytes"] != v["value_bytes"] * reps or v["bin_reread_bytes"] != 132*v["refined_keys"] or
                v["aligned_backing_bytes"] < v["backing_bytes"] or
                v["complete_key_backing_bytes"] < g["complete_key_bytes"] + v["value_bytes"] + 16 or
                len(v["certified_per_head"]) != 6 or max(v["certified_per_head"]) > .05 or
                v["complete_key_certified_max"] > .05):
            raise ArithmeticError("certificate, refinement, or reread accounting changed")
        if "mixed_key_bytes" in v and (v["mixed_key_bytes"] > v["key_bytes"]
                or v["mixed_backing_bytes"] != v["mixed_key_bytes"] + v["value_bytes"] + 16
                or v["mixed_aligned_backing_bytes"] < v["mixed_backing_bytes"]):
            raise ArithmeticError("an actual mixed-radix backing bill disagrees")
        direct = v.get("directed_dense_error_per_head")
        if g["panel"] and direct is None:
            raise ArithmeticError("a selected diagnostic group lacks independent directed validation")
        if direct is not None and (len(direct) != 6 or any(e > u for e, u in zip(direct, v["certified_per_head"], strict=True))
                                   or v["complete_directed_error_max"] > v["complete_key_certified_max"]):
            raise ArithmeticError("an independently directed output exceeded its own certificate")


def load_shards(path, panel):
    merged = {}
    for rows in panel:
        name = stream_name(rows[0])
        data = json.loads((path / (name + ".json")).read_text())
        groups = data.pop("groups")
        if set(map(identity, rows)) != set(map(identity, groups)) or len(groups) != len(rows):
            raise ValueError(f"incomplete shard {name}")
        if len(data["long_payload_sha256"]) != 64 or any(len(v) != 64 for v in data["layout_sha256"].values()):
            raise ValueError("payload digest missing")
        last = max(groups, key=lambda g: g["position"])
        last["stream_verification"] = data
        for g in groups:
            audit_group(g)
            k = identity(g)
            if k in merged:
                raise ValueError(f"duplicate group {k}")
            merged[k] = g
    return merged


def save(path, groups):
    with path.open("wb") as fh, gzip.GzipFile(filename="", mode="wb", fileobj=fh, mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="utf8", newline="") as f:
            for k in sorted(groups):
                f.write(json.dumps(groups[k], allow_nan=False, separators=(",", ":")) + "\n")


def read(path):
    with gzip.open(path, "rt") as f:
        a = [json.loads(line) for line in f]
    d = {identity(g): g for g in a}
    if len(a) != len(d):
        raise ValueError("repeated group row in shipped ledger")
    for g in a:
        audit_group(g)
    return d


def policy_stats(rows, name):
    pairs = [(g, g["methods"][name]) for g in rows if name in g["methods"]]
    if not pairs:
        return None
    d = {"groups": len(pairs), "bills": {}}
    for mode in MODES:
        if mode.startswith("mixed_") and "mixed_key_bytes" not in pairs[0][1]:
            continue
        ratios = [100*price(v, mode)/g["dense_bytes"] for g, v in pairs]
        hits = {str(b): sum(100*price(v, mode) <= b*g["dense_bytes"] for g, v in pairs) for b in (44, 46, 48)}
        d["bills"][mode] = {"percent_dense": cuts(ratios), "hits": hits}
    direct = [v["directed_dense_error_per_head"] for _, v in pairs if "directed_dense_error_per_head" in v]
    d.update(certified_max=max(max(v["certified_per_head"]) for _, v in pairs),
             dense_error_max=max(v["dense_error_max"] for _, v in pairs),
             directed_groups=len(direct), directed_error_max=max(map(max, direct)) if direct else None,
             complete_key_certified_max=max(v["complete_key_certified_max"] for _, v in pairs),
             complete_directed_error_max=max((v["complete_directed_error_max"] for _, v in pairs
                                             if "complete_directed_error_max" in v), default=None),
             short_fraction=cuts([v["short_rows"]/g["position"] for g, v in pairs]),
             value_bytes_per_row=cuts([v["value_bytes"]/g["position"] for g, v in pairs]),
             exact_integer_retries=sum(v["exact_integer_retry"] for _, v in pairs),
             precision_completions=sum(v["precision_completion_key_bytes"] != 0 for _, v in pairs),
             complete_precision_passes=sum(v.get("complete_precision_pass", False) for _, v in pairs),
             joint_cpu_s=cuts([v["joint_cpu_s"] for _, v in pairs]),
             rank_batches=dict(Counter(v["refinement_batches"] for _, v in pairs)))
    return d


def comparison(rows, name, other):
    values = []
    for g in rows:
        if name not in g["methods"]:
            continue
        v = g["methods"][name]
        if other == "fixed79" and g["archived_cost"] is not None:
            base = g["archived_cost"]
        elif other in g["methods"]:
            base = g["methods"][other]["backing_bytes"]
        else:
            continue
        values.append((g, v["backing_bytes"], base))
    if not values:
        return None
    delta = [x - y for _, x, y in values]
    return dict(groups=len(delta), cheaper=sum(d < 0 for d in delta), dearer=sum(d > 0 for d in delta),
                equal=sum(d == 0 for d in delta), byte_change=cuts(delta),
                gains44=sum(100*x <= 44*g["dense_bytes"] < 100*y for g, x, y in values),
                losses44=sum(100*y <= 44*g["dense_bytes"] < 100*x for g, x, y in values))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--panel-scratch", type=Path)
    parser.add_argument("--full-scratch", type=Path)
    parser.add_argument("--ladder-scratch", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    paths = [args.output_dir / name for name in OUTPUTS]
    if args.panel_scratch or args.full_scratch or args.ladder_scratch:
        if not all((args.panel_scratch, args.full_scratch, args.ladder_scratch)):
            parser.error("supply all three scratch directories to build the combined ledgers")
        full = load_shards(args.full_scratch, jobs_for(args.artifacts, "all"))
        broad = load_shards(args.panel_scratch, jobs_for(args.artifacts, "panel"))
        ladder = load_shards(args.ladder_scratch, jobs_for(args.artifacts, "ladder"))
        for k, g in broad.items():
            joined = full[k]
            if any(g[v] != joined[v] for v in ("panel", "archived_cost", "complete_key_bytes", "dense_bytes")):
                raise ValueError("the broad and full replays disagree on a group identity or control")
            if g["methods"].keys() & joined["methods"].keys():
                raise ValueError("a method occurs twice in one identity")
            joined["methods"].update(g["methods"])
            if "stream_verification" in g:
                joined["panel_stream_verification"] = g["stream_verification"]
        save(paths[0], full)
        save(paths[1], ladder)
    full, ladder = (read(p) for p in paths)
    expected = {identity(g) for job in jobs_for(args.artifacts, "all") for g in job}
    if set(full) != expected or len(ladder) != 48:
        raise ArithmeticError("serialized census or ladder identities changed")
    rows = list(full.values())
    samples = dict(census=rows, broad=[g for g in rows if g["panel"]], **{
        k: [g for g in rows if k in g["panel"]] for k in ("pilot", "regular", "frontier")})
    samples.update({f"ladder_{n}": [g for g in ladder.values() if g["nominal_context"] == n] for n in (8192, 32768)})
    for c in ("original", "follow-up"):
        for w in ("pg19", "ruler"):
            samples[c + "_" + w] = [g for g in rows if g["cohort"] == c and g["workload"] == w]
    summaries = {}
    for label, sample in samples.items():
        methods = list(sample[0]["methods"]) if label.startswith("ladder_") else (
            list(BY_NAME) if label in ("broad", "regular", "frontier", "pilot")
            else ["rank4_calibrated", "refit_page_calibrated"])
        summaries[label] = dict(groups=len(sample), methods={k: policy_stats(sample, k) for k in methods},
                                versus_fixed79={k: comparison(sample, k, "fixed79") for k in methods if k != "fixed79"},
                                hybrid_vs_calibrated_long=comparison(sample, "refit_page_calibrated", "rank4_calibrated"))
    frontier = samples["frontier"]
    def hits(group, mode):
        return [m for m, v in group["methods"].items() if (not mode.startswith("mixed_") or "mixed_key_bytes" in v)
                and price(v, mode)*100 <= 44*group["dense_bytes"]]
    rescues = {m: [list(identity(g)) for g in frontier if hits(g, m)] for m in
               ("backing_bytes", "mixed_backing_bytes", "aligned_backing_bytes", "full_value_reread")}
    both = {tuple(k) for m in ("backing_bytes", "mixed_backing_bytes") for k in rescues[m]}
    source_names = [BASELINE, UNION, FINITE, AUDIT, CALIBRATION, RADIUS_CALIBRATION, LADDER,
                    "kv_decoder_trace_manifest_16k.json", "kv_decoder_trace_manifest_16k_follow_up.json"]
    actual = [g["stream_verification"] for g in rows if "stream_verification" in g]
    total_rows = sum(a["rows"] for a in actual)
    if len(actual) != 1792 or total_rows != 29179808:
        raise ArithmeticError("physical serialization omitted a full chronological stream")
    long_counts = [sum(a["calibrated_long_class_counts"][i] for a in actual) for i in range(4)]
    short_total = sum(g["methods"]["refit_page_calibrated"]["short_rows"] for g in rows if "stream_verification" in g)
    report = dict(summaries=summaries, frontier_rescues=rescues, prior_union44=7062,
                  prior_union_plus_new_compact=7062+len(both), physical_16k_streams=len(actual),
                  physical_16k_rows=total_rows, unique_hybrid_short_rows=short_total, calibrated_long_class_counts=long_counts,
                  input_sha256={n: sha256((args.artifacts / n).read_bytes()).hexdigest() for n in source_names},
                  group_ledger_sha256={p.name: sha256(p.read_bytes()).hexdigest() for p in paths})
    (args.output_dir / SUMMARY).write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
