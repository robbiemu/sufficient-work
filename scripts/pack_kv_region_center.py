#!/usr/bin/env python3
"""Join the paired radial returns to the archived 16K coverage ledger."""

import argparse
from bisect import bisect_left
import csv
import gzip
from hashlib import sha256
import io
import json
from math import ceil
from pathlib import Path
from statistics import mean

from pack_kv_region_results import FIELDS as LITERAL_FIELDS
from replay_kv_coverage import BANDS, IDENTITY, certified, group_rows


COMPONENTS = ("raw_key_bytes", "header_bytes", "library_bytes", "profile_bytes", "offset_bytes",
              "value_bytes", "value_norm_bytes")
CENTERS = {"k3_center": "radial97_center", "k3_center90": "radial90_center"}


def center_fields(row, result):
    staged = result["staged"]
    history = row["history"]
    warm_keys = 32 * staged["warm_leaves"] + row["tail_keys"]
    count = result["historical_keys"]
    if (not warm_keys <= result["necessary_keys"] <= count <= history
            or result["offset_bytes"] != 2 * (count - row["tail_keys"])
            or result["raw_key_bytes"] != result["value_bytes"] or result["raw_key_bytes"] != 2*row["width"]*count):
        raise ValueError("inconsistent historical, warm, or member-offset counts")
    backing = sum(result[name] for name in COMPONENTS)
    if backing != result["key_bytes"] + result["value_bytes"] + result["value_norm_bytes"]:
        raise ValueError("component ledger does not add to modeled backing reads")
    passed = (certified(result["actual_output_error"], result["certified_output_error"])
              and certified(result["actual_missing"], result["certified_missing"]))
    if not passed:
        raise ValueError("uncertified returned vector or missed mass")
    return {"backing_bytes": backing, "certified": int(passed), "historical_keys": count,
            "warm_keys": warm_keys, "necessary_keys": result["necessary_keys"],
            # Every cold raw row adds its K, V, and two-byte spatial offset.
            # Geometry, direction bank, and both profile stages are already charged.
            "warm_backing_bytes": backing - (count - warm_keys)*(4*row["width"] + 2),
            **{name: result[name] for name in COMPONENTS},
            "coarse_profile_bytes": staged["coarse_profile_bytes"],
            "extra_profile_bytes": staged["extra_profile_bytes"],
            "actual_missing": result["actual_missing"], "certified_missing": result["certified_missing"],
            "actual_output_error": result["actual_output_error"],
            "certified_output_error": result["certified_output_error"], "fallback": int(result["numerical_fallback"])}


def coverage_rows(path):
    rows = {}
    with gzip.open(path, "rt", newline="") as stream:
        for row in csv.DictReader(stream):
            key = tuple(int(row[k]) if k in ("layer", "position", "group") else row[k] for k in IDENTITY)
            if key in rows:
                raise ValueError(f"duplicate coverage identity {key}")
            rows[key] = row
    return rows


def join(args):
    base = coverage_rows(args.artifacts / "kv_decoder_coverage_groups_16k.csv.gz")
    archive = group_rows(args.artifacts / "kv_decoder_region_groups_16k.jsonl.gz")
    original = group_rows(args.original, "original")
    follow_up = group_rows(args.follow_up, "follow-up")
    replays = original | follow_up
    if len(base) != 7168 or not (base.keys() == archive.keys() == replays.keys()):
        raise ValueError("expected the same 7,168 unique identities")
    directed = []
    for path in args.directed:
        for key, sample in group_rows(path).items():
            fields = ("independent_directed_missing_upper", "independent_directed_output_error_upper")
            if fields[0] not in sample["methods"]["radial97_center"]:
                continue
            checks = {}
            for name, result in sample["methods"].items():
                if {k: v for k, v in result.items() if k not in fields} != replays[key]["methods"][name]:
                    raise ValueError(f"directed rerun differs at {key} for {name}")
                checks[name] = {k: result[k] for k in fields}
            directed.append({**dict(zip(IDENTITY, key)), "methods": checks})
    if len(directed) != 2 or {row["cohort"] for row in directed} != {"original", "follow-up"}:
        raise ValueError("expected one independently directed group in each cohort")
    rows = []
    for key, old in sorted(base.items()):
        row = replays[key]
        methods = row["methods"]
        literal = methods["radial97"]
        legacy = archive[key]["methods"]["radial/radial97"]
        if [literal[k] for k in LITERAL_FIELDS] != legacy:
            raise ValueError(f"the replay differs from the archived literal-retention result at {key}")
        if (methods["radial97_center"]["staged"] != literal["staged"] or
                methods["radial97_center"]["historical_keys"] > literal["historical_keys"]):
            raise ValueError(f"the matched center changes the warm stage or opens more than the literal return at {key}")
        dense = 4 * row["width"] * row["history"]
        literal_bytes = sum(literal[k] for k in COMPONENTS)
        if (row["layout"] != "spatial" or row["raw_layout"] != "chronological" or
                row["anchor_bank"] != "prefill_rephased" or dense != int(old["dense_bytes"]) or
                literal_bytes != int(old["k3_backing_bytes"]) or old["k3_certified"] != "1"):
            raise ValueError(f"unmatched index, bank, or coverage ledger at {key}")
        result = {**dict(zip(IDENTITY, key)), "dense_bytes": dense, "retention_floor": float(old["retention_floor"]),
                  "k3_backing_bytes": literal_bytes, "k3_certified": 1, "k3_historical_keys": literal["historical_keys"]}
        for prefix, name in CENTERS.items():
            result.update({f"{prefix}_{k}": v for k, v in center_fields(row, methods[name]).items()})
        rows.append(result)
    return rows, directed


def p95(values):
    return sorted(values)[ceil(.95*len(values)) - 1]


def summarize(rows):
    result = {"groups": len(rows)}
    for prefix in ("k3", *CENTERS):
        totals = [r[prefix+"_backing_bytes"] for r in rows]
        shares = [total/r["dense_bytes"] for total, r in zip(totals, rows)]
        result[prefix] = {
            "p95_backing_bytes": p95(totals), "p95_backing_dense_share": p95(shares),
            "p95_raw_history_share": p95([r[prefix+"_historical_keys"]/r["position"] for r in rows]),
            "coverage_area": mean(max(0., 1.-s) for s in shares), "groups_below_dense": sum(s < 1. for s in shares)}
        if prefix in CENTERS:
            result[prefix].update({
                "p95_warm_backing_dense_share": p95([r[prefix+"_warm_backing_bytes"]/r["dense_bytes"] for r in rows]),
                "p95_warm_history_share": p95([r[prefix+"_warm_keys"]/r["position"] for r in rows]),
                "groups_stopping_at_warm": sum(r[prefix+"_historical_keys"] == r[prefix+"_warm_keys"] for r in rows),
                "groups_actual_missing_above_1_40": sum(r[prefix+"_actual_missing"] > .025 for r in rows),
                "groups_certified_missing_above_1_40": sum(r[prefix+"_certified_missing"] > .025 for r in rows),
                "maximum_observed_error": max(r[prefix+"_actual_output_error"] for r in rows),
                "maximum_certified_error": max(r[prefix+"_certified_output_error"] for r in rows),
                "maximum_observed_missing": max(r[prefix+"_actual_missing"] for r in rows),
                "maximum_certified_missing": max(r[prefix+"_certified_missing"] for r in rows),
                "numerical_fallbacks": sum(r[prefix+"_fallback"] for r in rows)})
    result["matched_warm_stage"] = {
        "groups_improving_backing": sum(r["k3_center_backing_bytes"] < r["k3_backing_bytes"] for r in rows),
        "pooled_bytes_between_literal_and_warm": sum(r["k3_backing_bytes"]-r["k3_center_warm_backing_bytes"] for r in rows),
        "pooled_bytes_saved_from_literal": sum(r["k3_backing_bytes"]-r["k3_center_backing_bytes"] for r in rows)}
    result["lower_warm_sensitivity"] = {
        "groups_improving_backing": sum(r["k3_center90_backing_bytes"] < r["k3_center_backing_bytes"] for r in rows),
        "groups_increasing_backing": sum(r["k3_center90_backing_bytes"] > r["k3_center_backing_bytes"] for r in rows),
        "mean_raw_keys_saved": mean(r["k3_center_historical_keys"]-r["k3_center90_historical_keys"] for r in rows),
        "mean_extra_geometry_bytes": mean(r["k3_center90_header_bytes"]-r["k3_center_header_bytes"] for r in rows),
        "mean_extra_profile_bytes": mean(r["k3_center90_profile_bytes"]-r["k3_center_profile_bytes"] for r in rows)}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("follow_up", type=Path)
    parser.add_argument("--directed", type=Path, nargs=2, required=True)
    parser.add_argument("--artifacts", type=Path, default=Path("artifacts"))
    args = parser.parse_args()
    rows, directed = join(args)
    ledger = args.artifacts / "kv_decoder_region_center_groups_16k.csv.gz"
    with ledger.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as zipped:
        with io.TextIOWrapper(zipped, encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    strata = sorted({(r["cohort"], r["workload"]) for r in rows})
    report = {
        "group_ledger_sha256": sha256(ledger.read_bytes()).hexdigest(),
        "source_coverage_sha256": sha256((args.artifacts / "kv_decoder_coverage_groups_16k.csv.gz").read_bytes()).hexdigest(),
        "literal_archive_fields_matched_exactly": list(LITERAL_FIELDS),
        "policies": {"k3": "literal retained mean, 1/40 missed-mass cap, 97% warm",
                     "k3_center": "binary64 center, 1/20 output cap, 97% warm",
                     "k3_center90": "scheduling sensitivity, same center with 90% warm"},
        "retention_floor": "archived 1/40 literal-mass floor in chronological 128-token records",
        "p95": "sample nearest rank, computed separately for bytes and for per-group dense fractions",
        "overall": summarize(rows),
        "by_retention_band": {name: summarize([r for r in rows if bisect_left((.5, .8), r["retention_floor"]) == i])
                              for i, name in enumerate(BANDS)},
        "by_cohort_workload": {f"{c}/{w}": summarize([r for r in rows if (r["cohort"], r["workload"]) == (c,w)])
                               for c, w in strata},
        "directed_checks": directed}
    (args.artifacts / "kv_decoder_region_center_16k.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
