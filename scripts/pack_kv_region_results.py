#!/usr/bin/env python3
"""Package matched index summaries, compressed per-group decisions, and append audits."""

import argparse
import gzip
import hashlib
import json
from math import ceil
from pathlib import Path
from statistics import median


FAMILIES = ("flat", "tree", "phase", "staged", "packed", "chrono", "radial")
COHORTS = ("original", "fresh")
IDENTITY = ("cohort", "workload", "prompt", "layer", "position", "group")
FIELDS = (
    "historical_keys", "necessary_keys", "raw_key_bytes", "header_bytes", "library_bytes",
    "profile_bytes", "offset_bytes", "value_bytes", "value_norm_bytes", "visited_128_token_extents",
    "index_regions_read", "exact_regions", "dense_completion", "numerical_fallback",
    "actual_missing", "certified_missing", "actual_output_error", "certified_output_error",
    "head_log10_kappa",
)


def read_json(path):
    return json.loads(path.read_text())


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+"\n")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def percentiles(items):
    return {"p50":median(items), "p95":sorted(items)[ceil(.95*len(items))-1]}


def package(root, out):
    groups = {}
    strata = {}
    row_hashes = {}
    layers = {}
    for family in FAMILIES:
        source = root/f"{family}_summary.json"
        strata[family] = {"source_sha256":sha(source), "summary":read_json(source)}
        for cohort in COHORTS:
            name = f"{cohort}.jsonl" if family=="flat" else f"{family}_{cohort}.jsonl"
            path = root/name
            row_hashes[name] = sha(path)
            seen = set()
            with path.open() as stream:
                for line in stream:
                    row = json.loads(line)
                    key = tuple(row[k] for k in IDENTITY)
                    if key in seen:
                        raise ValueError(f"duplicate {family} row {key}")
                    seen.add(key)
                    item = groups.setdefault(key,{"history":row["history"],"tail_keys":row["tail_keys"],
                                                  "spatial_leaves":row["leaves"],"methods":{}})
                    if (item["history"],item["tail_keys"])!=(row["history"],row["tail_keys"]):
                        raise ValueError(f"cohort histories differ at {key}")
                    for method, record in row["methods"].items():
                        key_bytes = sum(record[k] for k in
                                        ("raw_key_bytes","header_bytes","library_bytes","profile_bytes","offset_bytes"))
                        if key_bytes != record["key_bytes"]:
                            raise ValueError(f"key ledger does not add up at {key}")
                        result = [record[k] for k in FIELDS]
                        item["methods"][family+"/"+method] = result
                        if family=="staged" and method=="staged97":
                            name = "/".join(map(str,(row["cohort"],row["workload"],row["layer"])))
                            d = layers.setdefault(name,{"group_maximum_head_residual_over_norm":[],
                                                       "raw_keys_over_history":[],"key_bytes_over_dense":[]})
                            d["group_maximum_head_residual_over_norm"].append(max(record["query_residual_over_norm"]))
                            d["raw_keys_over_history"].append(record["historical_keys"]/row["history"])
                            d["key_bytes_over_dense"].append(key_bytes/(2*row["width"]*row["history"]))
                    if family in ("flat","chrono"):
                        item[family+"_oracles"] = row["oracles"]
    if len(groups)!=7168 or len({frozenset(r["methods"]) for r in groups.values()})!=1:
        raise ValueError("expected the same set of complete methods on 7,168 group queries")
    checks = {}
    for name in ("directed_original_ruler","directed_fresh_pg"):
        for line in (root/(name+".jsonl")).read_text().splitlines():
            r = json.loads(line)
            for method,rec in r["methods"].items():
                if "independent_directed_output_error_upper" in rec:
                    checks.setdefault(name,{"group":{k:r[k] for k in IDENTITY},"methods":{}})
                    checks[name]["methods"][method] = {k:rec[k] for k in (
                        "independent_directed_output_error_upper","independent_directed_missing_upper")}
    rows_path = out/"kv_decoder_region_groups_16k.jsonl.gz"
    with rows_path.open("wb") as raw, gzip.GzipFile(fileobj=raw, filename="", mode="wb",mtime=0) as zipped:
        for key,row in sorted(groups.items()):
            payload = {**dict(zip(IDENTITY,key)),**row}
            zipped.write((json.dumps(payload,separators=(",",":"),allow_nan=False)+"\n").encode())
    write_json(out/"kv_decoder_region_index_16k.json",{
        "model":"Qwen/Qwen2.5-1.5B-Instruct","checkpoint_revision":"989aa7980e4cf806f80c7fef2b1adb7bc71aa306",
        "group": "six query heads sharing one KV head at one layer and position",
        "per_group_fields":FIELDS,"raw_source_sha256":row_hashes,"groups_artifact_sha256":sha(rows_path),
        "frozen_calibration":"eight original prompts, four slots each, preserved head identities",
        "staged_per_layer":{k:{f:percentiles(xs) for f,xs in d.items()} for k,d in layers.items()},
        "independent_directed_checks":checks,"families":strata,
    })
    builds = ("build_pg19","build_ruler_rephase","build_pg19_staged","build_ruler_staged",
              "build_pg19_radial","build_ruler_radial")
    write_json(out/"kv_decoder_region_append_16k.json",{n:read_json(root/(n+".json")) for n in builds})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay_directory",type=Path)
    parser.add_argument("artifact_directory",type=Path)
    args = parser.parse_args()
    package(args.replay_directory,args.artifact_directory)
