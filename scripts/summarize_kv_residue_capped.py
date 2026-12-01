#!/usr/bin/env python3
"""Audit matched canonical, direct and integrated-plane staged reads."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from statistics import median


def load(path):
    with gzip.open(path, "rt", encoding="utf-8") as file:
        return list(map(json.loads, file))


def identity(r):
    return tuple(r[k] for k in ("cohort", "workload", "prompt", "layer", "position", "group"))


def line(n):
    return (int(n) + 127)//128*128


def stats(values):
    values = sorted(values)
    return {"p50": median(values), "p95": values[(95*len(values)+99)//100-1], "max": values[-1]}


def audit(row, method, record):
    trial_layout = method.split("/")[0]
    n = int(row["position"])
    if row["dense_bytes"] != 512*n or not all(0 <= low <= up <= .05 for low, up in zip(
            record["directed"], record["upper"], strict=True)) or len(record["directed"]) != 6:
        raise ArithmeticError("incorrect normalized error or dense denominator")
    if record["padded"] < record["logical"]:
        raise ArithmeticError("line-rounded read bill is smaller than the useful bytes")
    if record["completion"]:
        return
    if trial_layout in ("integrated", "arena"):
        h = row["wires"][trial_layout]["header_logical_bytes"]
        h_aligned = row["wires"][trial_layout]["header_padded_bytes"]
    else:
        h = 2*n + (n+3)//4
        h_aligned = line(2*n) + line((n+3)//4)
    cold = record["bin_tile_bytes"] * len(record["cold_records"])
    result = 16 + record["base_bytes"] + record["directory_bytes"] + record["rank_bytes"] + h + record["value_ranks"] + cold
    aligned = (128 + record["aligned_base_bytes"] + line(record["directory_bytes"]) +
               record["padded_rank_bytes"] + h_aligned + record["padded_value_ranks"] + cold)
    if (result, aligned) != (record["logical"], record["padded"]):
        raise ArithmeticError("a charged header, directory, suffix, payload or cold read did not reconcile")


def flatten(args):
    plain, integrated = load(args.direct), load(args.integrated)
    by_id = {identity(r): r for r in integrated}
    if len(plain) != 202 or len(by_id) != 202 or len(integrated) != 202 or len({identity(r) for r in plain}) != 202:
        raise ValueError("expected the two complete matched 202-group panels")
    arena = load(args.arena) if args.arena else []
    arenas_by_id = {identity(r): r for r in arena}
    target = {identity(r) for r in plain if r["old_union_miss"]}
    if args.arena and (len(arena) != len(target) or arenas_by_id.keys() != target):
        raise ValueError("arena replay must match all frozen remaining hard groups")
    result = []
    for r in plain:
        newer = by_id[identity(r)]
        paired = [r, newer]
        if identity(r) in arenas_by_id:
            paired.append(arenas_by_id[identity(r)])
        for row in paired:
            if any(r[k] != row[k] for k in ("old_union_miss", "dense_bytes", "source")):
                raise ValueError("same identity has different threshold, dense bytes or source checksums")
            for method, record in row["methods"].items():
                audit(row, method, record)
        for row in paired[1:]:
            r["methods"].update(row["methods"])
        result.append(r)
    return result


def detail(rows):
    result = {}
    for mode in sorted({m for r in rows for m in r["methods"]}):
        available = [r for r in rows if mode in r["methods"]]
        bills = [r["methods"][mode] for r in available]
        dense_bytes = [r["dense_bytes"] for r in available]
        name = mode.split("/")[1]
        canonical = [r["methods"]["canonical/"+name] for r in available]
        measures = {}
        for field in ("logical", "padded"):
            ratios = [b[field]/n for b, n in zip(bills, dense_bytes, strict=True)]
            deltas = [100*(b[field]-base[field])/n for b, base, n in zip(bills, canonical, dense_bytes, strict=True)]
            measures[field] = {
                "percent_dense": stats([x*100 for x in ratios]), "percentage_point_delta_vs_canonical": stats(deltas),
                "fits": {str(threshold): sum(100*b[field] <= threshold*n
                                            for b, n in zip(bills, dense_bytes, strict=True))
                         for threshold in (44, 46, 48)},
                "44_gains_vs_canonical": sum(100*b[field] <= 44*n < 100*base[field]
                                             for b, base, n in zip(bills, canonical, dense_bytes, strict=True)),
                "44_losses_vs_canonical": sum(100*base[field] <= 44*n < 100*b[field]
                                              for b, base, n in zip(bills, canonical, dense_bytes, strict=True)),
            }
        result[mode] = {
            **measures, "groups": len(bills), "query_cpu_seconds": stats([b["query_cpu_s"] for b in bills]),
            "certificate_max": max(max(b["upper"]) for b in bills), "directed_max": max(max(b["directed"]) for b in bills),
            "repeat_value_records": stats([b["reopened_value_records"] for b in bills]),
            "cold_bins": stats([len(b["cold_records"]) for b in bills]),
            "precision_completions": sum(bool(b["completion"]) for b in bills),
            "output_hash_matches_canonical": sum(b["output_sha256"] == base["output_sha256"]
                                                  for b, base in zip(bills, canonical, strict=True)),
        }
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("direct", type=Path)
    p.add_argument("integrated", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--arena", type=Path)
    args = p.parse_args()
    rows = flatten(args)
    difficult = [r for r in rows if r["old_union_miss"]]
    controls = [r for r in rows if not r["old_union_miss"]]
    if len(difficult) != 106 or len(controls) != 96:
        raise ValueError("the matched old-44 and control panels changed")
    args.output.write_text(json.dumps({
        "groups": len(rows), "old_union_misses": len(difficult), "predeclared_regular_controls": len(controls),
        "input_sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in (args.direct, args.integrated, args.arena) if p},
        "panels": {"all": detail(rows), "old_44": detail(difficult), "regular": detail(controls)},
    }, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
