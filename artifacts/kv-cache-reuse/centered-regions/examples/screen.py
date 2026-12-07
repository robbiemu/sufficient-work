"""Fixed-key-bill counterfactual, using only the published per-call sparse ledgers."""
import argparse
import gzip
import hashlib
import json
from fractions import Fraction
from itertools import groupby
from pathlib import Path


PACKETS = ("sparse-values", "sparse-transfer", "sparse-fresh")


def rank95(xs):
    ordered = sorted(xs)
    return ordered[(95 * len(ordered) + 99) // 100 - 1]


def summarize(rows):
    wins = [r for r in rows if r["non_value_difference_bytes"] < 0]
    ties = [r for r in rows if r["non_value_difference_bytes"] == 0]
    thresholds = [
        Fraction(r["regional_minus_full_bytes"], r["extra_value_bytes"])
        for r in rows
    ]
    return {
        "calls": len(rows),
        "published_wins": sum(r["regional_minus_full_bytes"] < 0 for r in rows),
        "equal_V_wins": len(wins),
        "equal_V_ties": len(ties),
        "equal_V_losses": len(rows) - len(wins) - len(ties),
        "equal_V_delta_byte_range": [
            min(r["non_value_difference_bytes"] for r in rows),
            max(r["non_value_difference_bytes"] for r in rows),
        ],
        "equal_V_p95_delta_bytes": rank95([r["non_value_difference_bytes"] for r in rows]),
        "equal_V_p95_pp": float(rank95([
            Fraction(100 * r["non_value_difference_bytes"], 1024 * r["n"])
            for r in rows
        ])),
        "fraction_of_published_value_premium_needed_for_p95_win": float(rank95(thresholds)),
    }


def run(packet):
    rows = []
    hashes = {}
    for tag in PACKETS:
        path = packet / (tag + ".json.gz")
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        data = json.loads(gzip.decompress(path.read_bytes()))
        for history in data["histories"]:
            for call in history["calls"]:
                methods = call["methods"]
                values = {}
                for name, method in methods.items():
                    for group in method["groups"]:
                        assert group["group_bytes"] == sum(group["components"].values())
                        assert group["components"]["values"] == group["read_value_bytes"]
                    values[name] = sum(g["read_value_bytes"] for g in method["groups"])
                diff = methods["regional"]["layer_bytes"] - methods["full"]["layer_bytes"]
                extra_values = values["regional"] - values["full"]
                assert extra_values > 0
                rows.append({
                    "partition": tag, "workload": history["workload"], "id": history["id"],
                    "offset": call["offset"], "n": call["n"],
                    "regional_minus_full_bytes": diff,
                    "extra_value_bytes": extra_values,
                    "non_value_difference_bytes": diff - extra_values,
                })
    by_partition_workload = {}
    for k, rs in groupby(sorted(rows, key=lambda r: (r["partition"], r["workload"])),
                         key=lambda r: (r["partition"], r["workload"])):
        by_partition_workload["/".join(k)] = summarize(list(rs))
    return {
        "source_sha256": hashes, "scope": "Both non-value bills are fixed to their published per-call decisions. The counterfactual assigns each regional invocation the published full arm's total value bytes.",
        "by_partition_workload": by_partition_workload,
        "pooled": summarize(rows), "rows": rows,
    }


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("packet", type=Path)
    args.add_argument("output", type=Path)
    opts = args.parse_args()
    doc = run(opts.packet)
    opts.output.write_text(json.dumps(doc, sort_keys=True, indent=2) + "\n")
    del doc["rows"]
    print(json.dumps(doc, indent=2))
