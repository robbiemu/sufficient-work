"""Join matched warm-query read ledgers for a three-layer development diagnostic."""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import gzip
import json
import math


PACKET = Path(__file__).resolve().parent
LAYERS = (0, 13, 27)
JOINT = "layer0/greedy-joint.json"
SELECTIVE = "coded-projection-deflate.json.gz"
FULL = "projection/coded-value-stream.json.gz"


def load(name):
    with (gzip.open(PACKET / name, "rt") if name.endswith(".gz") else (PACKET / name).open()) as stream:
        return json.load(stream)


def key(row):
    return row["prompt"], row["offset"], row["layer"], row["group"]


def p95(values):
    return sorted(values)[math.ceil(.95 * len(values)) - 1]


def main():
    full_rows = load(FULL)["rows"]
    full = {key(row): row["key_bytes"] + row["value_bytes"] for row in full_rows}
    assert len(full) == len(full_rows)
    selective = {}
    for row in load(SELECTIVE)["rows"]:
        item = key(row)
        assert row["full_coded"] == full[item]
        case = (row["mode"], item)
        assert case not in selective
        selective[case] = row

    ledgers = defaultdict(list)
    for prompt, trace in load(JOINT)["traces"].items():
        for call in trace["calls"]:
            offset = call["offset"]
            if offset == 0:
                continue
            items = [(prompt, offset, layer, group) for layer in LAYERS for group in (0, 1)]
            dense = len(LAYERS) * call["dense_bf16_bytes"]
            exact_first = call["bounded_joint_exact_bytes"]
            full_last = sum(full[item] for item in items if item[2] == 27)
            row = {"dense": dense, "full": sum(full[item] for item in items)}
            for mode in ("shared", "static"):
                middle = [selective[mode, item] for item in items if item[2] == 13]
                assert all(entry["position"] == call["position"] and not entry["fallback"] for entry in middle)
                assert all(entry["n"] * 1024 == call["dense_bf16_bytes"] for entry in middle)
                row[mode] = exact_first + sum(entry["total"] for entry in middle) + full_last
            ledgers[prompt.split("-")[0]].append(row)

    results = {}
    for workload, rows in ledgers.items():
        assert len(rows) == 30
        results[workload] = {"queries": len(rows)}
        for mode in ("full", "shared", "static"):
            results[workload][mode] = {
                "p95_fraction_dense": p95([row[mode] / row["dense"] for row in rows]),
                "paired_p95_delta_fraction_dense": p95([(row[mode] - row["full"]) / row["dense"] for row in rows]),
                "strict_wins_vs_full": sum(row[mode] < row["full"] for row in rows),
            }
    print(json.dumps({
        "input_sha256": {name: sha256((PACKET / name).read_bytes()).hexdigest() for name in (JOINT, SELECTIVE, FULL)},
        "layers": LAYERS,
        "workloads": results,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
