"""Reprice the fixed methods and the earlier layer choices on the two new bursts.

Use the per-reader resource receipts for query costs and the per-layer publication
bills for builds. Check against both the wide call table and the aggregate ledger.
This is descriptive. The methods were registered, the tail statistics were not.
"""
from collections import Counter
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1] / "li-k-search" / "seal-boundary"
POSITIONS = (*range(16439, 16455), *range(16567, 16583))
LAYERS = (0, 13, 27)
REQUESTS = ("mass_1_over_40", "RMS_value")
APPEND = "append_complete_blocks"
FROZEN = "preselected_layer_route"
ROUTE = {0: "cap8", 13: APPEND, 27: "quadratic"}
LABELS = {
    "cap8": "Eight-bit cap",
    "quadratic": "Four-bit quadratic",
    APPEND: "Append full K",
    "whole_prefix_seven": "Rebuild full K",
    "raw_K": "Raw full K",
    FROZEN: "Earlier layer choices",
}
FIXED = tuple(k for k in LABELS if k != FROZEN)


def rows(name):
    with (STUDY / name).open(newline="") as stream:
        yield from csv.DictReader(stream)


def p95(seq):
    return sorted(seq)[(95 * len(seq) + 99) // 100 - 1]


def compute():
    if not __debug__:
        raise RuntimeError("run with Python assertions enabled")
    prices = {}
    for row in rows("resources.csv"):
        key = row["criterion"], int(row["position"]), int(row["layer"]), row["method"]
        assert key not in prices and row["status"] == "issued"
        prices[key] = int(row["cold_backing_B"])
    assert len(prices) == len(REQUESTS) * len(POSITIONS) * len(LAYERS) * len(FIXED)
    wide = Counter()
    for row in rows("calls.csv"):
        point = row["criterion"], int(row["position"]), int(row["layer"])
        wide[point] += 1
        for method in FIXED:
            assert prices[(*point, method)] == int(row[method])
    assert wide == Counter((r, p, l) for r in REQUESTS for p in POSITIONS for l in LAYERS)
    life = {}
    for row in rows("lifecycle.csv"):
        if row["phase"] == "new_32":
            key = row["criterion"], row["layer"], row["method"]
            assert key not in life and int(row["count"]) == 32 and int(row["last_position"]) == 16582
            life[key] = row

    control = json.loads((HERE / "cold_tail.json").read_text())
    result = {}
    for request in REQUESTS:
        result[request] = {}
        for method in LABELS:
            route = ROUTE if method == FROZEN else dict.fromkeys(LAYERS, method)
            query = {(p, l): prices[request, p, l, route[l]] for p in POSITIONS for l in LAYERS}
            sums = [sum(query[p, l] for l in LAYERS) for p in POSITIONS]
            base = [sum(prices[request, p, l, APPEND] for l in LAYERS) for p in POSITIONS]
            build = sum(int(life[request, str(l), route[l]]["build_B"]) for l in LAYERS)
            total = build + sum(sums)
            common = len(LAYERS) * ((POSITIONS[-1] + 1) * 512 + len(POSITIONS) * 1536)
            bill = life[request, "all", method]
            assert sum(sums) == int(bill["cold_sum_B"]) and build == int(bill["build_B"])
            assert total == int(bill["build_plus_cold_B"])
            assert total + common == int(bill["including_common_B"])
            layer_tail, position_tail = p95(query.values()), p95(sums)
            wins = sum(x < y for x, y in zip(sums, base, strict=True))
            if method in ("cap8", APPEND):
                field = "cap8_p95_B" if method == "cap8" else "append_p95_B"
                assert layer_tail == control[request]["layer_calls"][field]
                assert position_tail == control[request]["three_layers_per_position"][field]
            result[request][method] = (total + common, layer_tail, position_tail, wins)
    return result


def table():
    lines = [
        "| Request | Reader | Lifetime B with common traffic | Layer p95 B | Position p95 B | Positions below append |",
        "| --- | --- | ---: | ---: | ---: | ---: |",
    ]
    for request, group in compute().items():
        label = "Mass" if request == REQUESTS[0] else "RMS"
        for method, (total, layer, position, wins) in group.items():
            last = "—" if method == APPEND else f"{wins}/32"
            lines.append(f"| {label} | {LABELS[method]} | {total:,} | {layer:,} | {position:,} | {last} |")
    return "\n".join(lines)


if __name__ == "__main__":
    print(table())
