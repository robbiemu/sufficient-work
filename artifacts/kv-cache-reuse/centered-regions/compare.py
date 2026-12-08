"""Compare the whole-region reader with paid key planes on matched layer calls."""
import argparse
import json
from fractions import Fraction
from pathlib import Path
from statistics import median

from summarize import load, p95


def percent(value):
    return 100 * float(value)


def compare(rows, candidate, control):
    deltas = [row[candidate] - row[control] for row in rows]
    dense = [row["dense"] for row in rows]
    return dict(calls=len(rows), wins=sum(delta < 0 for delta in deltas),
                ties=deltas.count(0), total_delta_bytes=sum(deltas),
                median_delta_bytes=median(deltas), p95_delta_bytes=p95(deltas),
                paired_p95_pp=percent(p95(Fraction(delta, cost) for delta, cost in zip(deltas, dense))),
                candidate_p95_pct=percent(p95(Fraction(row[candidate], row["dense"]) for row in rows)),
                control_p95_pct=percent(p95(Fraction(row[control], row["dense"]) for row in rows)))


def summarize(regional_path, composed_path):
    regional, r_hash = load(regional_path)
    composed, c_hash = load(composed_path)
    assert regional["manifest_sha256"] == composed["manifest_sha256"]
    indexed = {history["id"]: history for history in regional["histories"]}
    assert set(indexed) == {history["id"] for history in composed["histories"]}
    rows = []
    for history in composed["histories"]:
        region = indexed[history["id"]]
        assert history["store_sha256"] == region["store_sha256"]
        calls = {c["offset"]: c for c in region["calls"]}
        assert set(calls) == {c["offset"] for c in history["calls"]}
        for comp in history["calls"]:
            call = calls[comp["offset"]]
            assert call["n"] == comp["n"]
            value = dict(workload=history["workload"], id=history["id"], offset=comp["offset"],
                         dense=1024 * comp["n"], regional=call["methods"]["joint"]["layer_bytes"],
                         packed=call["methods"]["full"]["layer_bytes"], full_legacy=comp["old_full"],
                         staged_legacy=comp["old_staged"], full_centered=comp["methods"]["full"]["layer_bytes"],
                         staged_centered=comp["methods"]["staged"]["layer_bytes"])
            value["cheapest_exact_keys"] = min(value[k] for k in ("packed", "full_legacy", "full_centered"))
            rows.append(value)
    panels = {"all": rows}
    for row in rows:
        panels.setdefault(row["workload"], []).append(row)
        context = row["id"].rsplit("-", 1)[-1]
        panels.setdefault(f"{row['workload']}-{context}", []).append(row)
    comparisons = [
        ("regional", "packed"),
        ("regional", "cheapest_exact_keys"),
        ("staged_legacy", "full_legacy"),
        ("staged_centered", "full_centered"),
        ("staged_centered", "cheapest_exact_keys"),
        ("staged_centered", "staged_legacy"),
    ]
    stats = {name: {f"{a}_vs_{b}": compare(panel, a, b) for a, b in comparisons}
             for name, panel in panels.items()}
    return dict(regional_sha256=r_hash, composition_sha256=c_hash,
                manifest_sha256=regional["manifest_sha256"], comparisons=stats, calls=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("regional", type=Path)
    parser.add_argument("composed", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    summary = summarize(args.regional, args.composed)
    args.output.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
