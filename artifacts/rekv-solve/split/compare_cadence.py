"""Select checkpoint schedules on development and compare the final receipts."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

from summarize_compact import dense_cost, p95, policy_cost, read_rows, workload


def batch(name):
    return int(name.rsplit(":", 1)[-1]) if ":" in name else 8


def partition(rows, features):
    classes = defaultdict(list)
    for row in rows:
        labels = {"workload": workload(row), "layer": row["id"][1]}
        classes[tuple(labels[k] for k in features)].append(row)
    return classes


def choose(policies, rows, waive=False):
    return min(policies, key=lambda p: (sum(policy_cost(r, p, waive) for r in rows), p))


def evaluation(calibration, final, adaptive, fixed, features, waive):
    dev=partition(calibration, features)
    test=partition(final, features)
    ar, fr, aw, fw = [], [], [], []
    trained = {}
    for category, rows in sorted(test.items()):
        a = choose(adaptive, dev[category])
        f = choose(fixed, dev[category], waive)
        fitted = {"adaptive": a, "fixed": f}
        fitted["adaptive_bytes"] = sum(policy_cost(r, a) for r in rows)
        fitted["fixed_bytes"] = sum(policy_cost(r, f, waive) for r in rows)
        trained[str(category)] = fitted
        for row in rows:
            pa, pf = policy_cost(row, a), policy_cost(row, f, waive)
            ar.append(pa)
            fr.append(pf)
            aw.append(pa / dense_cost(row))
            fw.append(pf / dense_cost(row))
    measured = choose(fixed, final, waive)
    total = sum(policy_cost(row, measured, waive) for row in final)
    return {
        "adaptive_bytes": sum(ar),
        "fixed_bytes": sum(fr),
        "fixed_bytes_minus_adaptive": sum(fr) - sum(ar),
        "adaptive_p95_of_packed_dense": p95(aw),
        "fixed_p95_of_packed_dense": p95(fw),
        "trained_selection_by_group": trained,
        "measured_best_single_fixed": measured,
        "measured_best_single_fixed_bytes": total,
        "measured_best_single_fixed_bytes_minus_adaptive": total - sum(ar),
    }


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("calibration", type=Path)
    parser.add_argument("final", type=Path)
    args=parser.parse_args()
    calibration, final = read_rows(args.calibration), read_rows(args.final)
    available = set(calibration[0]["pol"]) & set(final[0]["pol"])
    adaptive = sorted(p for p in available if p.startswith("lpa"))
    fixed = sorted(p for p in available if p.startswith(("lpv", "lps", "lpw")))
    result = {}
    for width in (4, 8, 16, 32, 64, 128, None):
        a = [p for p in adaptive if width is None or batch(p) == width]
        f = [p for p in fixed if width is None or batch(p) == width]
        options = {}
        for waiver in (True, False):
            for features in ((), ("layer",), ("workload",), ("workload", "layer")):
                key = ("waive" if waiver else "charge") + "/" + ("+".join(features) or "all")
                options[key] = evaluation(calibration, final, a, f, features, waiver)
        result[str(width or "all")] = options
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__=="__main__":
    main()
