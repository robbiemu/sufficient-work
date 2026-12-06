"""Independent line charges and fixed-order portfolio for the directional replay."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
import gzip
import json

import numpy as np


PRIMARY = "QU_50_0_2"
MATCHED = "VU_50_0_2"


def load(path):
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt") as lines:
        return [json.loads(l) for l in lines]


def align(n):
    return ((n + 127) // 128) * 128


def terms(row, record):
    sidecar = row["common"]
    extra = record[9]
    pages = sidecar["regular_pages"] + sidecar["coarse_pages"]
    categories = {
        "sidecar": sidecar["side"] + sidecar["header"],
        "exact": sidecar["suffix"] + 16384 * record[1],
        "tape": 48 * pages * (1 + int(record[1] > 0 or not extra["prepared"])),
        "state": 8192 * (sidecar["initial_folds"] + record[2] + record[4]),
        "candidate": 64 * (extra.get("cand_read", 0) + extra.get("cand_write", 0)),
        "ranks": 48 * pages * (extra.get("reranks", 0) + extra.get("rebuilds", 0)),
        "completion": extra["dense_completion"],
        "append": sidecar["append"],
        "output": sidecar["output"],
    }
    assert sum(categories.values()) == record[0]
    wave_lengths = [len(wave[0]) for wave in record[10]] if len(record) > 10 else []
    assert sum(wave_lengths) == record[1]
    categories["plan_staging"] = 2 * sum(align(4 * count) for count in wave_lengths)
    categories["query_input"] = 1536
    return categories


def workload(row):
    return row["id"][0].split("-")[0]


def dense_for(row, prices):
    paid = prices.get(tuple(row["id"]))
    if paid:
        assert all(row[k] == paid[k] for k in ("sha", "n"))
        return paid["dense_charged"]
    return row["dense"] + 1536


def per_query_charge(row, name, waive_fixed=False):
    c = terms(row, row["pol"][name])
    # Fixed forecast builders already get their extra arithmetic and
    # predictor reads waived by the reader. Waive plan staging too as a
    # separate sensitivity. Exact suffix and state stay charged.
    if waive_fixed and name[0] in ("F", "O", "V"):
        c["plan_staging"] = 0
    return sum(c.values())


def close_epoch(row, epoch_length):
    layout = row["common"]
    prefill = layout["prefill_read"] + layout["prefill_write"]
    # Deferred suffix becomes new sealed pages at an epoch boundary.
    # Allow two complete raw reads plus both encodings for a rolling L27
    # tier and two extra 640 B header transfers. L0 needs one format only.
    regular = 7296 if row["id"][1] == 0 else 6784
    new_page_bytes = 16384 + regular + 2 * 640
    if row["id"][1] == 27:
        new_page_bytes += 16384 + 4480
    return (prefill + epoch_length - 1) // epoch_length, (new_page_bytes + 31) // 32


def distance_summary(values, dense):
    return {"sum_bytes": int(sum(values)), "p95_of_packed_dense": float(np.quantile(values / dense, .95)),
            "worst_ratio": float(np.max(values / dense)), "strict_dense_wins": int(sum(values < dense))}


def compare(rows, prices, epoch, free=None, waive=False):
    dense = np.array([dense_for(row, prices) for row in rows])
    charges = Counter()
    for row in rows:
        charges.update(terms(row, row["pol"][PRIMARY]))
    prefill, seal = map(np.asarray, zip(*(close_epoch(r, epoch) for r in rows)))
    adaptive = np.array([per_query_charge(row, PRIMARY) for row in rows])
    fixed = {
        name: np.array([per_query_charge(row, name, waive) for row in rows])
        for name in rows[0]["pol"] if name[0] in ("F", "V", "O")
    }
    if free:
        assert [tuple(r["id"]) for r in rows] == [tuple(r["id"]) for r in free]
        for name in free[0]["pol"]:
            fixed[name + "/free-prefix"] = np.array([per_query_charge(r, name, waive) for r in free])
    winner = min(fixed, key=lambda name: (fixed[name].sum(), name))
    floor = np.min(np.stack(list(fixed.values())), axis=0)
    portfolio = {}
    for i, row in enumerate(rows):
        key = (workload(row), *row["id"][1:3])
        portfolio.setdefault(key, []).append(i)
    stratified = sum(min(values[index].sum() for values in fixed.values()) for index in portfolio.values())
    by_prompt = defaultdict(int)
    for row, diff in zip(rows, fixed[winner] - adaptive):
        by_prompt[row["id"][0]] += int(diff)
    delta = np.array(list(by_prompt.values()))
    boot = np.random.default_rng(247).choice(delta, (10000,len(delta))).sum(1)
    effects = [row["pol"][PRIMARY][7] != row["pol"][MATCHED][7] for row in rows]
    return {
        "groups": len(rows),
        "adaptive": distance_summary(adaptive, dense),
        "steady_with_future_seals": distance_summary(adaptive + seal, dense),
        "with_prefill_and_seals": distance_summary(adaptive + prefill + seal, dense),
        "base_categories": dict(charges),
        "dense": int(sum(dense)),
        "fixed_policies": len(fixed),
        "strongest_fixed": winner,
        "strongest_fixed_bytes": int(fixed[winner].sum()),
        "adaptive_saving": int(fixed[winner].sum() - adaptive.sum()),
        "by_prompt_saving": dict(by_prompt),
        "prompt_bootstrap_95_pct_bytes": np.quantile(boot, [.025,.975]).tolist(),
        "matched_saving": int(fixed[MATCHED].sum() - adaptive.sum()),
        "different_final_sets_from_matched": int(sum(effects)),
        "conditional_static_saving": int(stratified - adaptive.sum()),
        "hindsight_per_group_saving": int(sum(floor) - adaptive.sum()),
        "actual_bound_max": max(row["pol"][PRIMARY][6] for row in rows),
        "fallbacks": sum(row["pol"][PRIMARY][8] for row in rows),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--free", type=Path)
    parser.add_argument("--prices", type=Path)
    parser.add_argument("--resident", type=Path)
    parser.add_argument("--epoch", type=int, default=64)
    args=parser.parse_args()
    rows=load(args.receipt)
    assert len(rows)==128 and len({tuple(r["id"]) for r in rows})==len(rows)
    free = {tuple(row["id"]):row for row in load(args.free)} if args.free else None
    if args.resident:
        versions = {tuple(row["id"]):row for row in load(args.resident)}
        assert len(versions) == len(rows) and free is not None
        for row in rows:
            other = versions[tuple(row["id"])]
            assert other["sha"] == row["sha"] and other["common"] == row["common"]
            row["pol"][PRIMARY] = other["pol"][PRIMARY]
    prices = {tuple(row["id"]):row for row in load(args.prices)} if args.prices else {}
    output={}
    for tag,subset in (("all",rows),("pg19",[r for r in rows if workload(r)=="pg19"]),
                       ("ruler",[r for r in rows if workload(r)=="ruler"])):
        paired = [free[tuple(row["id"])] for row in subset] if free else None
        output[tag] = {
            "state_and_staging": compare(subset, prices, args.epoch, paired, False),
            "waive_fixed_selection": compare(subset, prices, args.epoch, paired, True),
        }
    print(json.dumps(output,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
