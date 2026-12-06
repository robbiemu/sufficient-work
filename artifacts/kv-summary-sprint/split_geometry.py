"""Compare paid unions of BF16 key boxes with the matched Eq. 4 stop."""
import argparse
from copy import copy
import json
from math import sqrt
from pathlib import Path
from statistics import median
from unittest.mock import patch

import numpy as np

import policy_replay_v2 as policy


def make_boxes(group, prefix, leaf_rows, balanced):
    keys = group.keys[:prefix]
    lows, highs, first = [], [], []
    for page in np.array_split(keys, np.arange(policy.rekv.PAGE, prefix, policy.rekv.PAGE)):
        if balanced:
            axis = int(np.argmax(np.ptp(page, axis=0)))
            page = page[np.argsort(page[:, axis], kind="stable")]
        first.append(len(lows))
        starts = np.arange(0, len(page), leaf_rows)
        lows.extend(np.minimum.reduceat(page, starts, axis=0))
        highs.extend(np.maximum.reduceat(page, starts, axis=0))
    return np.asarray(lows), np.asarray(highs), np.asarray(first)


def joined_geometry(group, prefix, leaf_rows, balanced):
    lo, hi, first = make_boxes(group, prefix, leaf_rows, balanced)
    q = group.q
    qplus, qminus = np.maximum(q, 0.), np.minimum(q, 0.)
    scale = 1 / sqrt(q.shape[1])
    nominal_lo = np.minimum.reduceat((qplus @ lo.T + qminus @ hi.T) * scale, first, axis=1)
    nominal_hi = np.maximum.reduceat((qplus @ hi.T + qminus @ lo.T) * scale, first, axis=1)
    left, right = policy.rekv.box_scores(q, lo, hi)
    left = tuple(np.minimum.reduceat(a, first, axis=1) for a in left)
    right = tuple(np.maximum.reduceat(a, first, axis=1) for a in right)

    def nominal(header, q, ids, mean_scores=None):
        if mean_scores is None:
            mean_scores = (q @ header.key[ids].T) * scale
        return mean_scores, np.maximum(0., np.maximum(nominal_hi[:, ids] - mean_scores,
                                                       mean_scores - nominal_lo[:, ids]))

    def directed(q, key_minimum, key_maximum):
        return left, right

    tight = copy(group)
    with patch.object(policy.rekv, "nominal_geometry", nominal), patch.object(policy.rekv, "box_scores", directed):
        tight.coeff, shift, tight.exponent = policy.rekv.make_terms(group.header, q, group.keys[prefix:], group.vhi)
    assert np.array_equal(shift, group.shift)
    tight.initial = policy.rekv.exact_sum(tight.coeff, tight.exponent)
    extra_bytes = 4 * group.width * (len(lo) - group.npages)
    return tight, extra_bytes


def case(label, group, prefix):
    dense_bytes = len(group.keys) * 4 * group.width
    record = {"identity": label, "dense_bytes": dense_bytes, "methods": {}}
    fixed, _, initial_order = policy.run_policy(group, "fixed")
    record["methods"]["original"] = {
        "opened_pages": fixed["opened_blocks"],
        "raw_bytes": fixed["ledger"]["raw_bf16_bytes"],
        "traffic_bytes": fixed["traffic_bytes"],
        "extra_bytes": 0,
    }
    for leaf_rows, balanced in ((16, False), (8, False), (4, False), (8, True), (4, True)):
        tight, extra_bytes = joined_geometry(group, prefix, leaf_rows, balanced)
        for mode, order in (("original-order", initial_order), ("rerank", None)):
            got, _, _ = policy.run_policy(tight, "fixed", forced_initial_order=order)
            key = f'{"balanced" if balanced else "sequential"}-{leaf_rows}/{mode}'
            record["methods"][key] = {
                "opened_pages": got["opened_blocks"],
                "raw_bytes": got["ledger"]["raw_bf16_bytes"],
                "traffic_bytes": got["traffic_bytes"] + extra_bytes,
                "extra_bytes": extra_bytes,
            }
    return record


def summarize(rows):
    results = {}
    for cohort in ("pg19", "ruler", "all"):
        eligible = [row for row in rows if cohort == "all" or row["identity"]["workload"] == cohort]
        if not eligible:
            continue
        results[cohort] = {}
        dense = sum(r["dense_bytes"] for r in eligible)
        for mode in eligible[0]["methods"]:
            selected = [r["methods"][mode] for r in eligible]
            results[cohort][mode] = {
                "groups": len(selected),
                "raw_percent": 100*sum(x["raw_bytes"] for x in selected)/dense,
                "traffic_percent": 100*sum(x["traffic_bytes"] for x in selected)/dense,
                "extra_header_percent": 100*sum(x["extra_bytes"] for x in selected)/dense,
                "median_opened_pages": median(x["opened_pages"] for x in selected),
                "groups_below_dense_bytes": sum(x["traffic_bytes"] < r["dense_bytes"]
                                                for x, r in zip(selected, eligible)),
                "groups_below_original_bytes": sum(x["traffic_bytes"] < r["methods"]["original"]["traffic_bytes"]
                                                   for x, r in zip(selected, eligible)),
            }
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, default=policy.REPO / "artifacts/kv_decoder_fresh_continuation_manifest.json")
    parser.add_argument("--captures", type=Path, default=policy.CAPTURES)
    parser.add_argument("--prompt", default="")
    parser.add_argument("--layers", type=int, nargs="+", default=(0,13,27))
    parser.add_argument("--groups", type=int, nargs="+", default=(0,1))
    parser.add_argument("--slots", type=int, nargs="+", default=(0,1,2,3))
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    rows = [case(label, group, prefill) for label, group, prefill in policy.decoder_jobs(args)]
    args.result.write_text(json.dumps({"summary": summarize(rows), "rows": rows}, indent=2) + "\n")
