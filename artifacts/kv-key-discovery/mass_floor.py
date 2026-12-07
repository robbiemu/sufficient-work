#!/usr/bin/env python3
"""Oracle bounds on exact retention under simultaneous ordinary mass budgets."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import down, exp_bounds, positive_sum_bounds, scores, up
from replay_li_levels import decode


WIDTHS = (1, 2, 128)
CAPS = {"five_percent": (1, 20), "k3_mass": (1, 40), "rms_without_value_metadata": (1, 401)}
HEADS = 6
MIX = tuple(indices for count in (1, 2, 4, 6)
            for indices in itertools.combinations(range(HEADS), count))
MIN_SUBNORMAL = np.nextafter(0., 1.)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def normed_intervals(query, keys):
    lo, hi = scores(query, keys)
    shift = hi.max(axis=1, keepdims=True)
    wlo, whi = exp_bounds(down(lo - shift), up(hi - shift))
    total_lo = positive_sum_bounds(wlo)[0][:, None]
    total_hi = positive_sum_bounds(whi)[1][:, None]
    assert np.all(total_lo > 0)
    return np.maximum(0., down(wlo / total_hi)), up(whi / total_lo)


def prefix_bound(x, upper):
    """Directed enclosure for a cumulative sum of at most 32,768 masses."""
    assert x.shape[-1] <= 32768 and np.isfinite(x).all() and (x >= 0).all() and (x <= 6).all()
    computed = x.cumsum(axis=-1)
    # Each running sum incurs at most 2^15 additions. This slack exceeds
    # the corresponding relative error in either direction, including the
    # rounding below. The explicit absolute allowance covers subnormals.
    relative = 2. ** -34
    absolute = 2 ** 16 * MIN_SUBNORMAL
    if upper:
        return up(up(computed * (1. + relative)) + absolute)
    return np.maximum(0., down(down(computed * (1. - relative)) - absolute))


def width_bounds(probs_lo, probs_hi, pool, width):
    n = probs_lo.shape[1]
    region_lo = positive_sum_bounds(probs_lo[:, :pool].reshape(HEADS, -1, width))[0]
    region_hi = positive_sum_bounds(probs_hi[:, :pool].reshape(HEADS, -1, width))[1]
    orders = [np.sort(np.maximum(0., down(positive_sum_bounds(region_lo[list(indices)].T)[0]
                                         / len(indices)))) for indices in MIX]
    optimistic_mass = prefix_bound(np.stack(orders), upper=False)
    # Independent feasible ordering. Ties never depend on a true score that
    # lies outside the lower/upper mass intervals.
    greedy_order = np.argsort(region_hi.max(axis=0), kind="stable")
    feasible_mass = prefix_bound(region_hi[:, greedy_order], upper=True)
    result = {}
    for name, (a, b) in CAPS.items():
        eta_lo, eta_hi = down(a / b), up(a / b)
        by_mixture = (optimistic_mass <= eta_hi).sum(axis=1)
        winner = int(by_mixture.argmin())
        could_omit = int(by_mixture[winner])
        can_omit = int(np.all(feasible_mass <= eta_lo, axis=0).sum())
        assert 0 <= can_omit <= could_omit <= pool // width
        result[name] = {
            "necessary_exact_rows": n - could_omit * width,
            "sufficient_exact_rows": n - can_omit * width,
            "strongest_heads": MIX[winner],
            "best_single_head_rows": n - int(by_mixture[:HEADS].min()) * width,
        }
    return result


def read_cases(root, manifest):
    for prompt in manifest["prompts"]:
        for filename, expected in prompt["layer_file_sha256"].items():
            f = root / prompt["id"] / filename
            assert sha(f) == expected
            layer = int(f.stem.split("_")[-1])
            with np.load(f, allow_pickle=False) as source:
                assert source["query_positions"].tolist() == prompt["query_positions"]
                q, k = source["q"], source["k"]
            for group in range(2):
                keys = decode(k[:, group])
                for offset in manifest["primary_offsets"]:
                    pos = prompt["query_positions"][offset]
                    n = pos + 1
                    pool = (n - 64) // 128 * 128
                    query = decode(q[offset, HEADS * group:HEADS * (group + 1)])
                    lo, hi = normed_intervals(query, keys[:n])
                    cuts = {str(width): width_bounds(lo, hi, pool, width) for width in WIDTHS}
                    yield {"prompt": prompt["id"], "workload": prompt["workload"],
                           "context": prompt.get("nominal_context", 32768),
                           "layer": layer, "group": group, "position": pos,
                           "n": n, "pool": pool, "cuts": cuts}
        print(prompt["id"], flush=True)


def rank95(x):
    ranked = sorted(x)
    return ranked[(95 * len(ranked) - 1) // 100]


def summarize(rows):
    summary = {}
    for context, workload in sorted({(r["context"], r["workload"]) for r in rows}):
        cohort = [r for r in rows if (r["context"], r["workload"]) == (context, workload)]
        values = {}
        for width in WIDTHS:
            values[str(width)] = {}
            for cap in CAPS:
                tests = [(r, r["cuts"][str(width)][cap]) for r in cohort]
                values[str(width)][cap] = {
                    "p95_required": rank95(x["necessary_exact_rows"] / r["n"] for r, x in tests),
                    "p95_sufficient": rank95(x["sufficient_exact_rows"] / r["n"] for r, x in tests),
                    "number_improved_over_single_head": sum(x["necessary_exact_rows"] > x["best_single_head_rows"]
                                                           for r, x in tests),
                }
        summary[f"{context}_{workload}"] = {"calls": len(cohort), "widths": values}
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("captures", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    fixture = np.tile(np.array([1., 0.])[:, None], (1, 3)).ravel()
    assert np.all(prefix_bound(fixture, False) <= fixture.cumsum())
    assert np.all(prefix_bound(fixture, True) >= fixture.cumsum())
    rows = list(read_cases(args.captures, json.loads(args.manifest.read_bytes())))
    receipt = {"manifest_sha256": sha(args.manifest), "source_sha256": sha(Path(__file__)),
               "numpy": np.__version__, "summary": summarize(rows), "rows": rows}
    args.output.write_text(json.dumps(receipt, separators=(",", ":"), allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
