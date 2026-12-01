#!/usr/bin/env python3
"""Diagnose an optimistic page-count floor for RefineKV's aggregate Eq. 4 bound."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import json
import math
from pathlib import Path

import numpy as np

from kv_trace_provenance import prompt_layer_hashes, verified_layer
from replay_kv_capped_staging import ARTIFACTS, cases, fixed_rows
from replay_kv_decoder_headroom import expand_bf16


PAGE = 32
TARGET = 0.05


def after_largest_removed(log_coefficient):
    """Column k is the log sum of the smallest P-k nonnegative coefficients."""
    reverse_prefix = np.logaddexp.accumulate(np.sort(log_coefficient, axis=1), axis=1)[:, ::-1]
    return np.column_stack((reverse_prefix, np.full(len(log_coefficient), -np.inf)))


def floor_curve(log_mass, log_margin, log_distortion, log_tail, log_increment):
    closing_mass = np.logaddexp(np.logaddexp.reduce(log_mass, axis=1), log_tail)
    gain = np.logaddexp.accumulate(-np.sort(-log_increment, axis=1), axis=1)
    gain = np.column_stack((np.full(len(log_increment), -np.inf), gain))
    bound_z = np.logaddexp(closing_mass[:, None], gain)
    remaining_margin = after_largest_removed(log_margin)
    mass_term = np.exp(remaining_margin - np.logaddexp(bound_z, remaining_margin))
    return 2 * (mass_term + np.exp(after_largest_removed(log_distortion) - bound_z))

def fixture():
    rng = np.random.default_rng(2402)
    mass = rng.uniform(.125, 2, (3, 5))
    margin = rng.uniform(0, 3, (3, 5))
    distortion = rng.uniform(0, 3, (3, 5))
    tail = rng.uniform(.05, .75, 3)
    realized = margin * rng.uniform(0, 1, (3, 5))
    curves = [floor_curve(*(np.log(a) for a in (mass, margin, distortion, tail, x)))
              for x in (margin, realized)]
    tested = 0
    for size in range(6):
        for selected in combinations(range(5), size):
            remaining = np.ones(5, dtype=bool)
            remaining[list(selected)] = False
            z = mass.sum(axis=1) + tail + realized[:, ~remaining].sum(axis=1)
            error = 2 * (1 - z / (z + margin[:, remaining].sum(axis=1))
                         + distortion[:, remaining].sum(axis=1) / z)
            if any(np.any(floor[:, size] - error > 1e-13) for floor in curves):
                raise ArithmeticError("floor overstates an achievable mixed-state certificate")
            tested += 1
    return tested


def profile(query, keys, values, prefill):
    starts = np.arange(0, prefill, PAGE)
    counts = np.diff(np.r_[starts, prefill])
    history = keys[:prefill]
    means = np.add.reduceat(history, starts, axis=0) / counts[:, None]
    lower = np.minimum.reduceat(history, starts, axis=0)
    upper = np.maximum.reduceat(history, starts, axis=0)
    scale = np.sqrt(keys.shape[-1])
    logits = query @ keys.T / scale
    shift = logits.max(axis=1, keepdims=True)
    logits -= shift
    centroids = query @ means.T / scale - shift
    log_mass = np.log(counts) + centroids
    log_tail = np.logaddexp.reduce(logits[:, prefill:], axis=1)
    log_actual = np.logaddexp.reduceat(logits[:, :prefill], starts, axis=1)

    norms = np.linalg.norm(values, axis=1)
    local_norms = np.maximum.reduceat(norms[:prefill], starts)
    norm_scale = norms.max()
    pos, neg = np.maximum(query, 0.), np.minimum(query, 0.)
    box_lo = (pos @ lower.T + neg @ upper.T) / scale - shift
    box_hi = (pos @ upper.T + neg @ lower.T) / scale - shift
    box = np.maximum(centroids - box_lo, box_hi - centroids)
    exact = np.maximum.reduceat(
        np.abs(logits[:, :prefill] - np.repeat(centroids, counts, axis=1)), starts, axis=1)
    if np.any(box + 1e-12 < exact):
        raise ArithmeticError("coordinate box did not cover exact within-page deviations")

    results = {}
    for name, width in (("box", box), ("true_deviation", exact)):
        # cosh(x) - 1 = exp(x) * (1 - exp(-x))**2 / 2.
        with np.errstate(divide="ignore"):
            log_margin = log_mass + width - np.log(2) + 2 * np.log(-np.expm1(-width))
            log_distortion = log_mass + np.log(local_norms / norm_scale) + np.log(np.tanh(.5 * width))
            log_increment = log_actual + np.log(-np.expm1(np.minimum(0., log_mass - log_actual)))
        if np.any(log_actual > np.logaddexp(log_mass, log_margin) + 1e-12):
            raise ArithmeticError("the exact page mass violates the chord bound")
        for method, gains in (("optimistic", log_margin), ("true_mass_gain", log_increment)):
            floor = floor_curve(log_mass, log_margin, log_distortion, log_tail, gains).max(axis=0)
            first, = np.flatnonzero(floor <= TARGET)[:1]
            results[f"{name}/{method}"] = int(first)
    return results


def inspect(task):
    stream, rows, args = task
    cohort, prompt, layer = stream
    root = {"original": args.traces, "follow-up": args.follow_up, "ladder": args.ladder}[cohort]
    folder = root / prompt
    meta = json.loads((folder / "prompt.json").read_text())
    pinned = cases(args.artifacts, cohort)
    hashes = prompt_layer_hashes(folder, meta, pinned)
    path = folder / f"layer_{int(layer):02d}.npz"
    with verified_layer(path, hashes) as capture:
        keys, values, query, positions = (capture[n] for n in ("k", "v", "q", "query_positions"))
    if positions.tolist() != pinned[prompt]["query_positions"] or meta["id"] != prompt:
        raise ValueError("the chosen prompt does not match its published positions")
    prefill = int(positions[0])
    output = []
    for identity in rows:
        p, g = int(identity[4]), int(identity[5])
        slot = positions.tolist().index(p)
        args_ = (expand_bf16(query[slot, 6*g:6*g+6]),
                 expand_bf16(keys[:p+1, g]), expand_bf16(values[:p+1, g]))
        stats = profile(*args_, prefill)
        output.append({"identity": identity, "context": meta.get("nominal_context_length", 16384),
                       "source_layer_sha256": hashes[path.name],
                       "prefill_pages": (prefill + PAGE - 1) // PAGE,
                       "shortest_page_rows": prefill % PAGE or PAGE,
                       "historical_tail_rows": p - prefill,
                       "least_possible_open_pages_by_bound": stats})
    return output


def nearest_rank(values, frac=.95):
    return sorted(values)[math.ceil(len(values)*frac) - 1]


def summarize(rows):
    cells = defaultdict(list)
    for row in rows:
        cells[row["context"], row["identity"][1]].append(row)
    summary = {}
    for (ctx, workload), cell in sorted(cells.items()):
        names = cell[0]["least_possible_open_pages_by_bound"]
        stats = {}
        for name in names:
            opened = [r["least_possible_open_pages_by_bound"][name] for r in cell]
            fractions = [(PAGE*k - (PAGE - r["shortest_page_rows"])*bool(k) + r["historical_tail_rows"])
                         / int(r["identity"][4]) for k, r in zip(opened, cell, strict=True)]
            stats[name] = {
                "p95_raw_fraction_floor": nearest_rank(fractions),
                "median_raw_fraction_floor": nearest_rank(fractions, .5),
                "groups_needing_all_pages": sum(k == r["prefill_pages"] for k, r in zip(opened, cell)),
            }
        summary[f"{ctx}/{workload}"] = {"groups": len(cell), "metrics": stats}
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("traces", "follow-up", "ladder", "output"):
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    p.add_argument("--workers", default=2, type=int)
    p.set_defaults(scope="ladder", audit_per_prompt=0, limit=None)
    args = p.parse_args()
    jobs, _ = fixed_rows(args)
    groups = defaultdict(list)
    for key, (root, _, _) in sorted(jobs.items()):
        groups[root, key[2], key[3]].append(key)
    tested = fixture()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = [row for batch in pool.map(inspect, [(s, r, args) for s, r in sorted(groups.items())]) for row in batch]
    if len(rows) != 672 or {tuple(r["identity"]) for r in rows} != jobs.keys():
        raise ArithmeticError("diagnostic did not reproduce the pinned 672-query ladder")
    data = {"scope": "binary64 diagnostic of the exact-centroid Eq. 4 certificate with the paper's box, "
                     "a short final prompt page, and an exact suffix. "
                     "Each head can optimistically choose separate sets for the mass and distortion terms.",
            "subset_fixture_cases": tested, "page": PAGE, "tolerance": TARGET,
            "summary": summarize(rows), "groups": rows}
    args.output.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
