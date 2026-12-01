#!/usr/bin/env python3
"""Resolve the six exceptions to the RefineKV box floor by subset enumeration.

From the repository root, run:
    python scripts/audit_kv_refinekv_order_floor.py --ladder TRACE_ROOT

The exact-centroid Eq. 4 bound decreases under expansion. A page whose bound
alone exceeds the target when every other page is open must therefore open.
Enumerating every subset of the other pages gives the optimum for this
certificate and partition. All numerical comparisons here use binary64.
"""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from kv_trace_provenance import prompt_layer_hashes, verified_layer
from probe_kv_refinekv_order_floor import ARTIFACTS, PAGE, TARGET, cases, fixed_rows
from replay_kv_decoder_headroom import expand_bf16


METHOD = "box/true_mass_gain"


def normalized_terms(query, keys, values, prefill):
    """Normalize page gains, chord margins and value terms by the full true mass."""
    starts = np.arange(0, prefill, PAGE)
    counts = np.diff(np.r_[starts, prefill])
    stored = keys[:prefill]
    center = np.add.reduceat(stored, starts, axis=0) / counts[:, None]
    lower = np.minimum.reduceat(stored, starts, axis=0)
    upper = np.maximum.reduceat(stored, starts, axis=0)
    scale = np.sqrt(keys.shape[-1])
    logits = query @ keys.T / scale
    shift = logits.max(axis=1, keepdims=True)
    weights = np.exp(logits - shift)
    total = weights.sum(axis=1, keepdims=True)
    mean_score = query @ center.T / scale - shift
    log_a = mean_score + np.log(counts)
    gain = (np.add.reduceat(weights[:, :prefill], starts, axis=1) - np.exp(log_a)) / total
    positive, negative = np.maximum(query, 0.), np.minimum(query, 0.)
    low = (positive @ lower.T + negative @ upper.T) / scale - shift
    high = (positive @ upper.T + negative @ lower.T) / scale - shift
    width = np.maximum(high - mean_score, mean_score - low)
    log_share = log_a - np.log(total)
    with np.errstate(divide="ignore"):
        log_margin = log_share + width + 2 * np.log(-np.expm1(-width)) - np.log(2.)
    norms = np.linalg.norm(values, axis=1)
    local = np.maximum.reduceat(norms[:prefill], starts) / norms.max()
    distortion = np.exp(log_share) * local * np.tanh(width / 2)
    return counts, gain, log_margin, distortion


def enumerate_closed(counts, gain, log_margin, distortion):
    # With just C closed, Z_mixed/Z_full = 1 - gain_C. Use the log margin
    # until the singleton test has removed pages with very large box widths.
    singleton = (2 * (np.exp(-np.logaddexp(0., np.log1p(-gain) - log_margin))
                      + distortion / (1. - gain))).max(axis=0)
    if not np.isfinite(singleton).all():
        raise ArithmeticError("nonfinite singleton bound")
    pages = np.flatnonzero(singleton <= TARGET)
    # Every excluded subset contains a failing singleton. Its bound is at
    # least that singleton's, so this also accounts for the nearest failure.
    closest_fail = singleton[singleton > TARGET].min(initial=np.inf)
    closest_pass = 0.
    min_bound = np.inf
    best_pages = []
    most_closed_rows = -1
    passing_count = 0
    subsets = 1 << len(pages)
    if len(pages) >= 64:
        raise ValueError("subset masks exceed uint64 on this panel")
    gains = gain[:, pages].T
    margins = np.exp(log_margin[:, pages]).T
    distortions = distortion[:, pages].T
    bits = np.arange(len(pages), dtype=np.uint64)
    for start in range(0, subsets, 8192):
        masks = np.arange(start, min(start + 8192, subsets), dtype=np.uint64)
        closed = ((masks[:, None] >> bits) & 1).astype(np.float64)
        z = 1. - closed @ gains
        m = closed @ margins
        bound = (2 * (m / (z + m) + (closed @ distortions) / z)).max(axis=1)
        if np.any(z <= 0.) or not np.isfinite(bound).all():
            raise ArithmeticError("invalid mixed-state subset evaluation")
        passing = bound <= TARGET
        passing_count += int(passing.sum())
        closest_fail = min(closest_fail, bound[~passing].min(initial=np.inf))
        if not passing.any():
            continue
        closest_pass = max(closest_pass, bound[passing].max())
        # There is at most one short prompt page. More closed pages always
        # close more rows. Among tied row counts save a lowest-bound witness.
        rows = closed @ counts[pages]
        best = int(rows[passing].max())
        candidates = np.flatnonzero(passing & (rows == best))
        winner = candidates[np.argmin(bound[candidates])]
        if best > most_closed_rows or (best == most_closed_rows and bound[winner] < min_bound):
            most_closed_rows = best
            min_bound = float(bound[winner])
            best_pages = pages[closed[winner].astype(bool)].tolist()
    return {
        "prefill_pages": len(counts), "singleton_admissible_pages": pages.tolist(),
        "enumerated_subsets": subsets, "passing_subsets": passing_count,
        "minimum_open_pages": len(counts) - len(best_pages),
        "minimum_open_prompt_rows": int(counts.sum()) - most_closed_rows,
        "witness_closed_pages_zero_based": best_pages, "witness_max_head_bound": min_bound,
        "closest_passing_bound": float(closest_pass), "closest_failing_bound": float(closest_fail),
        "passing_margin": float(TARGET - closest_pass), "failing_margin": float(closest_fail - TARGET),
    }


def audit(row, args, manifest):
    cohort, workload, prompt, layer, position, group = row["identity"]
    folder = args.ladder / prompt
    local = json.loads((folder / "prompt.json").read_text())
    pinned = manifest[prompt]
    if (local["id"] != prompt or (cohort, workload, row["context"]) !=
            (pinned["cohort"], pinned["workload"], pinned["nominal_context_length"])):
        raise ValueError("floor identity differs from the pinned prompt")
    hashes = prompt_layer_hashes(folder, local, manifest)
    path = folder / f"layer_{int(layer):02d}.npz"
    if hashes[path.name] != row["source_layer_sha256"]:
        raise ValueError("floor uses different layer data")
    p, g = int(position), int(group)
    with verified_layer(path, hashes) as src:
        positions = src["query_positions"].tolist()
        if positions != pinned["query_positions"]:
            raise ValueError("verified positions differ from the manifest")
        query = expand_bf16(src["q"][positions.index(p), 6*g:6*g+6])
        keys, values = (expand_bf16(src[k][:p+1, g]) for k in ("k", "v"))
    result = enumerate_closed(*normalized_terms(query, keys, values, positions[0]))
    floor = row["least_possible_open_pages_by_bound"][METHOD]
    if result["minimum_open_pages"] < floor or result["prefill_pages"] != row["prefill_pages"]:
        raise ArithmeticError("enumeration disagrees with the archived lower bound or partition")
    return dict(identity=row["identity"], source_layer_sha256=hashes[path.name],
                relaxed_open_page_floor=floor, **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ladder", type=Path, required=True)
    parser.add_argument("--artifacts", type=Path, default=ARTIFACTS)
    parser.add_argument("--output", type=Path)
    parser.set_defaults(scope="ladder", audit_per_prompt=0, limit=None)
    args = parser.parse_args()
    floor_path = args.artifacts / "kv_refinekv_order_floor.json"
    floor_bytes = floor_path.read_bytes()
    floor = json.loads(floor_bytes)
    rows = floor["groups"]
    jobs, _ = fixed_rows(args)
    if (len(rows) != 672 or {tuple(r["identity"]) for r in rows} != jobs.keys()
            or floor["page"] != PAGE or floor["tolerance"] != TARGET):
        raise ValueError("input is not the 672-group RefineKV floor")
    exceptions = [r for r in rows if r["least_possible_open_pages_by_bound"][METHOD] < r["prefill_pages"]]
    if len(exceptions) != 6 or any(jobs[tuple(r["identity"])][0] != "ladder" for r in exceptions):
        raise ValueError("expected six exceptions on the pinned ladder traces")
    manifest = cases(args.artifacts, "ladder")
    results = [audit(row, args, manifest) for row in exceptions]
    manifest_path = args.artifacts / "kv_decoder_context_ladder_manifest.json"
    report = {
        "scope": "Binary64 subset enumeration for the exact-centroid Eq. 4 aggregate, "
                 "Appendix A.7.1 box, shared prefill pages and exact suffix. "
                 "All threshold margins below concern the six exceptions.",
        "command": "python scripts/audit_kv_refinekv_order_floor.py --ladder TRACE_ROOT",
        "floor_sha256": sha256(floor_bytes).hexdigest(),
        "ladder_manifest_sha256": sha256(manifest_path.read_bytes()).hexdigest(),
        "target": TARGET, "ladder_groups": len(rows), "all_pages_by_relaxed_floor": len(rows) - len(results),
        "all_pages_after_enumeration": len(rows) - sum(r["minimum_open_pages"] < r["prefill_pages"] for r in results),
        "smallest_passing_margin": min(r["passing_margin"] for r in results),
        "smallest_failing_margin": min(r["failing_margin"] for r in results), "exceptions": results,
    }
    output = args.output or args.artifacts / "kv_refinekv_order_floor_exceptions.json"
    output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
