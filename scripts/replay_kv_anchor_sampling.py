#!/usr/bin/env python3
"""Measure proposal inflation for exact softmax sampling from region anchors."""

import argparse
import json
from pathlib import Path

import numpy as np

from replay_kv_decoder_headroom import load_layer
from replay_kv_lossless_exponents import prompts
from replay_kv_region_index import CHUNK, LEAF, calibration_libraries, mixture, phase_templates, spatial_members
from summarize_kv_certificate_rows import describe


ACCEPTED_DRAWS = (400, 1600, 6706)


def log_sum_exp(scores, axis=-1):
    pivot = np.max(scores, axis=axis, keepdims=True)
    return (pivot + np.log(np.exp(scores - pivot).sum(axis=axis, keepdims=True))).squeeze(axis=axis)


def choose_bank(library, count):
    """Choose actual calibration directions by greedy squared-distance coverage."""
    differences = library[:, None, :] - library[None, :, :]
    distances = np.einsum("ijd,ijd->ij", differences, differences, optimize=False)
    best = np.full(len(library), np.inf)
    selected = []
    for _ in range(count):
        scores = np.minimum(best, distances).sum(axis=1)
        scores[selected] = np.inf
        chosen = int(np.argmin(scores))
        selected.append(chosen)
        best = np.minimum(best, distances[chosen])
    return np.asarray(selected)


def proposal_scores(query, library, anchor_logits, key_logits, membership, centers, radii, bank):
    ids, weights, _ = mixture(query, library[bank])
    anchors = bank[ids]
    active_logits = anchor_logits[anchors][:, membership]
    region_query_logits = key_logits[membership]
    log_partition = log_sum_exp(active_logits)
    mixed_partition = weights @ log_partition
    scale = np.sqrt(query.size)
    difference = query[None, :] - library[anchors]
    residual = weights @ difference
    # Real residual scores give an intentionally optimistic acceptance
    # control. The second envelope pays for a bounding ball in each leaf.
    exact_residual = region_query_logits[None, :, :] - active_logits
    oracle_pure = log_partition + exact_residual.max(axis=-1)
    oracle_mix = mixed_partition + np.einsum("a,ark->rk", weights, exact_residual).max(axis=-1)
    radius_pure = np.linalg.norm(difference, axis=1)[:, None] * radii
    bounds_pure = (difference @ centers.T + radius_pure) / scale + log_partition
    bounds_mix = ((residual @ centers.T + np.linalg.norm(residual) * radii) / scale + mixed_partition)
    return (np.minimum(oracle_pure.min(axis=0), oracle_mix),
            np.minimum(bounds_pure.min(axis=0), bounds_mix))


def expected_reads(probabilities, region_logits, total, proposals, indexed, history):
    """Expected distinct keys/values after independent fixed accepted sequences."""
    with np.errstate(divide="ignore"):
        outside = np.log1p(-np.minimum(1, np.exp(region_logits - total[:, None])))
        region_absence = {name: -np.logaddexp(0, log_mass - total[:, None] - outside).sum(axis=0)
                          for name, log_mass in proposals.items()}
        # Values use chronological records, independent of the spatial K
        # leaves. The already-local current pair incurs no read.
        layouts = {}
        for block in (1, 32, 128):
            starts = np.arange(0, history, block)
            counts = np.diff(np.append(starts, history))
            mass = np.add.reduceat(probabilities[:, :-1], starts, axis=1)
            layouts[block] = (counts, np.log1p(-np.minimum(1, mass)).sum(axis=0))
    result = {}
    for m in ACCEPTED_DRAWS:
        key = {name: ((-np.expm1(m * log_absence)).sum() * LEAF + history - indexed) / history
               for name, log_absence in region_absence.items()}
        value = {block: float((-np.expm1(m * log_absence)) @ count / history)
                 for block, (count, log_absence) in layouts.items()}
        result[m] = dict(keys=key, values=value)
    return result


def layer_rows(query, keys, values, positions, library, banks, *, traffic):
    rows = []
    for group in range(keys.shape[1]):
        start = group * 6
        q = query[:, start:start + 6]
        k = np.ascontiguousarray(keys[:, group])
        v = np.ascontiguousarray(values[:, group])
        norm2 = np.einsum("td,td->t", v, v)
        heads = library[start:start + 6]
        scale = np.sqrt(q.shape[-1])
        visible = int(positions.max()) + 1
        anchor_logits = (heads.reshape(-1, q.shape[-1]) @ k[:visible].T).reshape(6, heads.shape[1], visible) / scale
        true_logits = (q.reshape(-1, q.shape[-1]) @ k[:visible].T).reshape(len(q), 6, visible) / scale
        space = {}
        for slot, position in enumerate(map(int, positions)):
            indexed = position // CHUNK * CHUNK
            if indexed not in space:
                membership = spatial_members(k[:indexed])
                points = k[membership]
                centers = points.mean(axis=1)
                radii = np.linalg.norm(points - centers[:, None, :], axis=2).max(axis=1)
                space[indexed] = membership, centers, radii
            membership, centers, radii = space[indexed]
            logits = true_logits[slot, :, :position + 1]
            total = log_sum_exp(logits)
            probabilities = np.exp(logits - total[:, None])
            means = probabilities @ v[:position + 1]
            cap2 = norm2[:position + 1].max()
            variance = np.maximum(0, probabilities @ norm2[:position + 1] - np.einsum("hd,hd->h", means, means)) / cap2
            tail = log_sum_exp(logits[:, indexed:])
            exact_max = np.log(LEAF) + logits[:, membership].max(axis=2)
            baseline = log_sum_exp(np.column_stack((tail, exact_max))) - total
            region_logits = log_sum_exp(logits[:, membership])
            proposals = {"mass_oracle": region_logits, "max_oracle": exact_max}
            result = dict(position=position, group=group, value_variance=variance.tolist(),
                          leaf_max_log10_kappa=(baseline / np.log(10)).tolist(), methods={})
            for name in ("four", "all"):
                head_rows = [proposal_scores(q[slot, h], heads[h], anchor_logits[h], logits[h], membership,
                                             centers, radii, banks[start + h][name]) for h in range(6)]
                ideal, ball = (np.stack(arrays) for arrays in zip(*head_rows))
                if name == "all":
                    proposals.update(anchor_oracle=ideal, anchor_ball=ball)
                ideal = (log_sum_exp(np.column_stack((tail, ideal))) - total) / np.log(10)
                ball = (log_sum_exp(np.column_stack((tail, ball))) - total) / np.log(10)
                if np.any(ideal < -1e-9) or np.any(ball + 1e-9 < ideal):
                    raise ArithmeticError("inconsistent proposal envelope estimates")
                result["methods"][name] = dict(oracle_log10_kappa=ideal.tolist(), ball_log10_kappa=ball.tolist())
            if traffic:
                result["expected_reads"] = expected_reads(probabilities, region_logits, total, proposals,
                                                          indexed, position)
            rows.append(result)
    return rows


def replay(args, output):
    rows = []
    layers = args.layer or list(range(28))
    libraries, positions, anchors = calibration_libraries(args.calibration, layers)
    for folder, meta in prompts(args.traces, args.split):
        if args.prompt and meta["id"] not in args.prompt:
            continue
        for layer in layers:
            tensors = load_layer(folder / f"layer_{layer:02d}.npz")
            library = libraries[layer]
            if args.rephase:
                library = phase_templates(library, positions, int(meta["query_positions"][0]))
            bank = [{"four": choose_bank(head, 4), "all": np.arange(len(head))} for head in library]
            for row in layer_rows(*tensors, library, bank, traffic=args.traffic):
                row.update(prompt=meta["id"], workload=meta["workload"], layer=layer)
                rows.append(row)
                output.write(json.dumps(row, allow_nan=False) + "\n")
        output.flush()
        print(f"{meta['id']}: {len(rows)} cumulative groups", flush=True)
    if not rows:
        raise ValueError("no eligible groups")
    return rows, anchors


def summarize(rows):
    panels = {}
    for workload in sorted({row["workload"] for row in rows}):
        selected = [row for row in rows if row["workload"] == workload]
        stats = dict(groups=len(selected), value_variance=describe([max(r["value_variance"]) for r in selected]),
                     leaf_max_log10_kappa=describe([max(r["leaf_max_log10_kappa"]) for r in selected]), methods={})
        for name in selected[0]["methods"]:
            stats["methods"][name] = {field: describe([max(r["methods"][name][field]) for r in selected])
                                     for field in ("oracle_log10_kappa", "ball_log10_kappa")}
        if "expected_reads" in selected[0]:
            stats["expected_reads"] = {
                m: {kind: {method: describe([r["expected_reads"][m][kind][method] for r in selected])
                           for method in methods}
                    for kind, methods in estimates.items()}
                for m, estimates in selected[0]["expected_reads"].items()
            }
        panels[workload] = stats
    return panels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("calibration", type=Path)
    parser.add_argument("traces", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--prompt", action="append")
    parser.add_argument("--layer", action="append", type=int)
    parser.add_argument("--split", default="evaluation")
    parser.add_argument("--rephase", action="store_true")
    parser.add_argument("--traffic", action="store_true", help="compute expected distinct reads for fixed samples")
    args = parser.parse_args()
    with args.output.open("w") as output:
        rows, anchors = replay(args, output)
    args.summary.write_text(json.dumps(dict(calibration=anchors, leaf=LEAF, chunk=CHUNK, rephase=args.rephase,
                                           panels=summarize(rows)),
                                       indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
