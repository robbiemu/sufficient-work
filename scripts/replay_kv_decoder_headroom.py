#!/usr/bin/env python3
"""Measure same-order page read headroom on frozen decoder BF16 Q/K/V."""

from __future__ import annotations

import argparse
import gzip
import json
import math
import operator
import sys
from collections import defaultdict
from contextlib import nullcontext
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np


PAGE_SIZE = 32
TOLERANCE = 0.05
GLOBAL_NORM_BYTES = 8
AUDIT_MARGIN = 1e-8
METRICS = ("real_value", "true_mass_global_cap", "true_mass_page_caps")
PAGE_ORDERS = ("pinned", "tail-first", "true-page-mass")


def expand_bf16(bits):
    """Expand native uint16 BF16 bits exactly, including subnormals."""
    if bits.dtype != np.uint16:
        raise ValueError(f"expected uint16 BF16 storage, found {bits.dtype}")
    return (bits.astype(np.uint32) << 16).view(np.float32).astype(np.float64)


def load_layer(path):
    with np.load(path, allow_pickle=False) as layer:
        query, keys, values = (expand_bf16(layer[name]) for name in ("q", "k", "v"))
        positions = layer["query_positions"]
    if (
        query.ndim != 3 or keys.ndim != 3 or values.ndim != 3
        or keys.shape[:2] != values.shape[:2] or query.shape[-1] != keys.shape[-1]
        or keys.shape[1] == 0 or query.shape[1] != 6 * keys.shape[1]
        or positions.shape != (query.shape[0],) or positions.dtype.kind not in "iu"
        or np.any(positions < 0) or np.any(positions >= len(keys))
        or not all(np.isfinite(array).all() for array in (query, keys, values))
    ):
        raise ValueError(f"invalid six-head grouped-query capture: {path}")
    return query, keys, values, positions


def history_pages(keys, block=PAGE_SIZE):
    """Summarize chronological history, excluding the already-local pair."""
    starts = np.arange(0, len(keys), block, dtype=np.intp)
    sizes = np.diff(np.append(starts, len(keys)))
    low = np.minimum.reduceat(keys, starts, axis=0)
    high = np.maximum.reduceat(keys, starts, axis=0)
    return starts, sizes, low, high


def rank_pages(query, key_low, key_high):
    """Stable group order and binary64 unscaled key-box upper scores [head,page]."""
    upper = np.maximum(query, 0) @ key_high.T + np.minimum(query, 0) @ key_low.T
    order = np.argsort(-upper.max(axis=0), kind="stable")
    return order, upper


def scaled_bf16(values):
    # Every finite BF16 value is an integer times 2**-133.
    return np.ldexp(values, 133)


def audit_order(query, low, high, order, upper):
    """Check near-ties using exact integer dots, before the common 1/sqrt(d)."""
    if order.size < 2:
        return {"close_pairs": 0, "exact_ties": 0, "order_disagreements": 0}
    priority = upper.max(axis=0)[order]
    peak = (np.abs(query) @ np.maximum(np.abs(low), np.abs(high)).T).max()
    # Both disjoint signed dots have exact BF16 products in binary64. This
    # guard exceeds the absolute error from their additions and final sum.
    guard = 8 * query.shape[-1] * np.finfo(np.float64).eps * peak
    close = np.flatnonzero(priority[:-1] - priority[1:] <= 2 * guard)
    if not close.size:
        return {"close_pairs": 0, "exact_ties": 0, "order_disagreements": 0}
    integer_queries = [list(map(int, row)) for row in scaled_bf16(query)]
    exact = {}
    for page in set(order[np.r_[close, close + 1]].tolist()):
        lo = list(map(int, scaled_bf16(low[page])))
        hi = list(map(int, scaled_bf16(high[page])))
        exact[page] = max(
            sum(q * (lower if q < 0 else higher) for q, lower, higher in zip(head, lo, hi))
            for head in integer_queries
        )
    exact_ties, disagreements = 0, 0
    for pair in close:
        older, newer = map(int, order[pair:pair + 2])
        tie = exact[older] == exact[newer]
        exact_ties += int(tie)
        disagreements += int(exact[older] < exact[newer] or (tie and older > newer))
    return {
        "close_pairs": int(close.size), "exact_ties": exact_ties,
        "order_disagreements": disagreements,
    }


def padded_pages(values, pages, fill=0):
    padding = pages * PAGE_SIZE - len(values)
    if padding:
        values = np.pad(values, ((0, padding), (0, 0)), constant_values=fill)
    return values.reshape(pages, PAGE_SIZE, values.shape[-1])


def stable_prefixes(scores, values, order, page_count):
    """Compute prefix means with their own shifts if a dense shift underflows."""
    page_scores = padded_pages(scores[:-1], page_count, fill=-np.inf)[order]
    page_values = padded_pages(values[:-1], page_count)[order]
    page_shift = page_scores.max(axis=1)
    page_weights = np.exp(page_scores - page_shift[:, None, :])
    page_mass = page_weights.sum(axis=1)
    page_numerator = page_weights.swapaxes(1, 2) @ page_values
    anchor = scores[-1]
    mass = np.ones_like(anchor)
    numerator = np.broadcast_to(values[-1], (len(anchor), values.shape[-1])).copy()
    output = [numerator.copy()]
    for shift, z, n in zip(page_shift, page_mass, page_numerator):
        new_anchor = np.maximum(anchor, shift)
        retained_factor = np.exp(anchor - new_anchor)
        added_factor = np.exp(shift - new_anchor)
        mass = retained_factor * mass + added_factor * z
        numerator = retained_factor[:, None] * numerator + added_factor[:, None] * n
        output.append(numerator / mass[:, None])
        anchor = new_anchor
    return np.stack(output)


def observed_prefixes(query, keys, values, order, page_order):
    """Retained outputs, separate dense reduction, and true tail/page mass fractions."""
    scores = (keys @ query.T) / math.sqrt(keys.shape[-1])
    weights = np.exp(scores - scores.max(axis=0))
    denominator = weights.sum(axis=0)
    dense = (weights.T @ values) / denominator[:, None]

    pages = order.size
    page_weights = padded_pages(weights[:-1], pages)
    page_values = padded_pages(values[:-1], pages)
    chronological_masses = page_weights.sum(axis=1)
    mass_order = np.argsort(-(chronological_masses / denominator).max(axis=1), kind="stable")
    if page_order == "true-page-mass":
        order = mass_order
    masses = chronological_masses[order]
    numerators = (page_weights.swapaxes(1, 2) @ page_values)[order]
    stable_shift = bool(np.any(weights[-1] < 1e-270))
    if stable_shift:
        retained = stable_prefixes(scores, values, order, pages)
    else:
        local_numerator = weights[-1, :, None] * values[-1]
        prefix_mass = np.cumsum(np.concatenate((weights[-1:], masses)), axis=0)
        prefix_numerator = np.cumsum(np.concatenate((local_numerator[None], numerators)), axis=0)
        retained = prefix_numerator / prefix_mass[:, :, None]

    tail = np.concatenate((np.cumsum(masses[::-1], axis=0)[::-1], np.zeros_like(weights[-1:])))
    return retained, dense, tail / denominator, masses / denominator, stable_shift, order, mass_order


def selected_page_order(box_order, sizes, page_order):
    if page_order == "tail-first" and sizes.size and sizes[-1] < PAGE_SIZE:
        newest = sizes.size - 1
        return np.r_[newest, box_order[box_order != newest]]
    return box_order


def first_ball_caps(retained, values, order, starts, page_mass, global_curve):
    """Evaluate per-page ball caps with the observed page mass in the dense ratio."""
    centers = values[starts]
    page_values = padded_pages(values[:-1], order.size)
    # Padding is ignored in the last (partial) page's radius.
    radii = np.linalg.norm(page_values - centers[:, None], axis=2).reshape(-1)[: len(values) - 1]
    radii = np.maximum.reduceat(radii, starts)[order]
    centers = centers[order]
    center_norm2 = np.einsum("pd,pd->p", centers, centers)
    output_norm2 = np.einsum("shd,shd->sh", retained, retained)

    # No prefix can pass before this radius-only lower bound or need be
    # examined after a definite pass of the global-cap curve.
    floor_terms = np.minimum(radii, 1)[:, None] * page_mass
    floor = np.concatenate((np.cumsum(floor_terms[::-1], axis=0)[::-1], np.zeros_like(global_curve[-1:])))
    possible = np.flatnonzero(floor.max(axis=1) <= TOLERANCE + AUDIT_MARGIN)
    global_stop = np.flatnonzero(global_curve.max(axis=1) < TOLERANCE - AUDIT_MARGIN)[0]
    possible = possible[possible <= global_stop]
    # Inf marks prefixes proved irrelevant to the first finite-precision crossing
    # by the radius floor or by the already passing global-cap prefix.
    curve = np.full_like(global_curve, np.inf)
    for offset in range(0, len(possible), 32):
        steps = possible[offset:offset + 32]
        first_page = steps[0]
        y = retained[steps]
        centers_left = centers[first_page:]
        squared_distance = output_norm2[steps, :, None] + center_norm2[first_page:] - 2 * (y @ centers_left.T)
        distances = np.sqrt(np.maximum(0, squared_distance))
        # Near coincident centers lose digits under the Gram identity.
        step_i, head_i, page_i = np.where(squared_distance < 1e-8)
        distances[step_i, head_i, page_i] = np.linalg.norm(y[step_i, head_i] - centers_left[page_i], axis=1)
        global_cap = 1 + np.sqrt(output_norm2[steps])
        caps = np.minimum(global_cap[:, :, None], distances + radii[first_page:])
        unopened = np.arange(first_page, len(centers))[None, :] >= steps[:, None]
        curve[steps] = np.einsum("shp,ph,sp->sh", caps, page_mass[first_page:], unopened)
        if np.any(curve[steps].max(axis=1) < TOLERANCE - AUDIT_MARGIN):
            break
    return curve


def decimal_norm(values):
    return sum(x * x for x in values).sqrt()


def exact_bf16_dots(query, keys):
    coefficients = list(map(int, scaled_bf16(query)))
    return [sum(map(operator.mul, coefficients, map(int, key))) for key in scaled_bf16(keys)]


def decimal_weights(dots, unit, tokens):
    maximum = max(dots[token] for token in tokens)
    return [((dots[token] - maximum) * unit).exp() for token in tokens]


def decimal_weighted_output(weights, values, tokens):
    numerator = [Decimal(0)] * len(values[0])
    for weight, token in zip(weights, tokens):
        numerator = [weight.fma(v, x) for v, x in zip(values[token], numerator)]
    denominator = sum(weights)
    return [x / denominator for x in numerator]


def decimal_decisions(query, keys, values, starts, sizes, order, requests):
    """Recheck chosen (method, prefix) for one head with exact BF16 dots and Decimal.

    This uses independently shifted token sums at 70 decimal digits. The high-
    precision result is a numerical check, rather than a directed enclosure.
    """
    with localcontext() as ctx:
        ctx.prec = 70
        dots = exact_bf16_dots(query, keys)
        unit = Decimal(2) ** -266 / Decimal(keys.shape[-1]).sqrt()
        all_tokens = range(len(values))
        weights = decimal_weights(dots, unit, all_tokens)
        full_mass = sum(weights)
        # Exclude clearly smaller squared norms using a loose relative binary64
        # guard, then check the remaining maximum exactly on BF16 integers.
        norms = np.linalg.norm(values, axis=1)
        large = values[norms >= norms.max() * (1 - 1e-12)]
        scale2 = max(sum(int(x) ** 2 for x in row) for row in scaled_bf16(large))
        if scale2 == 0:
            return {request: Decimal(0) for request in requests}
        scale = Decimal(scale2).sqrt() * Decimal(2) ** -133
        decimal_values = {x: Decimal.from_float(float(x)) for x in np.unique(values)}
        value_rows = [[decimal_values[x] for x in row] for row in values]
        page_tokens = [range(int(starts[p]), int(starts[p] + sizes[p])) for p in order]
        dense = decimal_weighted_output(weights, value_rows, all_tokens) if any(
            name == "real_value" for name, _ in requests
        ) else None
        results = {}
        for step in sorted({step for _, step in requests}):
            retained = [len(values) - 1] + [t for page in page_tokens[:step] for t in page]
            output = decimal_weighted_output(decimal_weights(dots, unit, retained), value_rows, retained)
            if ("real_value", step) in requests:
                results["real_value", step] = decimal_norm(x - y for x, y in zip(output, dense)) / scale
            if ("true_mass_global_cap", step) in requests:
                tail = sum(weights[t] for page in page_tokens[step:] for t in page)
                results["true_mass_global_cap", step] = tail * (scale + decimal_norm(output)) / (full_mass * scale)
            if ("true_mass_page_caps", step) in requests:
                global_cap = scale + decimal_norm(output)
                numerator = Decimal(0)
                for page in page_tokens[step:]:
                    center = value_rows[page.start]
                    radius = max(decimal_norm(x - c for x, c in zip(value_rows[t], center)) for t in page)
                    cap = min(global_cap, radius + decimal_norm(x - c for x, c in zip(output, center)))
                    numerator += sum(weights[t] for t in page) * cap
                results["true_mass_page_caps", step] = numerator / (full_mass * scale)
        return results


def audit_curve_boundaries(curves, query, keys, values, starts, sizes, order):
    requests = defaultdict(set)
    for name, curve in curves.items():
        near = np.flatnonzero(np.abs(curve.max(axis=1) - TOLERANCE) <= AUDIT_MARGIN)
        for step in near:
            for head in np.flatnonzero(np.abs(curve[step] - TOLERANCE) <= AUDIT_MARGIN):
                requests[int(head)].add((name, int(step)))
    audit = []
    target = Decimal(str(TOLERANCE))
    for head, pairs in sorted(requests.items()):
        precise = decimal_decisions(query[head], keys, values, starts, sizes, order, pairs)
        for (name, step), score in precise.items():
            before = float(curves[name][step, head])
            unresolved = abs(score - target) < Decimal("1e-55")
            passed = score <= target and not unresolved
            audit.append({
                "method": name, "prefix_pages": step, "head_in_group": head,
                "binary64": before, "decimal70": str(score), "passed": passed,
                "changed_decision": bool((before <= TOLERANCE) != passed),
                "unresolved": unresolved,
            })
            # Preserve the checked side even when converting back to binary64
            # would round a very close Decimal value to the binary64 cut.
            curves[name][step, head] = min(float(score), TOLERANCE) if passed else max(
                float(score), np.nextafter(TOLERANCE, np.inf)
            )
    return audit


def stop_ledger(prefix, order, starts, sizes, key_width, value_width):
    opened = order[:prefix]
    history = int(sizes.sum())
    tokens = int(sizes[opened].sum())
    order_bytes = 4 * key_width * len(order)
    ball_bytes = (2 * value_width + 4) * len(order)
    raw_key, raw_value = 2 * key_width * tokens, 2 * value_width * tokens
    raw = raw_key + raw_value
    dense = 2 * (key_width + value_width) * history
    return {
        "opened_pages": int(prefix), "opened_positions": tokens,
        "touched_128_token_extents": int(np.unique(starts[opened] // 128).size),
        "all_history_opened": prefix == len(order),
        "raw_key_bytes": raw_key, "raw_value_bytes": raw_value,
        "key_order_metadata_bytes": order_bytes, "global_norm_metadata_bytes": GLOBAL_NORM_BYTES,
        "value_ball_metadata_bytes": ball_bytes,
        "raw_prefix_bytes": raw, "raw_dense_bytes": dense,
        "prefix_plus_key_metadata_bytes": raw + order_bytes + GLOBAL_NORM_BYTES,
        "prefix_plus_rich_metadata_bytes": raw + order_bytes + GLOBAL_NORM_BYTES + ball_bytes,
        "all_keys_plus_opened_values_bytes": 2 * key_width * history + raw_value,
    }


def group_diagnostics(query, keys, values, page_order="pinned"):
    starts, sizes, low, high = history_pages(keys[:-1])
    box_order, upper = rank_pages(query, low, high)
    order = selected_page_order(box_order, sizes, page_order)
    scale = float(np.linalg.norm(values, axis=1).max())
    normalized = values if scale == 0 else values / scale
    retained, dense, tail, page_mass, stable_shift, order, mass_order = observed_prefixes(
        query, keys, normalized, order, page_order
    )
    errors = np.linalg.norm(retained - dense, axis=2)
    dense_delta = float(errors[-1].max())
    if dense_delta > AUDIT_MARGIN:
        raise ArithmeticError(f"dense and full-prefix outputs disagree by {dense_delta}")
    errors[-1] = 0
    if scale == 0:
        global_curve = np.zeros_like(errors)
        ball_curve = np.zeros_like(errors)
    else:
        global_curve = tail * (1 + np.linalg.norm(retained, axis=2))
        ball_curve = first_ball_caps(retained, normalized, order, starts, page_mass, global_curve)
    curves = dict(zip(METRICS, (errors, global_curve, ball_curve)))
    audit = audit_curve_boundaries(curves, query, keys, values, starts, sizes, order)

    result = {}
    for name, curve in curves.items():
        maxima = curve.max(axis=1)
        passes = maxima <= TOLERANCE
        prefix = int(np.flatnonzero(passes)[0])
        margin_at = int(np.argmin(np.abs(maxima - TOLERANCE)))
        ledger = stop_ledger(prefix, order, starts, sizes, keys.shape[-1], values.shape[-1])
        ledger.update(
            max_normalized_actual_error=float(errors[prefix].max()),
            max_normalized_test_value=float(maxima[prefix]),
            max_true_omitted_mass=float(tail[prefix].max()),
            per_head_normalized_actual_error=errors[prefix].tolist(),
            per_head_true_omitted_mass=tail[prefix].tolist(),
            nearest_threshold={
                "absolute_margin": abs(float(maxima[margin_at]) - TOLERANCE),
                "prefix_pages": margin_at, "head_in_group": int(np.argmax(curve[margin_at])),
                "value": float(maxima[margin_at]),
            },
        )
        result[name] = ledger

    real = result["real_value"]
    real_stop = real["opened_pages"]
    later = np.flatnonzero(errors[real_stop + 1:].max(axis=1) > TOLERANCE)
    real["later_failing_prefixes"] = int(later.size)
    real["first_permanently_passing_prefix_pages"] = real_stop if not later.size else int(real_stop + 2 + later[-1])
    if not (real_stop <= result["true_mass_page_caps"]["opened_pages"] <= result["true_mass_global_cap"]["opened_pages"]):
        raise ArithmeticError(f"observed and cap checkpoint order inconsistent after boundary audit: {result}")

    last_page = None
    if sizes.size:
        newest = sizes.size - 1
        rank = int(np.flatnonzero(order == newest)[0])
        last_page = {
            "positions": int(sizes[-1]),
            "box_priority_rank": int(np.flatnonzero(box_order == newest)[0]) + 1,
            "observed_mass_priority_rank": int(np.flatnonzero(mass_order == newest)[0]) + 1,
            "evaluated_order_rank": rank + 1,
            "max_true_dense_mass_fraction": float(page_mass[rank].max()),
            "per_head_true_dense_mass_fraction": page_mass[rank].tolist(),
            "open_at_first_stop": {name: method["opened_pages"] >= rank + 1 for name, method in result.items()},
        }
    return {
        "methods": result, "binary64_dense_full_prefix_delta": dense_delta,
        "stable_prefix_reshift": stable_shift, "zero_value_scale": scale == 0,
        "last_historical_page": last_page,
        "page_order_audit": audit_order(query, low, high, box_order, upper),
        "decimal_boundary_checks": audit,
    }


def replay_layer(path, prompt, page_order):
    query, keys, values, positions = load_layer(path)
    if positions.tolist() != prompt["query_positions"] or len(keys) != prompt["length"]:
        raise ValueError(f"query positions or actual token count differ from prompt metadata: {path}")
    if query.shape != (4, 12, 128) or keys.shape[1:] != (2, 128) or values.shape[1:] != (2, 128):
        raise ValueError(f"expected pinned Qwen2.5-1.5B trace dimensions: {path}")
    layer = int(path.stem.removeprefix("layer_"))
    for query_index, position in enumerate(map(int, positions)):
        for kv_head in range(keys.shape[1]):
            heads = slice(kv_head * 6, (kv_head + 1) * 6)
            yield {
                "prompt_id": prompt["id"], "workload": prompt["workload"], "split": prompt["split"],
                "nominal_history_length": prompt["nominal_history_length"],
                "page_order": page_order,
                "layer": layer, "query_index": query_index, "history_positions": position,
                "kv_head": kv_head, "query_heads": list(range(heads.start, heads.stop)),
                **group_diagnostics(
                    query[query_index, heads], keys[:position + 1, kv_head], values[:position + 1, kv_head], page_order
                ),
            }


def percentiles(values):
    return dict(zip(("minimum", "p05", "p50", "p90", "p95", "p99", "maximum"), map(
        float, np.percentile(values, (0, 5, 50, 90, 95, 99, 100), method="linear")
    )))


def method_summary(rows, method, detail=False):
    results = [row["methods"][method] for row in rows]
    # Real-value and true-mass stops use the same key-order metadata and global
    # norm in the prefix ledger. The richer counterfactual adds value balls.
    metadata = "prefix_plus_rich_metadata_bytes" if method == "true_mass_page_caps" else "prefix_plus_key_metadata_bytes"
    summary = {
        "opened_pages": percentiles([r["opened_pages"] for r in results]),
        "opened_positions": percentiles([r["opened_positions"] for r in results]),
        "raw_prefix_fraction_of_dense": percentiles([r["raw_prefix_bytes"] / r["raw_dense_bytes"] for r in results]),
        "charged_prefix_fraction_of_dense": percentiles([r[metadata] / r["raw_dense_bytes"] for r in results]),
        "max_normalized_actual_error": percentiles([r["max_normalized_actual_error"] for r in results]),
        "max_true_omitted_mass": percentiles([r["max_true_omitted_mass"] for r in results]),
        "all_history_opened_groups": sum(r["all_history_opened"] for r in results),
        "groups_strictly_below_dense_after_metadata": sum(r[metadata] < r["raw_dense_bytes"] for r in results),
    }
    if detail:
        summary.update({
            "raw_prefix_bytes": percentiles([r["raw_prefix_bytes"] for r in results]),
            "charged_prefix_bytes": percentiles([r[metadata] for r in results]),
            "prefix_plus_key_metadata_fraction_of_dense": percentiles([
                r["prefix_plus_key_metadata_bytes"] / r["raw_dense_bytes"] for r in results
            ]),
            "prefix_plus_rich_metadata_fraction_of_dense": percentiles([
                r["prefix_plus_rich_metadata_bytes"] / r["raw_dense_bytes"] for r in results
            ]),
            "full_key_scan_with_selected_v_fraction_of_dense": percentiles([
                (r["all_keys_plus_opened_values_bytes"] + r["global_norm_metadata_bytes"]
                 + (r["value_ball_metadata_bytes"] if method == "true_mass_page_caps" else 0)) / r["raw_dense_bytes"]
                for r in results
            ]),
            "touched_128_token_extents": percentiles([r["touched_128_token_extents"] for r in results]),
            "all_history_opened_group_ids": [
                {key: row[key] for key in ("prompt_id", "layer", "query_index", "history_positions", "kv_head")}
                for row, result in zip(rows, results) if result["all_history_opened"]
            ],
        })
    if method == "real_value":
        summary["groups_with_a_later_failing_prefix"] = sum(r["later_failing_prefixes"] > 0 for r in results)
        if detail:
            summary["permanently_passing_prefix_pages"] = percentiles([
                r["first_permanently_passing_prefix_pages"] for r in results
            ])
    return summary


def clustered_intervals(prompt_rows, method):
    if len(prompt_rows) < 2:
        return None
    metadata = "prefix_plus_rich_metadata_bytes" if method == "true_mass_page_caps" else "prefix_plus_key_metadata_bytes"
    clusters = []
    for rows in prompt_rows.values():
        cluster = [row["methods"][method] for row in rows]
        clusters.append(np.asarray([r[metadata] / r["raw_dense_bytes"] for r in cluster]))
    rng = np.random.default_rng(20261130)
    indices = rng.integers(0, len(clusters), size=(2000, len(clusters)))
    draws = np.asarray([
        np.percentile(np.concatenate([clusters[i] for i in sample]), (50, 95), method="linear")
        for sample in indices
    ])
    bounds = np.percentile(draws, (2.5, 97.5), axis=0)
    return {"p50": bounds[:, 0].tolist(), "p95": bounds[:, 1].tolist()}


def last_page_summary(rows):
    partial, full = [], []
    for row in rows:
        tail = row["last_historical_page"]
        if tail:
            (partial if tail["positions"] < PAGE_SIZE else full).append(row)
    summary = {}
    for label, group in (("partial", partial), ("full", full)):
        if not group:
            continue
        tails = [r["last_historical_page"] for r in group]
        summary[label] = {
            "group_count": len(group),
            "groups_whose_order_would_change_if_moved_first": sum(r["box_priority_rank"] != 1 for r in tails),
            "rank_by_key_box_priority": percentiles([r["box_priority_rank"] for r in tails]),
            "rank_by_max_true_normalized_mass": percentiles([r["observed_mass_priority_rank"] for r in tails]),
            "rank_in_evaluated_order": percentiles([r["evaluated_order_rank"] for r in tails]),
            "max_true_normalized_mass": percentiles([r["max_true_dense_mass_fraction"] for r in tails]),
            "groups_opened_at_first_stop": {name: sum(t["open_at_first_stop"][name] for t in tails) for name in METRICS},
            "methods": {name: method_summary(group, name) for name in METRICS},
        }
    return summary


def stratified_summary(rows):
    strata = defaultdict(list)
    for row in rows:
        key = (row["workload"], row["nominal_history_length"], row["split"])
        strata[key].append(row)
    summary = []
    for (workload, nominal, split), stratum in sorted(strata.items()):
        prompts, layers = defaultdict(list), defaultdict(list)
        for row in stratum:
            prompts[row["prompt_id"]].append(row)
            layers[row["layer"]].append(row)
        methods = {name: method_summary(stratum, name, detail=True) for name in METRICS}
        for name, method in methods.items():
            method["prompt_cluster_bootstrap_95pct_charged_fraction"] = clustered_intervals(prompts, name)
        summary.append({
            "workload": workload, "nominal_history_length": nominal, "split": split,
            "group_count": len(stratum), "prompt_count": len(prompts), "layer_count": len(layers),
            "min_actual_history_positions": min(r["history_positions"] for r in stratum),
            "max_actual_history_positions": max(r["history_positions"] for r in stratum),
            "methods": methods,
            "last_historical_page": last_page_summary(stratum),
            "numerical_checks": {
                "largest_dense_full_prefix_delta": max(r["binary64_dense_full_prefix_delta"] for r in stratum),
                "stable_prefix_reshift_groups": sum(r["stable_prefix_reshift"] for r in stratum),
                "zero_scale_groups": sum(r["zero_value_scale"] for r in stratum),
                "close_page_order_pairs": sum(r["page_order_audit"]["close_pairs"] for r in stratum),
                "exact_page_order_ties": sum(r["page_order_audit"]["exact_ties"] for r in stratum),
                "exact_page_order_disagreements": sum(r["page_order_audit"]["order_disagreements"] for r in stratum),
                "decimal_near_boundary_checks": sum(len(r["decimal_boundary_checks"]) for r in stratum),
                "decimal_near_boundary_changed_decisions": sum(
                    v["changed_decision"] for r in stratum for v in r["decimal_boundary_checks"]
                ),
                "unresolved_threshold_decisions": sum(
                    v["unresolved"] for r in stratum for v in r["decimal_boundary_checks"]
                ),
                "closest_threshold_by_method": {
                    name: min(r["methods"][name]["nearest_threshold"]["absolute_margin"] for r in stratum)
                    for name in METRICS
                },
            },
            "prompts": {
                prompt: {
                    "group_count": len(group_rows),
                    "history_positions": sorted({r["history_positions"] for r in group_rows}),
                    "methods": {name: method_summary(group_rows, name) for name in METRICS},
                }
                for prompt, group_rows in sorted(prompts.items())
            },
            "layers": {
                layer: {
                    "group_count": len(layer_rows),
                    "methods": {name: method_summary(layer_rows, name) for name in METRICS},
                }
                for layer, layer_rows in sorted(layers.items())
            },
        })
    return summary


def audit_nearest(rows, traces, page_order):
    nearest = {}
    for row in rows:
        for name in METRICS:
            key = (row["workload"], row["nominal_history_length"], row["split"], name)
            entry = row["methods"][name]["nearest_threshold"]
            if key not in nearest or entry["absolute_margin"] < nearest[key][0]["absolute_margin"]:
                nearest[key] = (entry, row)
    audit = []
    for (*_, name), (entry, row) in sorted(nearest.items()):
        path = traces / row["prompt_id"] / f"layer_{row['layer']:02d}.npz"
        query, keys, values, positions = load_layer(path)
        qi = row["query_index"]
        position = int(positions[qi])
        kv_head = row["kv_head"]
        query = query[qi, 6 * kv_head:6 * (kv_head + 1)]
        keys, values = keys[:position + 1, kv_head], values[:position + 1, kv_head]
        starts, sizes, low, high = history_pages(keys[:-1])
        order, _ = rank_pages(query, low, high)
        order = selected_page_order(order, sizes, page_order)
        if page_order == "true-page-mass":
            _, _, _, _, _, order, _ = observed_prefixes(query, keys, values, order, page_order)
        request = (name, entry["prefix_pages"])
        head = entry["head_in_group"]
        score = decimal_decisions(query[head], keys, values, starts, sizes, order, {request})[request]
        target = Decimal(str(TOLERANCE))
        if entry["absolute_margin"] > AUDIT_MARGIN and (score <= target) != (entry["value"] <= TOLERANCE):
            raise ArithmeticError(f"Decimal near-threshold audit disagrees in {path}: {entry}, {score}")
        audit.append({
            **{k: row[k] for k in ("prompt_id", "workload", "nominal_history_length", "split", "layer", "query_index", "kv_head")},
            "method": name, **entry,
            "decimal70": str(score), "decimal70_abs_margin": str(abs(score - target)),
        })
    return audit


def write_groups(path, rows):
    with path.open("wb") as sink:
        writer = gzip.GzipFile(filename="", mode="wb", fileobj=sink, mtime=0) if path.suffix == ".gz" else nullcontext(sink)
        with writer as out:
            for row in rows:
                line = json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n"
                out.write(line.encode("utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("traces", type=Path, help="directory holding captured prompt directories")
    parser.add_argument("--output", type=Path, help="write aggregate results as JSON")
    parser.add_argument("--groups-output", type=Path, help="write paired group results as JSONL or JSONL.GZ")
    parser.add_argument("--split", choices=("evaluation", "calibration", "all"), default="evaluation")
    parser.add_argument("--nominal-history", type=int, default=16384)
    parser.add_argument("--prompt", action="append", help="restrict to this prompt ID, repeat to select several")
    parser.add_argument("--layer", type=int, action="append", help="restrict to this layer, repeat to select several")
    parser.add_argument("--page-order", choices=PAGE_ORDERS, default="pinned")
    parser.add_argument("--audit-nearest", action="store_true", help="independently recheck each stratum and metric's closest threshold with Decimal")
    args = parser.parse_args()

    rows = []
    for meta_path in sorted(args.traces.glob("*/prompt.json")):
        prompt = json.loads(meta_path.read_text())
        if (args.prompt and prompt["id"] not in args.prompt) or prompt["nominal_history_length"] != args.nominal_history:
            continue
        if args.split != "all" and prompt["split"] != args.split:
            continue
        paths = sorted(meta_path.parent.glob("layer_*.npz"))
        if args.layer:
            paths = [path for path in paths if int(path.stem.removeprefix("layer_")) in args.layer]
        for path in paths:
            rows.extend(replay_layer(path, prompt, args.page_order))
        if paths:
            print(f"{prompt['id']}: {len(paths)} layers, {len(rows)} cumulative groups", file=sys.stderr, flush=True)
    if not rows:
        parser.error("no captured layers matched the requested stratum")

    report = {
        "scope": "Offline same-order diagnostics on represented BF16 Q/K/V. Prefix bytes measure the chosen prefix, and omit the offline information used to choose it.",
        "binary64": {
            "page_order": "Descending max unscaled BF16 key-box upper over six heads, stable ties by older page. Exact BF16 integer checks for near-adjacent priorities.",
            "exponential_and_reductions": "Binary64 scores scaled by 1/sqrt(128), softmax, value norms, and weighted sums. Dense computed over the chronological history and local pair in a separate reduction.",
            "threshold_audit": "Groups within the boundary margin trigger 70-digit Decimal checks with exact BF16 dots and independently shifted token sums. These checks are approximate.",
            "threshold_audit_margin": AUDIT_MARGIN,
            "numpy_version": np.__version__,
        },
        "tolerance": TOLERANCE,
        "page_order": args.page_order,
        "page_order_definitions": {
            "pinned": "The shared key-box order.",
            "tail-first": "Move the newest historical page to the front only when it has fewer than 32 positions. Preserve the relative order of every other page.",
            "true-page-mass": "Offline order by descending maximum actual page mass fraction across the six heads, with older ties.",
        },
        "method_definitions": {
            "real_value": "First prefix whose renormalized observed-value output passes for all six heads. The replay tests every prefix and counts later failures.",
            "true_mass_global_cap": "First observed-mass prefix passing the global cap (Vmax+norm(retained output)) times true omitted mass for every head.",
            "true_mass_page_caps": "First prefix passing the sum of each true omitted page's dense mass fraction times the smaller of the global cap and its first-value ball cap.",
        },
        "byte_model": {
            "page_size": PAGE_SIZE, "bf16_bytes": 2, "value_radius_bytes": 4, "global_norm_bytes": GLOBAL_NORM_BYTES,
            "historical_dense": "One raw historical BF16 K/V scan per query and KV group. Current-token K/V is local.",
            "prefix": "The six sharing heads read each opened raw page once. A partial page charges its valid positions. The prefix ledger adds all applicable metadata, including at full-history completion.",
            "true_mass_order_prefix": "The common prefix ledger retains the key-box metadata for cross-order comparison. The full-key-scan ledger charges the historical keys used to compute this order.",
            "full_key_scan": "Counterfactual full raw K scan can derive key boxes locally. Count the raw K scan and retained raw V plus global norm metadata and any value balls.",
            "bootstrap": "95% percentile intervals for charged p50 and p95, 2000 prompt-cluster resamples with seed 20261130.",
        },
        "strata": stratified_summary(rows),
        "nearest_decimal_audits": audit_nearest(rows, args.traces, args.page_order) if args.audit_nearest else [],
    }
    if args.groups_output:
        write_groups(args.groups_output, rows)
    output = json.dumps(report, allow_nan=False, indent=2) + "\n"
    if args.output:
        args.output.write_text(output)
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
