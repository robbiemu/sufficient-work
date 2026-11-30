#!/usr/bin/env python3
"""Audit certified prefix reads on frozen BF16 grouped-query decoder traces.

This is an offline replay. Array batches evaluate decisions at hypothetical
prefixes, and the audit sees the full history. The byte ledger charges each
policy only for its metadata and the historical data its selected prefix
actually opens.
"""

import argparse
from dataclasses import dataclass
from decimal import Decimal, localcontext
from functools import cache
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from kv_cert_intervals import (
    box_scores,
    distance_upper,
    down,
    exp_bounds,
    norm_bounds,
    positive_sum_bounds,
    scores,
    scores_shifted_exact,
    sum_bounds,
    up,
)
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from replay_kv_decoder_headroom import (
    decimal_weighted_output,
    decimal_weights,
    exact_bf16_dots,
    history_pages,
    load_layer,
    rank_pages,
)


PAGE = 32
EXTENT = 128
TOLERANCE = 0.05
NORM_BYTES = 8


@dataclass
class Retained:
    output: np.ndarray
    norm_upper: np.ndarray
    denominator_lower: np.ndarray
    residual_upper: np.ndarray


def f32_endpoint(value, *, upper):
    """Encode a directional endpoint in the cache's binary32 metadata."""
    with np.errstate(over="ignore", under="ignore"):
        encoded = np.asarray(value, dtype=np.float32)
        widen = encoded < value if upper else encoded > value
        return np.where(widen, np.nextafter(encoded, np.float32(np.inf if upper else -np.inf)),
                        encoded).astype(np.float64)


def global_norms(values):
    low, high = norm_bounds(values)
    zero = ~np.any(values, axis=1)
    low[zero] = 0
    high[zero] = 0
    historical_low = f32_endpoint(low[:-1].max(), upper=False)
    historical_high = f32_endpoint(high[:-1].max(), upper=True)
    return (max(historical_low, low[-1]), max(historical_high, high[-1]),
            low.max(), high.max())


def shifted_weights(score_interval, shift):
    low, high = score_interval
    return exp_bounds(down(low - shift[:, None]), up(high - shift[:, None]))


def reduction_slack(tokens, pages, width):
    """Roundoff and absolute underflow slack for the two-level sums.

    Each term has at most tokens + pages + 4 rounded operations on its
    path through a page dot product and the cumulative sum. The margin
    32 times this count times epsilon bounds gamma and its inverse.
    The absolute slab also allows one underflow per multiply/add and
    conversion from a component bound to a vector bound.
    """
    count = tokens + pages + 4
    unit = np.finfo(np.float64)
    return 32 * count * unit.eps, 32 * count * width * unit.tiny


def widen_positive(point, slack, floor):
    lower = np.maximum(0, down(down(point * (1 - slack)) - floor))
    upper = up(up(point * (1 + slack)) + floor)
    return lower, upper


def rounded_residual(numerator, denominator, x):
    scaled = denominator[..., None] * x
    low = down(numerator - up(scaled))
    high = up(numerator - down(scaled))
    return norm_bounds(np.maximum(np.abs(low), np.abs(high)))[1]


def bound_retained(num, den, z_lower, z_upper, value_upper, slack, floor):
    """Bound ||N-Zx|| for x obtained from stored lower-endpoint weights.

    The exact total of lower-endpoint weights and the true denominator
    both lie in [z_lower, z_upper]. The gap bounds the summed discrepancy
    between the lower-endpoint and true weights. Multiplying by the value
    cap turns it into a bound on their weighted vector difference.
    """
    x = np.divide(num, den[..., None], out=np.zeros_like(num), where=den[..., None] > 0)
    x_norm = norm_bounds(x)[1]
    mass_gap = up(z_upper - z_lower)
    denominator_error = np.maximum(up(den - z_lower), up(z_upper - den))
    numerator_error = up(up(value_upper * up(mass_gap + up(slack * z_upper))) + floor)
    residual = up(up(rounded_residual(num, den, x) + numerator_error)
                  + up(denominator_error * x_norm))
    return Retained(x, x_norm, z_lower, residual)


def page_prefixes(weights, values, order, value_upper):
    weight_lo, weight_hi = weights
    pages = len(order)
    history = len(values) - 1
    pad = pages * PAGE - history
    heads = weight_lo.shape[0]
    width = values.shape[1]

    def page_weights(weight):
        past = np.pad(weight[:, :-1], ((0, 0), (0, pad)))
        return past.reshape(heads, pages, PAGE).transpose(1, 0, 2)

    page_lo = page_weights(weight_lo)
    page_hi = page_weights(weight_hi)
    page_values = np.pad(values[:-1], ((0, pad), (0, 0))).reshape(pages, PAGE, width)
    lower = np.concatenate((weight_lo[:, -1][None, :], page_lo.sum(-1)[order])).cumsum(axis=0)
    upper = np.concatenate((weight_hi[:, -1][None, :], page_hi.sum(-1)[order])).cumsum(axis=0)
    numerator = np.concatenate((
        (weight_lo[:, -1, None] * values[-1])[None, :, :],
        (page_lo @ page_values)[order],
    )).cumsum(axis=0)
    slack, floor = reduction_slack(len(values), pages, width)
    z_lower = widen_positive(lower, slack, floor)[0]
    z_upper = widen_positive(upper, slack, floor)[1]
    return bound_retained(numerator, lower, z_lower, z_upper, value_upper, slack, floor)


def suffix_mass(mass, width, *, upper):
    suffix = np.flip(np.cumsum(np.flip(mass, axis=1), axis=1), axis=1)
    slack, floor = reduction_slack(mass.shape[1], 0, width)
    lower, higher = widen_positive(suffix, slack, floor)
    return np.pad((higher if upper else lower).T, ((0, 1), (0, 0)))


def box_mass_intervals(corners, shift, counts):
    ell, high_corner = corners
    ell_lo, ell_hi = shifted_weights(ell, shift)
    _, corner_hi = shifted_weights(high_corner, shift)
    # Summing the exponential chord uses attained extrema. The additive
    # term requires an upper bound on the lower corner's exponential.
    low = np.maximum(0, down(counts[None, :] * ell_lo))
    high = up(up((counts[None, :] - 1) * corner_hi) + ell_hi)
    return low, high


def group_stop(passes):
    good = np.flatnonzero(np.all(passes, axis=-1))
    return int(good[0]) if len(good) else None


def distinct_distances(candidates, norms_upper, centers, center_norm_upper):
    """Enclose distances via a dense dot product and Cauchy roundoff bound.

    This is a batched offline evaluation of the same distances required
    by the prefix certificate. It does not represent a serving kernel.
    """
    dot = candidates.transpose(1, 0, 2) @ centers.T
    dot = dot.transpose(1, 0, 2)
    slack, floor = reduction_slack(candidates.shape[-1], 0, candidates.shape[-1])
    magnitudes = up(norms_upper[..., None] * center_norm_upper)
    dot_lower = down(dot - up(up(magnitudes * slack) + floor))
    norm_squares = up(up(np.square(norms_upper[..., None])) + up(np.square(center_norm_upper)))
    return up(np.sqrt(np.maximum(0, up(norm_squares - down(2 * dot_lower)))))


def rich_stops(retained, low, high, centers, radii, value_cap, target, global_stop):
    pages = len(centers)
    if global_stop == 0:
        return 0, 0
    end = pages if global_stop is None else global_stop
    center_norm = norm_bounds(centers)[1]
    min_mass = suffix_mass(low, centers.shape[1], upper=False)
    split_stop = joint_stop = None
    positions = np.arange(pages)
    # No rich prefix later than the global stop is needed, since the
    # richer rule can always apply the same global cap.
    for start in range(0, end, 32):
        prefix = np.arange(start, min(start + 32, end))
        unread = positions[None, None, :] >= prefix[:, None, None]
        dist = distinct_distances(retained.output[prefix], retained.norm_upper[prefix],
                                  centers, center_norm)
        radial = up(dist + radii)
        distance = np.minimum(up(value_cap + retained.norm_upper[prefix])[..., None], radial)
        error = retained.residual_upper[prefix]
        z_lower = retained.denominator_lower[prefix]
        if split_stop is None:
            terms = np.where(unread, up(high * distance), 0)
            left = up(error + positive_sum_bounds(terms, axis=-1)[1])
            right = down(target * down(z_lower + min_mass[prefix]))
            found = group_stop(left <= right)
            if found is not None:
                split_stop = int(prefix[found])
        if joint_stop is None:
            excess = up(distance - target)
            terms = np.where(unread, up(np.where(excess >= 0, high, low) * excess), 0)
            left = up(error + sum_bounds(terms, axis=-1)[1])
            right = down(target * z_lower)
            found = group_stop(left <= right)
            if found is not None:
                joint_stop = int(prefix[found])
        if split_stop is not None and joint_stop is not None:
            break
    return global_stop if split_stop is None else split_stop, global_stop if joint_stop is None else joint_stop


def key_scan(values, weights, value_upper, target, block=1):
    """Read every historical key and use the full denominator.

    Unread values contribute at most their upper mass times the global
    value cap. The selected value positions are common to all group heads.
    """
    low, high = weights
    z_lower = positive_sum_bounds(low, axis=1)[0]
    z_upper = positive_sum_bounds(high, axis=1)[1]
    den = low.sum(axis=1)
    proportions = np.divide(low, den[:, None], out=np.zeros_like(low), where=den[:, None] > 0)
    history = len(values) - 1
    starts = np.arange(0, history, block)
    sizes = np.diff(np.r_[starts, history])
    priority = np.add.reduceat(proportions[:, :-1], starts, axis=1).max(axis=0)
    block_order = np.argsort(-priority, kind="stable")
    positions = (starts[block_order, None] + np.arange(block)).ravel()
    order = positions[positions < history]
    prefixes = np.r_[0, sizes[block_order].cumsum()]
    slack, floor = reduction_slack(len(values), 0, values.shape[1])
    unseen = suffix_mass(high[:, order], values.shape[1], upper=True)
    # Reserve for interval and numerator roundoff so the first candidate
    # normally passes the precise residual check on its returned vector.
    reserve = up(up(4 * value_upper * up(up(z_upper - z_lower) + up(slack * z_upper))) + floor)
    cutoff = down(target * z_lower)
    stop = group_stop(up(up(value_upper * unseen[prefixes]) + reserve) <= cutoff)
    first = len(prefixes) - 1 if stop is None else stop
    for t in prefixes[first:]:
        selected = np.r_[order[:t], len(values) - 1]
        num = low[:, selected] @ values[selected]
        retained = bound_retained(num, den, z_lower, z_upper, value_upper, slack, floor)
        if np.all(up(retained.residual_upper + up(value_upper * unseen[t])) <= cutoff):
            return int(t), retained.output, order
    return None, retained.output, order


def independent_dense(query, keys, values):
    # A separate dense traversal with a per-head actual-logit shift, rather
    # than the page-order cumulative sums and metadata-derived shift.
    logits = (query @ keys.T) / np.sqrt(keys.shape[-1])
    exponentials = np.exp(logits - logits.max(axis=1, keepdims=True))
    return (exponentials / exponentials.sum(axis=1, keepdims=True)) @ values


def decimal_dense(query, keys, values):
    """Independent audit for the uncommon case of ill-scaled logits."""
    with localcontext() as context:
        context.prec = 80
        unit = Decimal(2) ** -266 / Decimal(keys.shape[-1]).sqrt()
        tokens = range(len(values))
        value_rows = [[Decimal.from_float(float(v)) for v in row] for row in values]
        output = []
        for head in query:
            dots = exact_bf16_dots(head, keys)
            weight = decimal_weights(dots, unit, tokens)
            output.append(decimal_weighted_output(weight, value_rows, tokens))
        return np.asarray(output, dtype=np.float64)


def run_group(query, keys, values, *, tail_first=False, directed_audit=False):
    # Inputs include the current token last, which is always locally available.
    history = len(keys) - 1
    raw_token_bytes = 2 * (keys.shape[1] + values.shape[1])
    starts, lengths, k_low, k_high = history_pages(keys[:-1], block=PAGE)
    pages = len(starts)
    order, _ = rank_pages(query, k_low, k_high)
    if tail_first and lengths[-1] < PAGE:
        order = np.r_[pages - 1, order[order != pages - 1]]
    v_low, v_high, exact_low, exact_high = global_norms(values)
    target = np.maximum(0, down(down(TOLERANCE) * v_low))
    dense = independent_dense(query, keys, values)
    observed_scale = np.linalg.norm(values, axis=1).max()
    score_intervals = scores(query, keys)
    keys_order = np.arange(history)
    radii = None
    mass_slack = None
    if v_high == 0:
        global_stop = split_stop = joint_stop = keys_stop = 0
        key_output = np.zeros_like(dense)
    elif not np.isfinite(v_high):
        # The stored binary32 norm cap can overflow on extreme BF16 data.
        # A full read permits an unrounded binary64 norm enclosure instead.
        global_stop = split_stop = joint_stop = keys_stop = None
    else:
        corners = box_scores(query, k_low, k_high)
        shift = np.maximum(corners[1][1].max(axis=1), score_intervals[1][:, -1])
        shifted = shifted_weights(score_intervals, shift)
        retained = page_prefixes(shifted, values, order, v_high)
        low, high = box_mass_intervals(corners, shift, lengths)
        low, high = low[:, order], high[:, order]
        observed_mass = shifted[1][:, :-1].sum(axis=1)
        if np.all(observed_mass > 0):
            mass_slack = float(np.median(np.log10(high.sum(axis=1)) - np.log10(observed_mass)))
        unseen = suffix_mass(high, values.shape[1], upper=True)
        value_error = up(up(v_high + retained.norm_upper) - target)
        left = up(retained.residual_upper + up(np.maximum(0, value_error) * unseen))
        right = down(target * retained.denominator_lower)
        global_stop = group_stop(left <= right)
        centers = values[starts]
        page_ids = np.repeat(np.arange(pages), lengths)
        distances = distance_upper(values[:-1], centers[page_ids])
        radii = f32_endpoint(np.maximum.reduceat(distances, starts), upper=True)
        split_stop, joint_stop = rich_stops(retained, low, high, centers[order], radii[order],
                                            v_high, target, global_stop)
        dense_weights = shifted_weights(score_intervals, score_intervals[1].max(axis=1))
        keys_stop, key_output, keys_order = key_scan(values, dense_weights, v_high, target)

    @cache
    def dense_completion():
        # A very loose metadata shift can underflow all retained lower
        # endpoints. Once all pages are open, retry with a raw-score shift.
        full_weights = shifted_weights(score_intervals, score_intervals[1].max(axis=1))
        full = page_prefixes(full_weights, values, order, exact_high)
        tolerance = max(0, down(down(TOLERANCE) * exact_low))

        def certified(prefix):
            return bool(np.all(prefix.residual_upper[-1]
                               <= down(tolerance * prefix.denominator_lower[-1])))

        if certified(full):
            return full.output[-1], True
        # Exact subtraction of the maximizing dot before scaling resolves
        # large shared score offsets on which binary64 can lose small gaps.
        exact_weights = exp_bounds(*scores_shifted_exact(query, keys))
        exact = page_prefixes(exact_weights, values, order, exact_high)
        return exact.output[-1], certified(exact)

    @cache
    def audit_reference():
        return decimal_dense(query, keys, values)

    @cache
    def directed_reference():
        return dense_reference_bounds(query, keys, values)

    def audit_fields(x, verified):
        fields = {"verified": verified, "error": error(x, verified)}
        if directed_audit:
            _, high = reference_error_bounds(x, directed_reference())
            error_upper = float(high.max())
            if verified and error_upper > down(TOLERANCE):
                raise ValueError(f"the independent enclosure did not verify {error_upper:.17g}")
            fields["directed_error_upper"] = error_upper
        return fields

    def error(x, verified):
        if observed_scale == 0:
            return 0.0 if np.array_equal(x, dense) else float("inf")
        estimate = float((np.linalg.norm(x - dense, axis=1) / observed_scale).max())
        if verified and estimate > TOLERANCE + 1e-12:
            return float((np.linalg.norm(x - audit_reference(), axis=1) / observed_scale).max())
        return estimate

    def page_result(stop, extra_metadata):
        n = pages if stop is None else stop
        opened = order[:n]
        tokens = int(lengths[opened].sum())
        if stop is None:
            output, verified = dense_completion()
        else:
            output = np.zeros_like(dense) if v_high == 0 else retained.output[n]
            verified = True
        raw = tokens * raw_token_bytes
        metadata = NORM_BYTES + pages * (4 * keys.shape[1] + extra_metadata)
        return {
            "pages": n, "tokens": tokens,
            "extents": int(len(np.unique(starts[opened] // EXTENT))),
            "raw_bytes": raw, "logical_bytes": raw + metadata,
            "dense_completion": n == pages, **audit_fields(output, verified),
        }

    extra = 2 * values.shape[1] + 4
    results = {
        "global": page_result(global_stop, 0),
        "rich_split": page_result(split_stop, extra),
        "rich_joint": page_result(joint_stop, extra),
    }
    k = len(keys_order) if keys_stop is None else keys_stop
    k_output, k_verified = dense_completion() if keys_stop is None else (key_output, True)
    key_raw = 2 * (history * keys.shape[1] + k * values.shape[1])
    results["key_scan"] = {
        "tokens": k, "extents": int(len(np.unique(keys_order[:k] // EXTENT))),
        "raw_bytes": key_raw, "logical_bytes": key_raw + NORM_BYTES,
        "dense_completion": k == history, **audit_fields(k_output, k_verified),
    }
    for method, result in results.items():
        if result["verified"] and result["error"] > TOLERANCE + 1e-12:
            raise ValueError(f"dense audit failed for {method}: {result}")
    radius_fraction = np.median(radii / observed_scale) if radii is not None else np.inf
    return {
        "history": history, "pages": pages, "dense_bytes": history * raw_token_bytes,
        "value_radius_over_peak_median": float(radius_fraction) if np.isfinite(radius_fraction) else None,
        "log10_box_mass_inflation_median": mass_slack,
        "decimal_dense_audit": bool(audit_reference.cache_info().currsize),
        "methods": results,
    }


def replay(trace_root, prompt_ids, layer_ids, splits, output, *, evaluate=run_group):
    for prompt in sorted(trace_root.iterdir()):
        if not prompt.is_dir() or not (prompt / "prompt.json").is_file():
            continue
        if prompt_ids and prompt.name not in prompt_ids:
            continue
        metadata = json.loads((prompt / "prompt.json").read_text())
        if splits and metadata.get("split") not in splits:
            continue
        for filename in sorted(prompt.glob("layer_*.npz")):
            layer = int(filename.stem.split("_")[-1])
            if layer_ids and layer not in layer_ids:
                continue
            start = perf_counter()
            q, k, v, positions = load_layer(filename)
            group_size = q.shape[1] // k.shape[1]
            for slot, position in enumerate(positions):
                for group in range(k.shape[1]):
                    query = q[slot, group * group_size:(group + 1) * group_size]
                    row = evaluate(query, k[:position + 1, group], v[:position + 1, group])
                    row.update({"prompt": prompt.name, "split": metadata.get("split"),
                                "layer": layer, "position": int(position), "group": group})
                    print(json.dumps(row, allow_nan=False), file=output)
            output.flush()
            print(f"{prompt.name} layer {layer:02} {perf_counter() - start:.2f}s", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace_root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--prompt", action="append")
    parser.add_argument("--layer", action="append", type=int)
    parser.add_argument("--split", action="append")
    parser.add_argument("--tail-first", action="store_true")
    args = parser.parse_args()
    with args.output.open("w") as output:
        def evaluate(query, keys, values):
            return run_group(query, keys, values, tail_first=args.tail_first)
        replay(args.trace_root, args.prompt, args.layer, args.split, output, evaluate=evaluate)


if __name__ == "__main__":
    main()
