#!/usr/bin/env python3
"""Replay exact key scans at value-record granularity and an INT8 key scan.

The compressed scan reads the INT8 sidecar for every historical key. Each
selected position then opens the original BF16 key and value together.
The exact variants scan BF16 keys and open only the requested value records.
"""

import argparse
from pathlib import Path

import numpy as np

from kv_cert_intervals import (
    distance_upper,
    down,
    exp_bounds,
    norm_bounds,
    positive_sum_bounds,
    scores,
    scores_shifted_exact,
    up,
)
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from replay_kv_decoder_certificates import (
    EXTENT,
    NORM_BYTES,
    PAGE,
    TOLERANCE,
    bound_retained,
    decimal_dense,
    f32_endpoint,
    global_norms,
    group_stop,
    independent_dense,
    key_scan,
    reduction_slack,
    replay,
    shifted_weights,
    suffix_mass,
    widen_positive,
)


def int8_key_intervals(query, historical_keys):
    # One stored FP32 scale and one FP32 radius per key. The INT8 code
    # multiplied by its stored scale is exactly representable in binary64.
    peak = np.abs(historical_keys).max(axis=1)
    scale = f32_endpoint(peak / 127, upper=True)
    quantized = np.divide(historical_keys, scale[:, None], out=np.zeros_like(historical_keys),
                          where=scale[:, None] > 0)
    codes = np.clip(np.rint(quantized), -127, 127).astype(np.int8)
    approximate = codes * scale[:, None]
    radius = f32_endpoint(distance_upper(historical_keys, approximate), upper=True)
    ell, upper = scores(query, approximate)
    root = down(np.sqrt(np.float64(query.shape[1])))
    deviation = up(up(norm_bounds(query)[1][:, None] * radius[None, :]) / root)
    return down(ell - deviation), up(upper + deviation), deviation


def token_order(weights, block):
    starts = np.arange(0, weights.shape[1] - 1, block)
    history = weights.shape[1] - 1
    sizes = np.diff(np.r_[starts, history])
    den = weights.sum(axis=1, keepdims=True)
    probabilities = np.divide(weights[:, :-1], den, where=den > 0,
                              out=np.zeros_like(weights[:, :-1]))
    priority = np.add.reduceat(probabilities, starts, axis=1).max(axis=0)
    order = np.argsort(-priority, kind="stable")
    tokens = (starts[order, None] + np.arange(block)).ravel()
    return tokens[tokens < history], np.r_[0, sizes[order].cumsum()]


def compressed_scan(values, approximate_weights, exact_weights, cap, target, block):
    """Use the enclosing-ball estimator for a bounded omitted total mass.

    If N,Z are the exact retained weighted numerator and denominator, and
    the missing mass is at most U, the center N/(Z+U) has radius V*U/(Z+U).
    A returned vector x adds its residual ||N-(Z+U)x||/(Z+U).
    """
    lo, hi = approximate_weights
    anchor = (lo + hi) * 0.5
    order, prefixes = token_order(anchor, block)
    low, high = exact_weights
    route = np.r_[len(values) - 1, order]
    slack, floor = reduction_slack(len(values), 0, values.shape[1])
    lo_sum = low[:, route].cumsum(axis=1).T
    hi_sum = high[:, route].cumsum(axis=1).T
    z_lower = widen_positive(lo_sum, slack, floor)[0]
    z_upper = widen_positive(hi_sum, slack, floor)[1]
    mass_upper = suffix_mass(hi[:, order], values.shape[1], upper=True)
    missing_term = up(np.maximum(0, up(cap - target)) * mass_upper)
    cutoff = down(target * z_lower)
    candidates = prefixes[np.all(missing_term[prefixes] <= cutoff[prefixes], axis=1)]
    for token_count in candidates:
        u = mass_upper[token_count]
        kept = route[:token_count + 1]
        num = low[:, kept] @ values[kept]
        estimate = bound_retained(num, lo_sum[token_count] + u,
                                  np.maximum(0, down(z_lower[token_count] + u)),
                                  up(z_upper[token_count] + u), cap, slack, floor)
        if np.all(up(estimate.residual_upper + missing_term[token_count]) <= cutoff[token_count]):
            return int(token_count), estimate.output, order
    return None, None, order


def full_result(query, keys, values, cap_lower, cap_upper):
    lo, hi = exp_bounds(*scores_shifted_exact(query, keys))
    slack, floor = reduction_slack(len(values), 0, values.shape[1])
    output = bound_retained(lo @ values, lo.sum(axis=1), positive_sum_bounds(lo, axis=1)[0],
                            positive_sum_bounds(hi, axis=1)[1], cap_upper, slack, floor)
    passes = output.residual_upper <= down(down(down(TOLERANCE) * cap_lower)
                                          * output.denominator_lower)
    return output.output, bool(np.all(passes))


def run_variants(query, keys, values, *, directed_audit=False):
    history = len(keys) - 1
    key_width, value_width = keys.shape[1], values.shape[1]
    cap_lower, cap_upper, exact_lower, exact_upper = global_norms(values)
    target = np.maximum(0, down(down(TOLERANCE) * cap_lower))
    dense = independent_dense(query, keys, values)
    scale = np.linalg.norm(values, axis=-1).max()
    raw_scores = scores(query, keys)
    exact = shifted_weights(raw_scores, raw_scores[1].max(axis=1))
    result = {}
    reference = dense_reference_bounds(query, keys, values) if directed_audit else None

    def save(name, tokens, output, order, key_token_bytes, read_raw_keys):
        verified = tokens is not None
        if tokens is None:
            tokens = history
            output, verified = full_result(query, keys, values, exact_lower, exact_upper)
        if scale:
            error = float((np.linalg.norm(output - dense, axis=1) / scale).max())
        else:
            error = float(np.linalg.norm(output - dense, axis=1).max())
        if verified and error > TOLERANCE + 1e-12:
            high_precision = decimal_dense(query, keys, values)
            error = float((np.linalg.norm(output - high_precision, axis=1) / scale).max())
            if error > TOLERANCE + 1e-12:
                raise ValueError(f"independent dense audit failed for {name} with error {error:.8g}")
        key_bytes = history * key_token_bytes + (tokens * 2 * key_width if read_raw_keys else 0)
        value_bytes = tokens * 2 * value_width
        result[name] = {
            "tokens": tokens, "extents": int(len(np.unique(order[:tokens] // EXTENT))),
            "key_bytes": key_bytes, "value_bytes": value_bytes,
            "logical_bytes": key_bytes + value_bytes + NORM_BYTES,
            "dense_completion": tokens == history, "verified": verified, "error": error,
        }
        if reference is not None:
            _, high = reference_error_bounds(output, reference)
            error_upper = float(high.max())
            if verified and error_upper > down(TOLERANCE):
                raise ValueError(f"the independent enclosure did not verify {name} at {error_upper:.17g}")
            result[name]["directed_error_upper"] = error_upper

    def scan(function, block, *arguments):
        if not np.isfinite(cap_upper):
            return None, None, np.arange(history)
        if cap_upper == 0:
            return 0, np.zeros_like(dense), np.arange(history)
        return function(values, *arguments, cap_upper, target, block=block)

    for block in (1, PAGE, EXTENT):
        chosen = scan(key_scan, block, exact)
        save(f"exact_values_{block}", *chosen, 2 * key_width, False)

    ell, upper, deviation = int8_key_intervals(query, keys[:-1])
    approx_scores = (np.c_[ell, raw_scores[0][:, -1]], np.c_[upper, raw_scores[1][:, -1]])
    shift = approx_scores[1].max(axis=1)
    approximate = shifted_weights(approx_scores, shift)
    exact_shifted = shifted_weights(raw_scores, shift)
    for block in (1, EXTENT):
        chosen = scan(compressed_scan, block, approximate, exact_shifted)
        save(f"int8_refine_{block}", *chosen, key_width + 8, True)
    return {
        "history": history, "dense_bytes": history * 2 * (key_width + value_width),
        "score_radius_p50": float(np.median(deviation)),
        "score_radius_p95": float(np.quantile(deviation, 0.95)),
        "methods": result,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace_root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--prompt", action="append")
    parser.add_argument("--layer", action="append", type=int)
    parser.add_argument("--split", action="append")
    args = parser.parse_args()
    with args.output.open("w") as output:
        replay(args.trace_root, args.prompt, args.layer, args.split, output, evaluate=run_variants)


if __name__ == "__main__":
    main()
