#!/usr/bin/env python3
"""Certify a one-pass key scan with binary16 weights and 128-token value reads.

The first pass writes six half weights per historical token and four binary64
header fields per head and record. A header pass chooses value records. The
second pass fetches only their values and half weights. Record-local encoding
and selected-record accumulation are batched in this CPU replay. The logical
ledger charges both transfers of the headers and counts separate backing KV
and temporary-weight traffic. It assumes the derived record scalars and
permutation stay resident. It measures bytes, independent of GPU timing.
"""

import argparse
from dataclasses import dataclass
import gzip
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import (MIN_SUBNORMAL, down, exp_bounds, iter_bf16_dots,
                               norm_bounds, positive_sum_bounds, scores, shifted_dot_bounds, up)
from kv_cert_reference import adversarial_fixtures, dense_reference_bounds, reference_error_bounds
from replay_kv_decoder_certificates import (
    EXTENT, NORM_BYTES, TOLERANCE, bound_retained, decimal_dense, global_norms, group_stop,
    independent_dense, reduction_slack, replay, rounded_residual, suffix_mass, widen_positive,
)
from replay_kv_decoder_headroom import load_layer


METHOD = "compact_weights_128"
BLOCK = EXTENT
TILE = 16


def group_file(path, mode):
    return gzip.open(path, mode + "t") if path.suffix == ".gz" else path.open(mode)


@dataclass
class WeightCache:
    codes: np.ndarray
    shift: np.ndarray
    mass_lower: np.ndarray
    mass_upper: np.ndarray
    half_error: np.ndarray
    overall_shift: np.ndarray
    local_scores: tuple


def encode_weights(query, keys):
    """Scan each historical key record and write its local weights and headers."""
    history = len(keys) - 1
    heads = len(query)
    blocks = (history + BLOCK - 1) // BLOCK
    codes = np.empty((heads, history), dtype=np.float16)
    shift, mass_lower, mass_upper, half_error = (np.empty((heads, blocks)) for _ in range(4))
    local = scores(query, keys[-1:])
    overall_shift = local[1][:, 0].copy()
    for first in range(0, blocks, TILE):
        last = min(first + TILE, blocks)
        left, right = first * BLOCK, min(last * BLOCK, history)
        score_lo, score_hi = scores(query, keys[left:right])
        pad = last * BLOCK - right
        if pad:
            # Padding is outside the valid score set and has zero weight.
            score_lo = np.pad(score_lo, ((0, 0), (0, pad)), constant_values=-np.inf)
            score_hi = np.pad(score_hi, ((0, 0), (0, pad)), constant_values=-np.inf)
        shape = (heads, last - first, BLOCK)
        score_lo, score_hi = score_lo.reshape(shape), score_hi.reshape(shape)
        a = score_hi.max(axis=-1)
        overall_shift = np.maximum(overall_shift, a.max(axis=1))
        lo, hi = exp_bounds(down(score_lo - a[..., None]), up(score_hi - a[..., None]))
        if pad:
            lo[:, -1, -pad:] = hi[:, -1, -pad:] = 0.
        code = ((lo + hi) * .5).astype(np.float16)
        point = code.astype(np.float64)
        # Any stored point is valid once its maximum deviation is enclosed.
        error = np.maximum(up(point - lo), up(hi - point))
        error = np.where((lo == point) & (hi == point), 0., error)
        codes[:, left:right] = code.reshape(heads, -1)[:, :right-left]
        shift[:, first:last] = a
        mass_lower[:, first:last] = positive_sum_bounds(lo, axis=-1)[0]
        mass_upper[:, first:last] = positive_sum_bounds(hi, axis=-1)[1]
        half_error[:, first:last] = positive_sum_bounds(error, axis=-1)[1]
    return WeightCache(codes, shift, mass_lower, mass_upper, half_error, overall_shift, local)


def _rescale(cache):
    overall = cache.overall_shift[:, None]
    lo, hi = exp_bounds(down(cache.shift - overall), up(cache.shift - overall))
    same = cache.shift == overall
    lo, hi = np.where(same, 1., lo), np.where(same, 1., hi)
    mass_lo = np.maximum(0., down(lo * cache.mass_lower))
    mass_hi = up(hi * cache.mass_upper)
    # r*w - rlo*c = rlo*(w-c) + (r-rlo)*w, with local w nonnegative.
    error_hi = up(up(lo * cache.half_error) + up(up(hi - lo) * cache.mass_upper))
    local_lo, local_hi = exp_bounds(down(cache.local_scores[0] - overall),
                                    up(cache.local_scores[1] - overall))
    z_lo = positive_sum_bounds(np.c_[mass_lo, local_lo], axis=1)[0]
    z_hi = positive_sum_bounds(np.c_[mass_hi, local_hi], axis=1)[1]
    any_error = positive_sum_bounds(np.c_[error_hi, up(local_hi - local_lo)], axis=1)[1]
    return lo, mass_lo, mass_hi, local_lo[:, 0], z_lo, z_hi, any_error


def _add_records(num, cache, scale, values, order):
    history = len(values) - 1
    for start in range(0, len(order), TILE):
        records = order[start:start + TILE]
        tokens = (records[:, None] * BLOCK + np.arange(BLOCK)).ravel()
        tokens = tokens[tokens < history]
        coefficient = cache.codes[:, tokens].astype(np.float64) * scale[:, tokens // BLOCK]
        num += coefficient @ values[tokens]


def compact_candidate(cache, values, cap, target):
    """Choose records from headers, then test the returned selected-value ratio."""
    scale, mass_lo, mass_hi, local, z_lo, z_hi, any_error = _rescale(cache)
    blocks = scale.shape[1]
    order = np.arange(blocks)
    if np.any(z_lo <= 0.) or not np.all(np.isfinite(z_hi)):
        return None, 0, order, None
    priority = (mass_lo / z_lo[:, None]).max(axis=0)
    order = np.argsort(-priority, kind="stable")
    omitted = suffix_mass(mass_hi[:, order], values.shape[1], upper=True)
    slack, floor = reduction_slack(len(values), blocks, values.shape[1])
    # Unsigned stored coefficients have total mass <= z_hi + any_error.
    # Rounding rlo*code can underflow before its multiplication by v, so
    # allow absolute error in coefficient units before applying the value cap.
    coeff_floor = (8 * (len(values) + blocks + 4)) * MIN_SUBNORMAL
    arithmetic = up(up(slack * up(z_hi + any_error)) + coeff_floor)
    fixed = up(any_error + arithmetic)
    numerator_error = up(up(cap * up(fixed + omitted)) + floor)
    target_mass = down(target * z_lo)
    p = group_stop(numerator_error <= target_mass)
    with np.errstate(over="ignore"):
        relative = float(np.max(up(any_error / z_lo)))
    relative = relative if np.isfinite(relative) else None
    if p is None:
        return None, 0, order, relative
    # This stored point approximates the denominator over *all* records.
    den = .5*z_lo + .5*z_hi
    den_error = np.maximum(up(den - z_lo), up(z_hi - den))
    num = local[:, None] * values[-1]
    _add_records(num, cache, scale, values, order[:p])
    while True:
        x = num / den[:, None]
        residual = up(rounded_residual(num, den, x) + up(den_error * norm_bounds(x)[1]))
        if np.all(up(residual + numerator_error[p]) <= target_mass):
            return x, p, order, relative
        if p == blocks:
            return None, p, order, relative
        _add_records(num, cache, scale, values, order[p:p+1])
        p += 1


def dense_retry(query, keys, values, cap_lower, cap_upper):
    # Two explicit key passes avoid spilling an exact integer score per
    # token. Find the per-head pivots first, then stream K/V together and
    # accumulate directly under their common shifts.
    maximum = None
    for _, raw in iter_bf16_dots(query, keys):
        local = raw.max(axis=1)
        maximum = local if maximum is None else np.maximum(maximum, local)
    low_sum = np.zeros(len(query))
    high_sum = np.zeros(len(query))
    num = np.zeros((len(query), values.shape[1]))
    blocks = 0
    for start, raw in iter_bf16_dots(query, keys):
        lo, hi = exp_bounds(*shifted_dot_bounds(raw, maximum, keys.shape[1]))
        low_sum += lo.sum(axis=1)
        high_sum += hi.sum(axis=1)
        num += lo @ values[start:start + raw.shape[1]]
        blocks += 1
    slack, floor = reduction_slack(len(values), blocks, values.shape[1])
    z_lo = widen_positive(low_sum, slack, floor)[0]
    z_hi = widen_positive(high_sum, slack, floor)[1]
    full = bound_retained(num, low_sum, z_lo, z_hi, cap_upper, slack, floor)
    tolerance = max(0., down(down(TOLERANCE) * cap_lower))
    return full.output, bool(np.all(full.residual_upper <= down(tolerance * z_lo)))


def run_compact(query, keys, values, *, directed_audit=False):
    """Replay one group with its local pair in the last row of keys and values."""
    history, heads = len(keys) - 1, len(query)
    d_k, d_v = keys.shape[1], values.shape[1]
    blocks = (history + BLOCK - 1) // BLOCK
    lengths = np.minimum(BLOCK, history - BLOCK * np.arange(blocks))
    num_read = key_passes = first_value_tokens = scratch_writes = scratch_reads = header_io = 0
    fallback = False
    verified = True
    relative = None
    if history == 0:
        result = np.tile(values[-1], (heads, 1))
    else:
        lower, cap, full_lower, full_cap = global_norms(values)
        target = np.maximum(0., down(down(TOLERANCE) * lower))
        result = None
        if cap == 0.:
            result = np.zeros((heads, d_v))
        elif np.isfinite(cap):
            cache = encode_weights(query, keys)
            key_passes = 1
            scratch_writes = 2 * heads * history
            header_io = 4 * 8 * heads * blocks
            result, num_read, order, relative = compact_candidate(cache, values, cap, target)
            first_value_tokens = int(lengths[order[:num_read]].sum())
            scratch_reads = 2 * heads * first_value_tokens
        if result is None:
            # Stream a fresh dense K/V scan. Previously consumed values have
            # already reduced into a numerator and are charged on both reads.
            result, verified = dense_retry(query, keys, values, full_lower, full_cap)
            key_passes += 2
            fallback = True
    key_bytes = 2 * d_k * history * key_passes
    value_bytes = 2 * d_v * (first_value_tokens + (history if fallback else 0))
    backing = key_bytes + value_bytes + (NORM_BYTES if history else 0)
    scratch = scratch_writes + scratch_reads + 2 * header_io
    # Sensitivity if the derived rescale and both block mass endpoints spill.
    # Write three scalars per head/record. Read both mass fields for ranking
    # and suffix checks, then read the rescale only for selected V records.
    derived_spill = (8 * heads * (5*blocks + num_read)) if header_io else 0
    dense = independent_dense(query, keys, values)
    peak = np.max(np.linalg.norm(values, axis=1))
    error = (np.linalg.norm(result - dense, axis=1).max() / peak if peak
             else float(0 if np.array_equal(result, dense) else np.inf))
    if verified and error > TOLERANCE + 1e-12:
        dense = decimal_dense(query, keys, values)
        error = np.linalg.norm(result - dense, axis=1).max() / peak
        if error > TOLERANCE + 1e-12:
            raise ValueError(f"dense audit failed for {METHOD} at {error}")
    method = {
        "tokens": history if fallback else first_value_tokens,
        "extents": blocks if fallback else num_read,
        "dense_completion": fallback or first_value_tokens == history,
        "verified": bool(verified), "error": float(error), "dense_reread": fallback and key_passes > 1,
        "dense_fallback": fallback, "prior_value_tokens": first_value_tokens if fallback else 0,
        "raw_key_scans": key_passes, "key_bytes": key_bytes, "value_bytes": value_bytes,
        "logical_bytes": backing, "scratch_weight_write_bytes": scratch_writes,
        "scratch_weight_read_bytes": scratch_reads, "scratch_header_write_bytes": header_io,
        "scratch_header_read_bytes": header_io, "scratch_bytes": scratch,
        "modeled_total_bytes": backing + scratch, "any_weight_error_over_z_lower": relative,
        "bytes_if_derived_scalars_spill": derived_spill,
        "total_if_derived_scalars_spill": backing + scratch + derived_spill,
    }
    if directed_audit:
        reference = dense_reference_bounds(query, keys, values)
        error_upper = float(reference_error_bounds(result, reference)[1].max())
        if verified and error_upper > down(TOLERANCE):
            raise ValueError(f"directed audit did not verify {METHOD} at {error_upper}")
        method["directed_error_upper"] = error_upper
    return {"history": history, "dense_bytes": history * 2 * (d_k + d_v),
            "methods": {METHOD: method}}


def compare(exact_file, compact_file):
    def rows(path):
        keys = ("prompt", "layer", "position", "group")
        table = {}
        with group_file(path, "r") as source:
            for line in source:
                row = json.loads(line)
                if row.get("split") != "evaluation":
                    continue
                index = tuple(row[k] for k in keys)
                if index in table:
                    raise ValueError(f"duplicate group {index}")
                table[index] = row
        return table
    exact, compact = rows(exact_file), rows(compact_file)
    if not compact or set(exact) != set(compact):
        raise ValueError("paired input files must have identical groups")
    strata = {}
    for key, row in compact.items():
        other = exact[key]
        if other["dense_bytes"] != row["dense_bytes"] or other["history"] != row["history"]:
            raise ValueError(f"incompatible capture for {key}")
        dense = row["dense_bytes"]
        e, c = other["methods"]["exact_values_128"], row["methods"][METHOD]
        # The comparison models FP32 normalized weights written for every
        # historical token and read for selected values, with six heads.
        fp32 = 4 * 6 * (row["history"] + e["tokens"])
        stratum = key[0].split("-")[0]
        strata.setdefault(stratum, []).append((
            key[0], e["logical_bytes"]/dense, (e["logical_bytes"]+fp32)/dense,
            c["logical_bytes"]/dense, c["modeled_total_bytes"]/dense,
            c["scratch_bytes"]/dense, c["tokens"] - e["tokens"], c["dense_fallback"],
            c["verified"], c["error"], c["any_weight_error_over_z_lower"],
            c["total_if_derived_scalars_spill"]/dense, c["dense_completion"],
        ))
    output = {}
    names = ("exact_backing", "exact_plus_fp32_weights", "compact_backing", "compact_total",
             "compact_scratch", "paired_additional_value_tokens")
    for name, group in strata.items():
        summary = {n: dict(zip(("p50", "p95", "max"),
                              map(float, np.percentile([r[i] for r in group], (50, 95, 100)))))
                   for i, n in enumerate(names, start=1)}
        summary.update({
            "groups": len(group), "prompts": len({r[0] for r in group}),
            "compact_p95_minus_exact_backing_p95": summary["compact_total"]["p95"] - summary["exact_backing"]["p95"],
            "dense_fallbacks": sum(r[7] for r in group), "unverified": sum(not r[8] for r in group),
            "max_direct_dense_error": max(r[9] for r in group),
            "max_any_weight_error_over_z": max((r[10] for r in group if r[10] is not None), default=None),
            "compact_total_strictly_below_dense": sum(r[4] < 1. for r in group),
            "compact_total_p95_if_derived_scalars_spill": float(np.percentile([r[11] for r in group], 95)),
            "dense_completions": sum(r[12] for r in group),
            "groups_opening_additional_value_records": sum(r[6] > 0 for r in group),
        })
        rng = np.random.default_rng(20261130)
        prompts = sorted({r[0] for r in group})
        by_prompt = [np.asarray([r[1:5] for r in group if r[0] == p]) for p in prompts]
        draws = []
        for _ in range(2000):
            sample = np.concatenate([by_prompt[i] for i in rng.integers(len(prompts), size=len(prompts))])
            draws.append(np.percentile(sample, 95, axis=0))
        for n, interval in zip(names[:4], np.percentile(draws, (2.5, 97.5), axis=0).T):
            summary[n]["prompt_cluster_95_interval_for_p95"] = list(map(float, interval))
        output[name] = summary
    return output


def audit_maxima(trace_root, groups_file):
    """Independently enclose the highest recorded error in each workload."""
    highest = {}
    with group_file(groups_file, "r") as src:
        for line in src:
            row = json.loads(line)
            if row.get("split") != "evaluation":
                continue
            workload = row["prompt"].split("-")[0]
            if (workload not in highest or row["methods"][METHOD]["error"]
                    > highest[workload]["methods"][METHOD]["error"]):
                highest[workload] = row
    audited = {}
    for workload, row in sorted(highest.items()):
        path = trace_root / row["prompt"] / f"layer_{row['layer']:02d}.npz"
        q, k, v, positions = load_layer(path)
        slot, group, t = positions.tolist().index(row["position"]), row["group"], row["position"] + 1
        width = q.shape[1] // k.shape[1]
        read = run_compact(q[slot, group*width:(group+1)*width], k[:t, group], v[:t, group],
                           directed_audit=True)["methods"][METHOD]
        if read["modeled_total_bytes"] != row["methods"][METHOD]["modeled_total_bytes"]:
            raise ValueError("the audited byte ledger differs from the published group")
        audited[workload] = {field: row[field] for field in ("prompt", "layer", "position", "group")}
        audited[workload].update({k: read[k] for k in ("error", "directed_error_upper", "verified")})
    return audited


def audit_edges():
    fixtures = list(adversarial_fixtures())
    query = np.tile([1., 0., 0., 0.], (6, 1))
    keys = np.zeros((2*BLOCK + 2, 4))
    keys[0, 0], keys[BLOCK:2*BLOCK, 0], keys[-2, 0] = 40., -1600., 20.
    values = np.tile([[1., 0.], [-1., 1.]], (BLOCK + 1, 1))
    fixtures.append(("half_weights_round_to_zero", query, keys, values))
    zero_codes = int((encode_weights(query, keys).codes == 0).sum())
    assert zero_codes >= (BLOCK - 1) * len(query)
    result = {}
    for name, q, k, v in fixtures:
        row = run_compact(q, k, v, directed_audit=True)["methods"][METHOD]
        assert row["verified"]
        result[name] = {field: row[field] for field in (
            "directed_error_upper", "raw_key_scans", "dense_fallback", "modeled_total_bytes")}
    result["half_weights_round_to_zero"]["positive_weights_stored_as_zero"] = zero_codes
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser("replay")
    run.add_argument("trace_root", type=Path)
    run.add_argument("output", type=Path)
    run.add_argument("--prompt", action="append")
    run.add_argument("--layer", action="append", type=int)
    run.add_argument("--split", action="append")
    run.add_argument("--directed-audit", action="store_true")
    comp = sub.add_parser("compare")
    comp.add_argument("exact_groups", type=Path)
    comp.add_argument("compact_groups", type=Path)
    audit = sub.add_parser("audit-maxima")
    audit.add_argument("trace_root", type=Path)
    audit.add_argument("compact_groups", type=Path)
    sub.add_parser("audit-edges")
    args = parser.parse_args()
    if args.command == "compare":
        print(json.dumps(compare(args.exact_groups, args.compact_groups), indent=2))
    elif args.command == "audit-maxima":
        print(json.dumps(audit_maxima(args.trace_root, args.compact_groups), indent=2))
    elif args.command == "audit-edges":
        print(json.dumps(audit_edges(), indent=2))
    else:
        def evaluate(q, k, v):
            return run_compact(q, k, v, directed_audit=args.directed_audit)
        with group_file(args.output, "w") as out:
            replay(args.trace_root, args.prompt, args.layer, args.split, out, evaluate=evaluate)


if __name__ == "__main__":
    main()
