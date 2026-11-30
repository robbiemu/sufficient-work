#!/usr/bin/env python3
"""Check the joint adaptive-value/ranked-key certificate at BF16 extremes and panel maxima."""

import argparse
from dataclasses import replace
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
import gzip
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

import replay_kv_adaptive_rank_values as joint_replay
from kv_cert_intervals import norm_bounds
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from replay_kv_channel_bins import ChannelBins
from replay_kv_channel_rank_suffix import RankedKeys, append_stream, run as run_rank
from replay_kv_coded_value_scan import ADAPTIVE, NORM_BYTES, encode
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import RECORD, WIDTH
from replay_kv_refined_key_scan import TARGET, Values, bf16_words


def read_checked(values):
    streams, norms = encode(values[:-1])
    local = norm_bounds(values[-1])
    endpoints = [max(norms[j, -1], local[j]) for j in range(2)]
    decoded = joint_replay.read_values(streams[ADAPTIVE], len(values) - 1, values[-1], *endpoints)
    for source, row, radius in zip(values, decoded.decoded, decoded.quant_radius, strict=True):
        # Exact dyadic sums independently verify the certificate exposed by
        # the stored scales/tags and the historical norm, after packing.
        squared = sum((Fraction.from_float(x) - Fraction.from_float(y)) ** 2 for x, y in zip(source, row))
        assert squared <= Fraction.from_float(float(radius)) ** 2
    return streams, norms


def truncated_bf16(x):
    words = np.asarray(x, np.float32).view(np.uint32) >> 16
    return expand_bf16(words.astype(np.uint16))


def fixtures():
    rng = np.random.default_rng(20261130)
    minimum = 2. ** -133
    maximum = float.fromhex("0x1.fep+127")
    uniform = np.zeros((6, WIDTH))
    one = np.zeros((2, WIDTH))
    one[-1, 0] = minimum
    yield "half_bf16_subnormal", uniform, np.zeros_like(one), one
    yield "empty_history_exact_local", uniform, np.zeros((1, WIDTH)), one[-1:]
    yield "norm_larger_than_binary32", uniform, np.zeros_like(one), np.vstack((np.full(WIDTH, maximum),
                                                                                np.full(WIDTH, -maximum)))
    length = 2 * RECORD + 4
    common = np.zeros((6, WIDTH))
    common[:, :2] = [2. ** 60, 1.]
    keys = np.zeros((length, WIDTH))
    keys[:, 0], keys[-1, 1] = 2. ** 60, 80.
    values = np.full((length, WIDTH), -1.)
    values[-1] = 1.
    yield "all_zero_huge_scores", common, keys, np.zeros_like(values)
    yield "large_common_offset_exact_shift", common, keys, values
    q = uniform.copy()
    q[:, 0] = 1024.
    keys = np.zeros((RECORD + 2, WIDTH))
    keys[:-1, 0], keys[-1, 0] = -256., 256.
    yield "weights_below_binary64_range", q, keys, np.tile(one, (65, 1))
    q = truncated_bf16(rng.normal(0, .5, (6, WIDTH)))
    keys = truncated_bf16(rng.normal(size=(4 * RECORD + 1, WIDTH)))
    values = truncated_bf16(rng.normal(size=keys.shape))
    yield "adaptive_changes_refinement", q, keys, values


def common_offset_error(vector, count):
    """Independent closed form for the ±1 fixture, with no stored mass grid."""
    nearest = Context(prec=110)
    floor = Context(prec=110, rounding=ROUND_FLOOR)
    ceiling = Context(prec=110, rounding=ROUND_CEILING)
    root = nearest.sqrt(Decimal(WIDTH))
    arg_lo = floor.divide(Decimal(-80), nearest.next_minus(root))
    arg_hi = ceiling.divide(Decimal(-80), nearest.next_plus(root))
    weight_lo = nearest.next_minus(nearest.exp(arg_lo))
    weight_hi = nearest.next_plus(nearest.exp(arg_hi))
    z_lo = floor.add(1, floor.multiply(count, weight_lo))
    z_hi = ceiling.add(1, ceiling.multiply(count, weight_hi))
    # Every coordinate of the exact output is 2/Z - 1, Vmax = sqrt(WIDTH).
    left = Fraction(floor.subtract(floor.divide(2, z_hi), 1))
    right = Fraction(ceiling.subtract(ceiling.divide(2, z_lo), 1))
    rational = max(max(abs(Fraction.from_float(x) - endpoint) for endpoint in (left, right))
                   for x in vector.ravel())
    return float(np.nextafter(float(rational), np.inf))


def audit_fixtures():
    output = {}
    for name, query, keys, raw_values in fixtures():
        count = len(keys) - 1
        words = bf16_words(keys)
        if name == "large_common_offset_exact_shift":
            sealed = words[:count // RECORD * RECORD]
            bins = ChannelBins.encode(sealed, 8)
            tags = bins.raw_record.copy()
            tags[0] = True
            packed, bounds = RankedKeys.encode(sealed, replace(bins, raw_record=tags))
            packed.verify_words(sealed, bounds)
        else:
            packed, _ = append_stream(words[:count], 8)
        streams, norms = read_checked(raw_values)
        norm = norms[:, -1]
        tail = words[count // RECORD * RECORD:count]
        params = (query, words[-1], tail, streams[ADAPTIVE], norm, raw_values[-1], packed, count)
        with np.errstate(invalid="raise", divide="raise", over="raise", under="ignore"):
            result, cost = joint_replay.joint(*params)
        fixed = Values.read(streams["fixed_int8"], norm, count, raw_values[-1])
        control, old = run_rank(query, words[-1], tail, fixed, packed, count)
        reference = dense_reference_bounds(query, keys, raw_values)
        directed = reference_error_bounds(result.output, reference)[1]
        assert np.all(directed <= result.upper) and joint_replay.eligible(result)
        assert np.all(reference_error_bounds(control.output, reference)[1] <= control.upper)
        if name == "all_zero_huge_scores":
            assert (cost["zero_norm"] and cost["backing_bytes"] == NORM_BYTES
                    and cost["key_bytes"] == cost["value_bytes"] == 0 and not np.any(result.output))
        if name == "half_bf16_subnormal":
            assert np.all(result.output[:, 0] == 2. ** -134)
        if name == "norm_larger_than_binary32":
            assert norm[0] > np.finfo(np.float32).max
        if name == "adaptive_changes_refinement":
            assert cost["refined_keys"] > old["refined_keys"]
        if name == "large_common_offset_exact_shift":
            assert cost["exact_integer_retry"] and cost["refined_keys"] == RECORD
            assert cost["exact_key_reread_bytes"] == old["stored_key_bytes"] and old["raw_sealed_records"] == 1
            assert np.all(result.output[:, 0] > .6)
        if name == "weights_below_binary64_range":
            gap = (keys[-1, 0] - keys[0, 0]) * query[0, 0] / np.sqrt(WIDTH)
            assert gap > 745 and result.output[0, 0] > 0.
        output[name] = {
            "heads": len(query), "history": count, "width_rows": streams[ADAPTIVE].counts(count),
            "refined_keys": cost["refined_keys"], "fixed_refined_keys": old["refined_keys"],
            "exact_shift_retry": cost["exact_integer_retry"], "backing_bytes": cost["backing_bytes"],
            "value_reread_total_bytes": cost["value_reread_total_bytes"],
            "bin_value_reread_total_bytes": cost["bin_value_reread_total_bytes"],
            "exact_key_spill_total_bytes": cost["exact_key_spill_total_bytes"],
            "certified_upper": float(result.upper.max()), "numeric_upper": float(result.numeric_upper.max()),
            "directed_error_upper": float(directed.max()),
        }
        if name == "large_common_offset_exact_shift":
            analytic = common_offset_error(result.output, count)
            assert analytic <= result.upper.min()
            output[name]["closed_form_error_upper"] = analytic
            # Force a nonfinite arithmetic result at the handoff. The
            # production guard must reconstruct solely from packed fields,
            # charge the additional complete pass and certify the new vector.
            def invalid_result(*args):
                return replace(result, numeric_upper=np.full(len(query), np.nan)), old

            with patch.object(joint_replay, "run_rank", invalid_result):
                rescue, extra = joint_replay.joint(*params)
            direct_rescue = reference_error_bounds(rescue.output, reference)[1]
            assert np.all(direct_rescue <= rescue.upper) and joint_replay.eligible(rescue)
            analytic = common_offset_error(rescue.output, count)
            assert analytic <= rescue.upper.min()
            assert extra["precision_completion"] and extra["key_bytes"] == old["key_bytes"] + old["stored_key_bytes"]
            assert extra["value_reread_bytes"] == (old["refinement_batches"] + 2) * extra["value_bytes"]
            output["injected_nonfinite_arithmetic_completion"] = {
                "extra_key_pass_bytes": old["stored_key_bytes"], "backing_bytes": extra["backing_bytes"],
                "numeric_upper": float(rescue.numeric_upper.max()), "certified_upper": float(rescue.upper.max()),
                "directed_error_upper": float(direct_rescue.max()), "closed_form_error_upper": analytic,
            }
    # Exercise mixed 4/6/8-bit rows and subnormal scales in a single stream.
    rng = np.random.default_rng(20261130)
    values = truncated_bf16(rng.normal(0., .125, size=(140, WIDTH)))
    values[0] = 2. ** -6
    values[0, 0], values[3], values[126], values[137, 0] = 1., 0., 2. ** -133, float.fromhex("0x1.fep+127")
    streams, _ = read_checked(values)
    widths = streams[ADAPTIVE].counts(len(values) - 1)
    assert all(widths.values())
    output["exact_squared_mixed_width_rows"] = widths
    base = joint_replay.Certificate.zero(6, WIDTH)
    for field in ("upper", "numeric_upper"):
        for invalid in (-np.inf, -1., np.nan, np.inf):
            with np.errstate(invalid="ignore"):
                assert not joint_replay.eligible(replace(base, **{field: np.full(6, invalid)}))
    assert not joint_replay.eligible(replace(base, upper=np.full(6, .05)))
    assert not joint_replay.eligible(replace(base, numeric_upper=np.full(6, .005)))
    assert not joint_replay.eligible(replace(base, output=np.full((6, WIDTH), np.nan)))
    output["rejected_invalid_bound_or_vector_checks"] = 11
    return output


def maxima(args):
    with gzip.open(args.ledger, "rt") as source:
        rows = list(map(json.loads, source))
    panels = sorted({(r["cohort"], r["workload"]) for r in rows})
    checks = []
    for cohort, workload in panels:
        selected = [r for r in rows if (r["cohort"], r["workload"]) == (cohort, workload)]
        for field in ("certified_upper", "error"):
            row = max(selected, key=lambda r: r[field])
            root = args.traces if cohort == "original" else args.follow_up
            path = root / row["prompt"] / f"layer_{row['layer']:02d}.npz"
            count, group = row["position"], row["group"]
            with np.load(path, allow_pickle=False) as data:
                words = np.ascontiguousarray(data["k"][:count + 1, group])
                v = expand_bf16(np.ascontiguousarray(data["v"][:count + 1, group]))
                slot = data["query_positions"].tolist().index(count)
                query = expand_bf16(data["q"][slot, 6 * group:6 * (group + 1)])
            packed, _ = append_stream(words[:-1], 8)
            streams, norms = encode(v[:-1])
            result, cost = joint_replay.joint(query, words[-1], words[count // RECORD * RECORD:count],
                                              streams[ADAPTIVE], norms[:, -1], v[-1], packed, count)
            assert cost["backing_bytes"] == row["backing_bytes"] and result.upper.tolist() == row["certified_per_head"]
            fixed = Values.read(streams["fixed_int8"], norms[:, -1], count, v[-1])
            fixed_result, fixed_cost = run_rank(query, words[-1], words[count // RECORD * RECORD:count],
                                                fixed, packed, count)
            assert fixed_cost["key_bytes"] == row["fixed_key_bytes"] and np.all(fixed_result.upper <= TARGET)
            assert (fixed_cost["refined_keys"], fixed_cost["refinement_batches"]) == (
                row["fixed_refined_keys"], row["fixed_batches"])
            ref = dense_reference_bounds(query, expand_bf16(words), v)
            bound = reference_error_bounds(result.output, ref)[1]
            assert np.all(bound <= result.upper) and np.all(bound <= TARGET)
            fixed_bound = reference_error_bounds(fixed_result.output, ref)[1]
            assert np.all(fixed_bound <= fixed_result.upper)
            checks.append({name: row[name] for name in joint_replay.IDENTITY} | {
                "selected_by": field, "certified_upper": float(result.upper.max()),
                "directed_error_upper": float(bound.max()), "matched_replayed_fixed_key_bytes": fixed_cost["key_bytes"],
                "fixed_directed_error_upper": float(fixed_bound.max()),
            })
    return checks


def paired_value_bytes(ledger, original, follow_up):
    with gzip.open(ledger, "rt") as source:
        rows = {joint_replay.identity(r): r for r in map(json.loads, source)}
    matched = set()
    projected = 0
    for cohort, path in (("original", original), ("follow-up", follow_up)):
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt") as source:
            for r in map(json.loads, source):
                key = joint_replay.identity(dict(r, cohort=cohort))
                entry = r["methods"][ADAPTIVE]
                row = rows[key]
                assert key not in matched and entry["verified"]
                assert [entry["width_rows"][str(i)] for i in (4, 6, 8)] == row["width_rows"]
                assert entry["value_bytes"] == row["value_bytes"] and entry["norm_bytes"] == row["norm_bytes"]
                cost = row["fixed_key_bytes"] + entry["value_bytes"] + entry["norm_bytes"]
                assert cost == row["projected_backing_bytes"]
                projected += 2 * cost <= row["dense_bytes"]
                matched.add(key)
    assert matched == rows.keys() and len(matched) == 7168
    return {"matched_width_counts_and_value_bytes": len(matched), "projection_at_half_dense": projected}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ledger", type=Path)
    parser.add_argument("--traces", type=Path)
    parser.add_argument("--follow-up", type=Path)
    parser.add_argument("--coded-original", type=Path, help="original exact-key/adaptive-value control JSONL")
    parser.add_argument("--coded-follow-up", type=Path, help="follow-up exact-key/adaptive-value control JSONL")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if any((args.ledger, args.traces, args.follow_up)) and not all((args.ledger, args.traces, args.follow_up)):
        parser.error("the panel-maxima audit requires both trace roots and the published ledger")
    if (args.coded_original or args.coded_follow_up) and not all((args.ledger, args.coded_original, args.coded_follow_up)):
        parser.error("the paired value-byte check requires both coded-value controls and the published ledger")
    report = {"fixtures": audit_fixtures()}
    if args.ledger:
        report["panel_maxima"] = maxima(args)
    if args.coded_original:
        report["independent_coded_value_controls"] = paired_value_bytes(args.ledger, args.coded_original, args.coded_follow_up)
    data = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(data, encoding="utf-8")
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
