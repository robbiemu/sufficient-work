#!/usr/bin/env python3
"""Replay selective 8-bit key cells with packed adaptive 4/6/8-bit historical V."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import io
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from kv_cert_intervals import down, iter_bf16_dots, norm_bounds, up
from kv_cert_reference import _mass_integers, dense_reference_bounds, reference_error_bounds
from replay_kv_channel_bins import bin_endpoints
from replay_kv_channel_rank_suffix import append_stream, run as run_rank
from replay_kv_coded_value_scan import ADAPTIVE, NORM_BYTES, NUMERIC_BUDGET, VALUE_BUDGET, WIDTHS, encode
from replay_kv_decoder_certificates import independent_dense
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import RECORD, WIDTH, prompts
from replay_kv_refined_key_scan import Certificate, TARGET, VALUE_SCALE_FACTOR, Values, line_bytes
from summarize_kv_certificate_rows import describe, percentile


IDENTITY = ("cohort", "workload", "prompt", "layer", "position", "group")
MODEL_BYTES = ("backing_bytes", "value_reread_total_bytes", "bin_value_reread_total_bytes",
               "exact_key_spill_total_bytes", "aligned_backing_bytes", "fixed_backing_bytes",
               "projected_backing_bytes")


def read_values(stream, count, current, cap_lo, cap_hi):
    """Derive serving radii from packed scales and the certified append contract."""
    decoded = stream.values_for_query(count, current)
    scales = stream.scales[:count].astype(np.float64)
    # For all three widths, |code| <= 127 and scale times code is exact
    # in binary64. Limit times 2^-53 bounds the division's rounding error.
    cell = np.where(scales == 0., 0., up(scales * VALUE_SCALE_FACTOR))
    # The append guarantee uses the original prefix maximum at insertion,
    # which is <= the visible maximum, including the local pair.
    envelope = up(up(VALUE_BUDGET) * cap_hi)
    radii = np.r_[np.minimum(cell, envelope), 0.]
    return Values(decoded, norm_bounds(decoded)[1], radii, cap_lo, cap_hi)


def eligible(result):
    return (np.all(np.isfinite(result.output))
            and np.all((0. <= result.upper) & (result.upper <= TARGET))
            and np.all((0. <= result.numeric_upper) & (result.numeric_upper <= down(NUMERIC_BUDGET))))


def precision_completion(query, packed, current_word, tail, values, count):
    """Reconstruct the packed cache and certify the rounded integer-weighted mean."""
    complete = count // RECORD
    tags = packed.raw_tag[:complete]
    valid = np.flatnonzero(~tags)
    words = np.empty((count + 1, WIDTH), np.uint16)
    records = words[:complete * RECORD].reshape(complete, RECORD, WIDTH)
    records[tags] = packed.raw_exceptions[:int(tags.sum())]
    lower, upper = bin_endpoints(*packed.fields.fields(slice(len(valid))), packed.fields.bits)
    for i, record in enumerate(valid):
        records[record] = packed.suffix.read(record, lower[i], upper[i])
    words[complete * RECORD:] = np.vstack((tail, current_word))
    dots = np.concatenate([block for _, block in iter_bf16_dots(query, expand_bf16(words))], axis=1)
    # Binary32 scales are multiples of 2^-149 and signed codes are integral.
    # This scaling also represents every finite BF16 current value exactly.
    units = np.frompyfunc(int, 1, 1)(np.ldexp(values.decoded, 149))
    value_bound = Fraction(str(VALUE_BUDGET))
    cap_lower = Fraction.from_float(float(values.cap_lo))
    # Each coordinate of the exact lower-weight mean has magnitude <=
    # (1+beta)Vmax. For a nonzero finite BF16 cache Vmax >= 2^-133.
    # This covers conversion to nearest binary64, including subnormals,
    # and leaves a positive margin for the converging mass intervals.
    roundoff_cap = WIDTH * ((1 + value_bound) * Fraction(1, 1 << 53) + Fraction(1, 1 << 941))
    bits = 160
    while True:
        low, high = _mass_integers(dots, WIDTH, bits)
        den = low.sum(axis=1)
        num = low @ units
        output = np.empty((len(query), WIDTH))
        numeric = np.empty(len(query))
        for head in range(len(query)):
            rounding = Fraction(0)
            for j in range(WIDTH):
                mean = Fraction(num[head, j], den[head] << 149)
                output[head, j] = float(mean)
                rounding += abs(Fraction.from_float(output[head, j]) - mean)
            # ||vhat_i-y_low|| <= 2(1+beta)Vmax. A maximizing row has
            # lower mass exactly 2^bits, so den is strictly positive.
            gap = Fraction(sum(high[head] - low[head]), den[head])
            rounding_bound = min(rounding / cap_lower, roundoff_cap)
            numeric[head] = up(float(2 * (1 + value_bound) * gap + rounding_bound))
        value = np.full(len(query), up(VALUE_BUDGET))
        total = up(value + numeric)
        result = Certificate(output, total, np.zeros(len(query)), value, numeric, None, None, None)
        if eligible(result):
            return result
        bits *= 2


def joint(query, current_word, tail, stream, historical_norm, current_value, packed, count):
    current_lo, current_hi = norm_bounds(current_value)
    cap_lo = max(historical_norm[0], current_lo)
    cap_hi = max(historical_norm[1], current_hi)
    if not 0. <= cap_lo <= cap_hi < np.inf:
        raise ArithmeticError("invalid BF16 norm enclosure")
    if cap_hi == 0.:
        # The upper norm covers the local and historical rows. No key,
        # payload, scale, or tag is needed to return this vector.
        return Certificate.zero(len(query), WIDTH), {
            "zero_norm": True, "key_bytes": 0, "value_bytes": 0, "norm_bytes": NORM_BYTES,
            "backing_bytes": NORM_BYTES, "refined_keys": 0, "refinement_batches": 0,
            "exact_integer_retry": False, "precision_completion": False, "value_reread_bytes": 0,
            "bin_reread_bytes": 0, "exact_key_reread_bytes": 0, "value_reread_total_bytes": NORM_BYTES,
            "bin_value_reread_total_bytes": NORM_BYTES, "exact_key_spill_total_bytes": NORM_BYTES,
            "aligned_backing_bytes": 128, "rank_payload_read": 0, "rank_directory_read": 0,
        }
    if cap_lo == 0.:
        raise ArithmeticError("invalid nonzero BF16 norm enclosure")
    values = read_values(stream, count, current_value, cap_lo, cap_hi)
    result, key = run_rank(query, current_word, tail, values, packed, count)
    extra_pass = 0
    if not eligible(result):
        # Charge a fresh full pass even if the previous stage reconstructed
        # some exact keys. This path only has access to the stored cache.
        result = precision_completion(query, packed, current_word, tail, values, count)
        extra_pass = key["stored_key_bytes"]
    if not eligible(result):
        raise ArithmeticError("no certified binary64 vector after exact completion")
    counts = stream.counts(count)
    codes = sum(counts[width] * (width * WIDTH // 8) for width in WIDTHS)
    scales, tags = count * stream.scales.itemsize, count
    value_bytes = codes + scales + tags
    key_bytes = key["key_bytes"] + extra_pass
    backing = key_bytes + value_bytes + NORM_BYTES
    retries = int(key["exact_integer_retry"])
    # The resident path keeps decoded V, opened exact keys, score intervals
    # and bin fields between tests. A new test follows each suffix batch.
    value_reread = value_bytes * (key["refinement_batches"] + retries + int(extra_pass > 0))
    bin_reread = key["key_bytes_with_bin_rereads"] - key["key_bytes"]
    exact_reread = retries * key["stored_key_bytes"]
    return result, {
        "zero_norm": False, "key_bytes": key_bytes, "value_bytes": value_bytes, "norm_bytes": NORM_BYTES,
        "backing_bytes": backing, "refined_keys": key["refined_keys"],
        "refinement_batches": key["refinement_batches"], "exact_integer_retry": bool(retries),
        "precision_completion": bool(extra_pass), "rank_payload_read": key["rank_payload_read"],
        "rank_directory_read": key["rank_directory_read"], "value_reread_bytes": value_reread,
        "bin_reread_bytes": bin_reread, "exact_key_reread_bytes": exact_reread,
        "value_reread_total_bytes": backing + value_reread,
        "bin_value_reread_total_bytes": backing + value_reread + bin_reread,
        "exact_key_spill_total_bytes": backing + value_reread + bin_reread + exact_reread,
        "aligned_backing_bytes": (key["aligned_key_bytes"]
                                  + (key["padded_stored_key_bytes"] if extra_pass else 0)
                                  + sum(line_bytes(length, 128) for length in (codes, scales, tags, NORM_BYTES))),
    }


def identity(row):
    return tuple(row[field] for field in IDENTITY)


def controls(artifacts, cohort):
    suffix = "_follow_up" if cohort == "follow-up" else ""
    old = {}
    with gzip.open(artifacts / f"kv_decoder_channel_rank_suffix_groups_16k{suffix}.jsonl.gz", "rt") as source:
        for line in source:
            row = json.loads(line)
            key = identity(dict(row, cohort=cohort))
            entry = row["methods"]["8"]
            if key in old or not entry["verified"] or not 0 <= entry["certified_upper"] <= .05:
                raise ValueError(f"invalid fixed-value control {key}")
            old[key] = entry
    floors = {}
    with gzip.open(artifacts / "kv_decoder_uncertainty_groups_16k.jsonl.gz", "rt") as source:
        for row in map(json.loads, source):
            if row["cohort"] == "fresh":
                row["cohort"] = "follow-up"
            if row["cohort"] != cohort:
                continue
            key = identity(row)
            floor = row["mass"]["128"]["lower_share"]
            if key in floors or not 0. <= floor <= 1. or row["position"] <= 0:
                raise ValueError(f"invalid retention control {key}")
            floors[key] = floor
    if old.keys() != floors.keys():
        raise ValueError("the fixed-key control and retention ledgers disagree")
    return old, floors


def replay(args):
    old, floors = controls(args.artifacts, args.cohort)
    seen = set()
    with args.output.open("w", encoding="utf-8") as output:
        for folder, meta in prompts(args.traces, "evaluation"):
            if args.prompt and meta["id"] not in args.prompt:
                continue
            start = perf_counter()
            paths = sorted(folder.glob("layer_*.npz"))
            # Select one query per prompt before inspecting errors, using
            # the same holdout-independent order in full and partial runs.
            order = sorted(range(8 * len(paths)), key=lambda i: sha256(f"{meta['id']}:{i}".encode()).digest())
            sampled = set(order[:args.audit_per_prompt])
            for index, path in enumerate(paths):
                layer = int(path.stem.split("_")[-1])
                if args.layer and layer not in args.layer:
                    continue
                with np.load(path, allow_pickle=False) as data:
                    words, raw_values, queries, positions = (data[k] for k in ("k", "v", "q", "query_positions"))
                if (positions.tolist() != meta["query_positions"] or words.shape != (meta["length"], 2, WIDTH)
                        or raw_values.shape != words.shape or queries.shape != (4, 12, WIDTH)):
                    raise ValueError(f"invalid six-head decoder trace {path}")
                last = int(max(positions))
                for group in range(2):
                    keys = np.ascontiguousarray(words[:, group])
                    v = expand_bf16(np.ascontiguousarray(raw_values[:, group]))
                    packed, _ = append_stream(keys[:last], 8)
                    streams, norms = encode(v[:last])
                    stream = streams[ADAPTIVE]
                    for slot, count in enumerate(map(int, positions)):
                        row = dict(cohort=args.cohort, workload=meta["workload"], prompt=meta["id"],
                                   layer=layer, position=count, group=group, dense_bytes=512 * count)
                        ident = identity(row)
                        if ident in seen:
                            raise ValueError(f"duplicate query {ident}")
                        seen.add(ident)
                        fixed = old[ident]
                        query = expand_bf16(queries[slot, group * 6:(group + 1) * 6])
                        tail = keys[count // RECORD * RECORD:count]
                        result, entry = joint(query, keys[count], tail, stream, norms[:, count],
                                              v[count], packed, count)
                        dense_keys = expand_bf16(keys[:count + 1])
                        dense = independent_dense(query, dense_keys, v[:count + 1])
                        scale = np.linalg.norm(v[:count + 1], axis=1).max()
                        if scale == 0 and np.any(result.output):
                            raise ArithmeticError(f"nonzero output at zero input norm {ident}")
                        observed = (np.linalg.norm(result.output - dense, axis=1) / scale
                                    if scale else np.zeros(len(query)))
                        mismatch = bool(np.any(observed > result.upper + 1e-12))
                        directed = None
                        if (8 * index + 4 * group + slot in sampled or entry["exact_integer_retry"]
                                or entry["precision_completion"] or mismatch):
                            bounds = dense_reference_bounds(query, dense_keys, v[:count + 1])
                            directed = reference_error_bounds(result.output, bounds)[1]
                            if np.any(directed > result.upper):
                                raise ArithmeticError(f"independent per-head bound exceeds certificate {ident}")
                        counts = stream.counts(count)
                        row.update(entry, verified=True, retention_floor=floors[ident],
                                   width_rows=[counts[b] for b in WIDTHS], certified_per_head=result.upper.tolist(),
                                   certified_upper=float(result.upper.max()), key_upper=float(result.key_upper.max()),
                                   value_upper=float(result.value_upper.max()), numeric_upper=float(result.numeric_upper.max()),
                                   binary64_dense_error=float(observed.max()),
                                   error=float(directed.max() if mismatch else observed.max()),
                                   directed_error_upper=float(directed.max()) if directed is not None else None,
                                   fixed_refined_keys=fixed["refined_keys"], fixed_batches=fixed["refinement_batches"],
                                   fixed_key_bytes=fixed["key_bytes"], fixed_backing_bytes=fixed["logical_kv_bytes"],
                                   projected_backing_bytes=fixed["key_bytes"] + entry["value_bytes"] + NORM_BYTES)
                        output.write(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")
                output.flush()
            print(f"{meta['id']}: {len(seen)} cumulative groups in {perf_counter() - start:.1f}s", flush=True)
    if not seen or (not args.prompt and not args.layer and seen != old.keys()):
        raise ValueError("the replay did not cover the selected cohort")


def panel(rows, *, bootstrap=0):
    def covered(selected):
        # Integer comparison at the exact stated percentage.
        return {field: {str(b): sum(100 * r[field] <= b * r["dense_bytes"] for r in selected)
                        for b in range(46, 51)} for field in MODEL_BYTES}

    hard = [r for r in rows if r["retention_floor"] > .8]
    directed = [r["directed_error_upper"] for r in rows if r["directed_error_upper"] is not None]
    change = np.array([r["refined_keys"] - r["fixed_refined_keys"] for r in rows])
    latest = {}
    for r in rows:
        stream = (r["cohort"], r["prompt"], r["layer"], r["group"])
        if stream not in latest or r["position"] > latest[stream]["position"]:
            latest[stream] = r
    summary = {
        "groups": len(rows), "prompts": len({r["prompt"] for r in rows}), "hard_groups": len(hard),
        "unique_appended_value_rows_by_width": {
            str(bits): sum(r["width_rows"][index] for r in latest.values()) for index, bits in enumerate(WIDTHS)},
        "dense_share": {field: describe([r[field] / r["dense_bytes"] for r in rows]) for field in MODEL_BYTES},
        "key_bytes_per_historical_token": describe([r["key_bytes"] / r["position"] for r in rows]),
        "value_bytes_per_historical_token": describe([r["value_bytes"] / r["position"] for r in rows]),
        "refined_share": describe([r["refined_keys"] / r["position"] for r in rows]),
        "fixed_refined_share": describe([r["fixed_refined_keys"] / r["position"] for r in rows]),
        "batches": describe([r["refinement_batches"] for r in rows]),
        "groups_needing_refinement": sum(r["refinement_batches"] > 0 for r in rows),
        "fixed_refined_count_comparison": {name: int(mask.sum()) for name, mask in
                                           (("more", change > 0), ("same", change == 0), ("fewer", change < 0))},
        "distinguishable_refinement_decisions": sum(
            r["fixed_refined_keys"] != r["refined_keys"] or r["fixed_batches"] != r["refinement_batches"]
            or r["fixed_key_bytes"] != r["key_bytes"] for r in rows),
        "certified_groups": sum(r["verified"] for r in rows),
        "zero_norm_groups": sum(r["zero_norm"] for r in rows),
        "exact_shift_retries": sum(r["exact_integer_retry"] for r in rows),
        "precision_completions": sum(r["precision_completion"] for r in rows),
        "directed_audits": len(directed), "max_directed_error_bound": max(directed, default=None),
        "max_observed_error": max(r["error"] for r in rows),
        "max_certified_upper": max(r["certified_upper"] for r in rows),
        "max_numeric_upper": max(r["numeric_upper"] for r in rows),
        "groups_at_budget_percent": covered(rows), "hard_groups_at_budget_percent": covered(hard),
    }
    if bootstrap:
        names = sorted({r["prompt"] for r in rows})
        clusters = [np.flatnonzero([r["prompt"] == name for r in rows]) for name in names]
        rng = np.random.default_rng(20261130)
        draws = [np.concatenate([clusters[index] for index in sample]) for sample in
                 rng.integers(len(names), size=(bootstrap, len(names)))]
        intervals = {}
        for field in ("backing_bytes", "value_reread_total_bytes", "projected_backing_bytes"):
            data = np.array([r[field] / r["dense_bytes"] for r in rows])
            tails = [percentile(data[draw], .95) for draw in draws]
            intervals[field] = [percentile(tails, .025), percentile(tails, .975)]
        summary["prompt_clustered_p95_95_intervals"] = intervals
    return summary


def publish(args):
    rows = []
    for path in args.inputs:
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt") as source:
            rows.extend(json.loads(line) for line in source)
    rows.sort(key=identity)
    expected = {}
    floors = {}
    for cohort in ("original", "follow-up"):
        old, floor = controls(args.artifacts, cohort)
        expected.update(old)
        floors.update(floor)
    if len(rows) != 7168 or set(map(identity, rows)) != expected.keys():
        raise ValueError("expected all 7,168 unique held-out groups on the archived identities")
    for r in rows:
        ident = identity(r)
        fixed = expected[ident]
        if (not r["verified"] or r["dense_bytes"] != 512 * r["position"] or sum(r["width_rows"]) != r["position"]
                or r["retention_floor"] != floors[ident] or r["fixed_refined_keys"] != fixed["refined_keys"]
                or r["fixed_key_bytes"] != fixed["key_bytes"] or r["fixed_batches"] != fixed["refinement_batches"]
                or r["fixed_backing_bytes"] != fixed["logical_kv_bytes"]
                or len(r["certified_per_head"]) != 6 or not all(0. <= x <= TARGET for x in r["certified_per_head"])
                or r["certified_upper"] != max(r["certified_per_head"]) or not 0. <= r["numeric_upper"] <= down(NUMERIC_BUDGET)
                or not 0. <= r["error"] <= r["certified_upper"] + 1e-12
                or r["backing_bytes"] != r["key_bytes"] + r["value_bytes"] + r["norm_bytes"]
                or r["projected_backing_bytes"] != r["fixed_key_bytes"] + r["value_bytes"] + NORM_BYTES
                or r["value_reread_total_bytes"] != r["backing_bytes"] + r["value_reread_bytes"]
                or r["bin_value_reread_total_bytes"] != r["value_reread_total_bytes"] + r["bin_reread_bytes"]
                or r["exact_key_spill_total_bytes"] != r["bin_value_reread_total_bytes"] + r["exact_key_reread_bytes"]):
            raise ValueError(f"inconsistent certificate or costs {identity(r)}")
    if not args.from_archive:
        with args.ledger.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as packed:
            with io.TextIOWrapper(packed, encoding="utf-8", newline="") as out:
                for row in rows:
                    out.write(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")
    elif args.inputs != [args.ledger]:
        raise ValueError("--from-archive expects the single published ledger as input")
    inputs = ["kv_decoder_trace_manifest_16k.json", "kv_decoder_trace_manifest_16k_follow_up.json",
              "kv_decoder_channel_rank_suffix_groups_16k.jsonl.gz",
              "kv_decoder_channel_rank_suffix_groups_16k_follow_up.jsonl.gz", "kv_decoder_uncertainty_groups_16k.jsonl.gz"]
    panels = {f"{cohort}/{workload}": panel([r for r in rows if (r["cohort"], r["workload"]) == (cohort, workload)],
                                           bootstrap=2048)
              for cohort, workload in sorted({(r["cohort"], r["workload"]) for r in rows})}
    summary = {
        "scope": "Previously examined nominal-16K groups, one layer, KV head and query position per group, six heads.",
        "record_rows": RECORD, "key_cell_bits": 8, "value_bits": list(WIDTHS),
        "target_error_over_vmax": 0.05, "maximum_arithmetic_budget": NUMERIC_BUDGET,
        "value_append_budget": VALUE_BUDGET, "percentiles": "median and nearest-rank p95 across group-level ratios",
        "bootstrap": "Within each cohort/workload, 2,048 whole-prompt resamples, seed 20261130, percentile intervals.",
        "hard_band": "published exact-mass retention lower bound strictly above 80% at 128-row granularity",
        "accounting": {
            "backing_bytes": "Selective 8-bit ranked key stream, adaptive packed V (payload, FP32 scales, byte tags) and a 16-byte norm pair. The current K/V pair is local and temporary arrays stay resident.",
            "value_reread_total_bytes": "Backing plus one full packed-V reread for each key refinement batch, exact-shift retry, and extra precision completion.",
            "bin_value_reread_total_bytes": "Also reread selected records' original cell codes and extrema once per selection.",
            "exact_key_spill_total_bytes": "Also reread a full represented key stream for each exact-shift retry if reconstructed keys cannot be retained. Remaining scratch and score intervals stay resident in these variants.",
            "aligned_backing_bytes": "Separate packed V streams, norm and base key streams aligned to 128 bytes, with padded rank records and per-batch directory lines.",
            "fixed_backing_bytes": "Previously certified 8-bit selective rank keys and fixed INT8 values.",
            "projected_backing_bytes": "Archived fixed-INT8 key reads plus this query's adaptive-V scan and norm pair. This projection holds the fixed-INT8 refinement decisions constant.",
            "precision_completion": "When a finite target or numeric acceptance check fails, charge a fresh full packed key pass and refine the exact-shifted integer-weighted mean using directed Decimal mass intervals.",
        },
        "ledger_sha256": sha256(args.ledger.read_bytes()).hexdigest(),
        "input_sha256": {name: sha256((args.artifacts / name).read_bytes()).hexdigest() for name in inputs},
        "all": panel(rows), "panels": panels,
    }
    args.summary.write_text(json.dumps(summary, allow_nan=False, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(required=True)
    run = actions.add_parser("replay")
    run.add_argument("traces", type=Path)
    run.add_argument("cohort", choices=("original", "follow-up"))
    run.add_argument("output", type=Path)
    run.add_argument("--artifacts", type=Path, default=Path("artifacts"))
    run.add_argument("--prompt", action="append")
    run.add_argument("--layer", action="append", type=int)
    run.add_argument("--audit-per-prompt", type=int, default=1)
    run.set_defaults(action=replay)
    report = actions.add_parser("publish")
    report.add_argument("ledger", type=Path, help="deterministic gzip output")
    report.add_argument("summary", type=Path)
    report.add_argument("inputs", nargs="+", type=Path, help="the component JSONL runs, or the published ledger")
    report.add_argument("--from-archive", action="store_true", help="regenerate the summary from the published ledger")
    report.add_argument("--artifacts", type=Path, default=Path("artifacts"))
    report.set_defaults(action=publish)
    args = parser.parse_args()
    if getattr(args, "audit_per_prompt", 1) < 0:
        parser.error("the number of directed audits must be nonnegative")
    args.action(args)


if __name__ == "__main__":
    main()
