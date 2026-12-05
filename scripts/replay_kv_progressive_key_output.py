#!/usr/bin/env python3
"""Stream exact values for the rows revealed by the progressive key reader."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import down, norm_bounds, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from replay_kv_centered_summary import (
    GLOBAL_STATE_BYTES, HEADS, MANIFEST, PAGE, TARGET, WIDTH, State,
    close_interval, nearest_rank, norm_upper, opened_terms, positive_total_upper,
)
from replay_kv_progressive_key_mass import Cache, decode, online, serialized_pages, unpack


def retained_output(cache, q, key_words, values, packed_values, scale_before_local, one_in, *, force_exact=False):
    scale = max(scale_before_local, norm_bounds(values[-1:])[0][0])
    if not scale > 0:
        raise ValueError("the replay requires a positive original value scale")
    state = None
    pivot = None
    visible_rows = np.zeros(len(values), dtype=bool)
    batches = 0

    def consume(row_ids, words, score_interval):
        nonlocal state, pivot, batches
        if visible_rows[row_ids].any() or not np.array_equal(words, key_words[row_ids]):
            raise ArithmeticError("reveal does not match the archived keystream")
        visible_rows[row_ids] = True
        _, log_lo, log_hi = score_interval
        if pivot is None:
            pivot = log_hi.max(axis=0)
        lo, hi = close_interval(log_lo.T, log_hi.T, pivot)
        lo, hi = lo[:, None, :], hi[:, None, :]
        terms = opened_terms(lo, positive_total_upper(hi), values[row_ids][None])
        if state is None:
            state = State(terms, scale)
        else:
            state.add(terms)
        batches += 1

    omitted, miss_upper, base = online(cache, key_words[-1], np.ascontiguousarray(q.T), one_in,
                                      visible=consume, force_exact=force_exact)
    expected_omitted = np.repeat(omitted.ravel(), 2)
    if not np.array_equal(~visible_rows[:len(expected_omitted)], expected_omitted):
        raise ArithmeticError("retained values do not match the key certificate")
    if not visible_rows[len(expected_omitted):].all():
        raise ArithmeticError("the tail must always participate in the exact stream")
    y, retained_bound = state.candidate()
    if y is None:
        raise ArithmeticError("unrepresentable retained normalizer")
    # The full output lies on a segment from retained attention to an omitted
    # conditional mean. That endpoint has norm at most the original Vmax.
    output_norm = up(norm_upper(y) / scale)
    mixture = up(up(up(1.0 - miss_upper) * retained_bound)
                 + up(miss_upper * up(1.0 + output_norm)))
    bound = np.maximum(retained_bound, mixture)
    seen_records = visible_rows[:len(expected_omitted)].reshape(-1, PAGE).any(axis=1)
    exact_tail = len(visible_rows) - len(expected_omitted)
    values_paired = int(visible_rows.sum()) * 256
    values_full = (int(seen_records.sum()) * PAGE + exact_tail) * 256
    payload, raw, fixed_v = serialized_pages(packed_values)
    pairs = visible_rows[:len(expected_omitted)].reshape(-1, PAGE // 2, 2)
    pair_counts = pairs.any(axis=2).sum(axis=1)
    # The exponent nibbles, high bits and low bits of two rows each occupy
    # one aligned 128 B line. Read the page's escape trailer when any pair
    # is present. A raw page's directory entry already gives its type.
    exact_packed_v = fixed_v + 256 + int(payload.sum())
    paired_packed_v = (fixed_v + 256 + int(np.sum(
        np.where(raw, 512 * pair_counts, 384 * pair_counts + (pair_counts > 0) * (payload - 24_576))
    )))
    record_packed_v = fixed_v + 256 + int(payload[seen_records].sum())
    meta = 16  # original value scale endpoints
    spill = (2 * batches + 1) * GLOBAL_STATE_BYTES
    bill = {
        "dense_bf16": len(values) * 512,
        "dense_packed_keys": base["exact_bytes"] + 256 + len(values) * 256,
        "key_bytes": base["read_bytes"] + 256,
        "values_paired": values_paired,
        "values_128_record": values_full,
        "modeled_paired_resident": base["read_bytes"] + 256 + meta + values_paired,
        "modeled_128_record_resident": base["read_bytes"] + 256 + meta + values_full,
        "running_output_spill_bytes": spill,
        "modeled_128_record_spilled": base["read_bytes"] + 256 + meta + values_full + spill,
        "dense_packed_kv": base["exact_bytes"] + 256 + exact_packed_v,
        "modeled_packed_paired_resident": base["read_bytes"] + 256 + meta + paired_packed_v,
        "modeled_packed_128_record_resident": base["read_bytes"] + 256 + meta + record_packed_v,
        "modeled_packed_128_record_spilled": base["read_bytes"] + 256 + meta + record_packed_v + spill,
    }
    return y, bound, {
        **bill, "batches": batches, "retained_rows": int(visible_rows.sum()),
        "kept_value_records": int(seen_records.sum()), "sealed_records": len(seen_records),
        "miss_mass_upper": miss_upper.tolist(), "retained_error_upper": retained_bound.tolist(),
    }


def summarize(rows):
    output = []
    for workload in ("pg19", "ruler"):
        for one_in in sorted({r["one_in"] for r in rows}):
            chosen = [r for r in rows if r["workload"] == workload and r["one_in"] == one_in]
            if not chosen:
                continue
            result = {
                "workload": workload, "one_in": one_in, "groups": len(chosen),
                "active_completions": sum(r["completed"] for r in chosen),
                "largest_issued": max(max(r["issued_error"]) for r in chosen),
                "largest_diagnostic": max(max(r["diagnostic_error"]) for r in chosen),
            }
            for key in ("modeled_paired_resident", "modeled_128_record_resident", "modeled_128_record_spilled"):
                result[f"{key}_p95_over_dense_bf16"] = nearest_rank(
                    [r[key] / r["dense_bf16"] for r in chosen], .95
                )
                result[f"{key}_p95_over_dense_packed_keys"] = nearest_rank(
                    [r[key] / r["dense_packed_keys"] for r in chosen], .95
                )
            for key in ("modeled_packed_paired_resident", "modeled_packed_128_record_resident",
                        "modeled_packed_128_record_spilled"):
                result[f"{key}_p95_over_dense_packed_kv"] = nearest_rank(
                    [r[key] / r["dense_packed_kv"] for r in chosen], .95
                )
            output.append(result)
    return output


def run(args):
    rows = []
    manifest = json.loads(MANIFEST.read_text())
    for pno, prompt in enumerate(manifest["prompts"]):
        for layer in manifest["layers"]:
            filename = f"layer_{layer:02d}.npz"
            archive = args.captures / prompt["id"] / filename
            if sha256(archive.read_bytes()).hexdigest() != prompt["layer_file_sha256"][filename]:
                raise ArithmeticError("capture digest changed")
            with np.load(archive) as data:
                if data["query_positions"].tolist() != prompt["query_positions"]:
                    raise ArithmeticError("capture position differs from manifest")
                for group in range(2):
                    cache = Cache()
                    packed_values = Cache(adaptive=False)
                    scale_lower = 0.0
                    kw = data["k"][:, group]
                    vw = data["v"][:, group]
                    val = decode(vw)
                    for index, position in enumerate(prompt["query_positions"]):
                        new_values = val[cache.n:position]
                        if len(new_values):
                            scale_lower = max(scale_lower, norm_bounds(new_values)[0].max())
                        packed_values.append(vw[cache.n:position])
                        cache.append(kw[cache.n:position])
                        if index == 0 or position // PAGE != prompt["query_positions"][index - 1] // PAGE:
                            if not np.array_equal(unpack(packed_values), vw[:position]):
                                raise ArithmeticError("lossless value packing changed an input word")
                        query = decode(data["q"][index, group * HEADS:(group + 1) * HEADS])
                        local_keys, causal_values = kw[:position + 1], val[:position + 1]
                        keys = decode(local_keys)
                        score = query @ keys.T / np.sqrt(WIDTH)
                        weight = np.exp(score - score.max(axis=1, keepdims=True))
                        dense = (weight @ causal_values) / weight.sum(axis=1, keepdims=True)
                        scale = np.linalg.norm(causal_values, axis=1).max()
                        reference = None
                        if args.audit and layer == 0 and group == pno % 2 and index == 0:
                            reference = dense_reference_bounds(query, keys, causal_values)
                        for denominator in args.one_in:
                            y, upper, receipt = retained_output(
                                cache, query, local_keys, causal_values, packed_values, scale_lower, denominator
                            )
                            completion = bool(np.any(upper > down(TARGET)))
                            if completion:
                                y, upper, retry = retained_output(
                                    cache, query, local_keys, causal_values, packed_values, scale_lower,
                                    denominator, force_exact=True
                                )
                                for key in (name for name in receipt if name.startswith("modeled_")):
                                    receipt[key] += retry[key]
                                receipt["completion_receipt"] = retry
                            error = np.linalg.norm(y - dense, axis=1) / scale
                            if np.any(upper > down(TARGET)) or np.any(error > upper + 1e-12):
                                raise ArithmeticError("the complete reader did not certify its actual BF16 return")
                            audit = None
                            if reference is not None:
                                _, independent = reference_error_bounds(y, reference)
                                if np.any(independent > upper):
                                    raise ArithmeticError("dense enclosure exceeds the emitted bound")
                                audit = independent.tolist()
                            rows.append({
                                "one_in": denominator, "prompt": prompt["id"], "workload": prompt["workload"],
                                "layer": layer, "group": group, "position": position, "completed": completion,
                                "issued_error": upper.tolist(), "diagnostic_error": error.tolist(),
                                "directed_audit_error": audit, **receipt,
                            })
            print(prompt["id"], layer, len(rows), flush=True)
    totals = summarize(rows)
    args.output.write_text(json.dumps({"schema": 1, "numpy": np.__version__, "summary": totals, "rows": rows},
                                      indent=2, allow_nan=False) + "\n")
    print(json.dumps(totals, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("captures", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--one-in", type=int, nargs="+", default=[40, 100])
    parser.add_argument("--audit", action="store_true")
    run(parser.parse_args())


if __name__ == "__main__":
    main()
