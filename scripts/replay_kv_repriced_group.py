#!/usr/bin/env python3
"""Directly replay the last repricing-only member of the 16K logical-byte union."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from analyze_kv_lattice_followup import ARTIFACTS, INPUTS, read_groups
from analyze_kv_lattice_frontier import identity
from analyze_kv_mixed_rank_coverage import price
from kv_cert_intervals import down, scores
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_mixed_rank_native import pack_keys
from replay_kv_channel_bins import bin_endpoints
from replay_kv_channel_rank_suffix import RECORD
from replay_kv_decoder_certificates import NORM_BYTES, TOLERANCE, global_norms, key_scan, shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_guarded_e8_values import exact_key_size, read_input


TARGET = dict(cohort="follow-up", workload="pg19", prompt="pg19-test-5962", layer=19, position=16385, group=0)


def replay(args):
    count = TARGET["position"]
    keys, value_words, queries, layer_hash = read_input(args, TARGET, count)
    packed = pack_keys(keys[:count], mixed_library=args.mixed_library)
    valid = np.flatnonzero(~packed.raw_tag)
    lo, hi, codes = packed.fields.fields(slice(len(valid)))
    lower, upper = bin_endpoints(lo, hi, codes, packed.fields.bits)
    # Build the actual key array from the directory, bins and mixed ranks.
    sealed = len(packed.raw_tag) * RECORD
    reconstructed = np.empty_like(keys)
    blocks = reconstructed[:sealed].reshape(len(packed.raw_tag), RECORD, keys.shape[1])
    blocks[packed.raw_tag] = packed.raw_exceptions
    for index, record in enumerate(valid):
        blocks[record] = packed.suffix.read(record, lower[index], upper[index])
    reconstructed[sealed:] = keys[sealed:]  # Raw tail and local pair
    if not np.array_equal(reconstructed, keys):
        raise ArithmeticError("the decoded mixed key suffix changed BF16 words")

    raw = expand_bf16(value_words)
    q, k = queries[count], expand_bf16(reconstructed)
    cap_lo, cap_hi, _, _ = global_norms(raw)
    score_intervals = scores(q, k)
    weights = shifted_weights(score_intervals, score_intervals[1].max(axis=1))
    fetched, output, order = key_scan(raw, weights, cap_hi, down(down(TOLERANCE) * cap_lo), block=1)
    if fetched is None:
        raise ArithmeticError("the prior exact-value policy did not certify")
    _, error_upper = reference_error_bounds(output, dense_reference_bounds(q, k, raw))
    if np.any(error_upper > down(TOLERANCE)):
        raise ArithmeticError("independent directed dense check failed")

    key_bytes = exact_key_size(packed, count)
    value_bytes = 2 * raw.shape[1] * fetched
    total = key_bytes + value_bytes + NORM_BYTES
    key = identity(TARGET)
    inputs = ("mixed_keys", "frontier", "page_controls", "finite", "compositions")
    priced = price(key, *(read_groups(args.artifacts / INPUTS[name])[key] for name in inputs))
    if total != priced["policies"]["exact_v1"][0] or 100 * total > 44 * priced["dense"]:
        raise ArithmeticError("direct logical bill differs from the qualifying archived price")
    return {
        "scope": "retrospectively selected query; all historical exact keys and individually selected raw values",
        "identity": TARGET, "source_layer_sha256": layer_hash,
        "historical_key_bytes": key_bytes, "historical_value_rows": fetched,
        "historical_value_bytes": value_bytes, "norm_bytes": NORM_BYTES, "logical_bytes": total,
        "dense_bytes": priced["dense"], "logical_percent_dense": 100 * total / priced["dense"],
        "archived_exact_v1_repriced_bytes": priced["policies"]["exact_v1"][0],
        "selected_value_rows_sha256": sha256(np.asarray(order[:fetched], dtype="<u4").tobytes()).hexdigest(),
        "directed_output_error_upper_per_head": error_upper.tolist(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--follow-up", required=True, type=Path)
    parser.add_argument("--mixed-library", required=True, type=Path)
    parser.add_argument("--artifacts", default=ARTIFACTS, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.set_defaults(scope="all")
    args = parser.parse_args()
    args.output.write_text(json.dumps(replay(args), indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
