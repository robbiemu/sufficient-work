#!/usr/bin/env python3
"""Check BF16 rank fields against an independent sorted codeword table."""

import argparse
from dataclasses import replace
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from kv_bf16_rank_suffix import BF16_MAX, RankSuffix, bf16_bin_orders, decode_rank_record, encode_rank_record
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from replay_kv_channel_bins import ChannelBins, bin_endpoints, run as run_raw_bins
from replay_kv_channel_rank_suffix import DESCRIPTOR_BYTES, RECORD, RankedKeys, append_stream, run
from replay_kv_coded_value_scan import audit_group as audit_coded_values, encode as encode_coded_values
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_refined_key_scan import TARGET, Values, bf16_words, encode_values


def audit_fields():
    # Count down the negative finite bit patterns and up the positive ones.
    words = np.r_[np.arange(0xff7f, 0x7fff, -1), np.arange(0x7f80)].astype(np.uint16)
    values = expand_bf16(words)
    samples = np.r_[values, np.nextafter(values, -np.inf), np.nextafter(values, np.inf),
                    (values[:-1] + values[1:]) / 2, -0., 0., -1e-310, 1e-310, -np.inf, np.inf]
    lows, highs = samples[samples <= BF16_MAX], samples[samples >= -BF16_MAX]
    first = bf16_bin_orders(lows, np.full_like(lows, BF16_MAX))[0]
    last = bf16_bin_orders(np.full_like(highs, -BF16_MAX), highs)[1]
    np.testing.assert_array_equal(first, np.searchsorted(values, lows, side="left") + 0x80)
    np.testing.assert_array_equal(last, np.searchsorted(values, highs, side="right") + 0x7f)
    lower, upper = np.full_like(values, -BF16_MAX), np.full_like(values, BF16_MAX)
    payload = encode_rank_record(words, lower, upper)
    np.testing.assert_array_equal(decode_rank_record(payload, lower, upper), words)

    rng = np.random.default_rng(20261130)
    mixed = []
    for count in (0, 3, 11, 16, 41, 50, 128, 133, 1013, 16384):
        middle = rng.integers(0, len(words), count)
        left = np.maximum(0, middle - rng.integers(0, 5000, count))
        right = np.minimum(len(words) - 1, middle + rng.integers(0, 4000, count))
        left[::7] = right[::7] = middle[::7]
        left[1::7], right[1::7] = 0, len(words) - 1
        mixed.append((words[middle], values[left], values[right]))
    mixed.insert(2, None)
    suffix = RankSuffix.from_records(mixed)
    for index, field in enumerate(mixed):
        if field is not None:
            np.testing.assert_array_equal(suffix.read(index, field[1], field[2]), field[0])
    for _ in range(32):
        selected = np.flatnonzero(rng.integers(0, 2, len(mixed)))
        indices = np.unique(np.r_[selected, selected + 1])
        payload_bytes = set()
        padded = 0
        for record in selected:
            start, stop = map(int, suffix.offsets[record:record + 2])
            payload_bytes.update(range(start, stop))
            padded += ((stop - start + 127) // 128) * 128
        directory = 128 * len({4 * i // 128 for i in indices})
        assert suffix.read_cost(selected) == (4 * len(indices), len(payload_bytes))
        assert suffix.read_cost(selected, line=128) == (directory, 128 * len({i // 128 for i in payload_bytes}))
        assert suffix.read_cost(selected, line=128, pad_records=True) == (directory, padded)
    return {"directed_endpoint_checks": len(lows) + len(highs), "distinct_finite_word_checks": len(words),
            "mixed_width_word_checks": sum(len(record[0]) for record in mixed if record is not None),
            "aligned_ledger_batch_checks": 32}


def audit_fallback():
    width, count = 128, 259
    query = np.zeros((6, width))
    query[:, 0], query[:, 1] = 2.**60, 1.
    keys, values = (np.zeros((count + 1, width)) for _ in range(2))
    keys[:, 0] = 2.**60
    keys[:, 1] = np.resize(np.array([-1., -0., 0., 1., 2., 3., 4.]), count + 1)
    values[:, 0] = np.resize(np.array([0., 1., -1.]), count + 1)
    words = bf16_words(keys)
    stream, norms = encode_values(values[:count])
    coded = Values.read(stream, norms[:, count], count, values[-1])
    exact = dense_reference_bounds(query, keys, values)
    zero_stream, zero_norms = encode_values(np.zeros_like(values[:count]))
    zero = Values.read(zero_stream, zero_norms[:, count], count, np.zeros(width))
    retry_streams, retry_norms = encode_coded_values(values[:count])
    retry_ledger = audit_coded_values(query, keys, values, retry_streams, retry_norms[:, count], directed=False)
    for entry in retry_ledger["methods"].values():
        assert entry["verified"] and entry["exact_shift_retry"] and entry["key_scans"] == 2
        assert entry["key_bytes"] == 2 * count * 2 * width
        assert entry["logical_bytes"] == entry["key_bytes"] + entry["value_bytes"] + entry["norm_bytes"]
    results = {}
    for bits in (8, 9, 10):
        bins = ChannelBins.encode(words[:256], bits)
        bins = replace(bins, raw_record=np.array([True, False]))
        packed, bounds = RankedKeys.encode(words[:256], bins)
        assert len(packed.fields.low_byte) == len(packed.raw_exceptions) == 1
        assert packed.suffix.offsets[0] == packed.suffix.offsets[1]
        packed.verify_words(words[:256], bounds)
        certified, ledger = run(query, words[count], words[256:count], coded, packed, count)
        assert ledger["raw_sealed_records"] == 1 and ledger["tail_rows"] == 3
        assert ledger["refined_keys"] == 128 and ledger["exact_integer_retry"]
        assert ledger["rank_payload_read"] > 0 and ledger["rank_directory_read"] == 8
        assert ledger["aligned_rank_directory_read"] == 128 and ledger["padded_rank_payload_read"] % 128 == 0
        reference = float(reference_error_bounds(certified.output, exact)[1].max())
        assert reference <= certified.upper.max() <= TARGET
        with np.errstate(divide="raise", invalid="raise"):
            zero_cert, zero_ledger = run(query, words[count], words[256:count], zero, packed, count)
            raw_zero_cert, raw_zero_ledger = run_raw_bins(query, words, zero, bins)
        for result in (zero_cert, raw_zero_cert):
            assert np.all(result.output == 0.) and np.all(result.upper == 0.)
        assert zero_ledger["refined_keys"] == raw_zero_ledger["refined_keys"] == 0
        assert not zero_ledger["exact_integer_retry"] and not raw_zero_ledger["exact_retry"]
        results[bits] = {"directed_error_upper": reference, "certified_upper": float(certified.upper.max()),
                         "ledger": ledger, "zero_norm_checked": True}
    return results


def audit_interoperability():
    # Both arithmetic paths enclose this exact grid cell. Cancellation at
    # the upper endpoint expands the binary32 result by more BF16 ordinals.
    low, high = -2**20, 2**20
    code, levels = 127, 255
    a = np.full(8, low, dtype=np.float32)
    b = np.full_like(a, high)
    d = b - a

    def directed32(x, direction):
        return np.nextafter(np.asarray(x, dtype=np.float32), np.float32(direction))

    def end(sign, offset):
        span = directed32(d, sign)
        product = directed32(span * np.float32(code + offset), sign)
        quotient = directed32(product / np.float32(levels), sign)
        return directed32(a + quotient, sign)

    lo32, hi32 = np.maximum(a, end(-np.inf, -.5)), np.minimum(b, end(np.inf, .5))
    lo64, hi64 = bin_endpoints(a.astype(np.float64), b.astype(np.float64), np.full(8, code), 8)
    exact_lower = low + (high - low) * Fraction(2 * code - 1, 2 * levels)
    exact_upper = low + (high - low) * Fraction(2 * code + 1, 2 * levels)
    counts = []
    for lower, upper in ((lo64, hi64), (lo32, hi32)):
        assert Fraction.from_float(float(lower[0])) <= exact_lower <= exact_upper <= Fraction.from_float(float(upper[0]))
        first, last = bf16_bin_orders(lower, upper)
        counts.append(int(last[0]) - int(first[0]) + 1)
    assert counts == [30274, 33986]
    word = bf16_words(np.full(8, -1.))
    stream = encode_rank_record(word, lo64, hi64)
    assert len(stream) == 15
    np.testing.assert_array_equal(decode_rank_record(stream, lo64, hi64), word)
    try:
        decode_rank_record(stream, lo32, hi32)
    except ValueError:
        pass
    else:
        raise AssertionError("the differing ordinal widths should reject the record length")
    return {"binary64_cell_words": counts[0], "binary32_cell_words": counts[1],
            "binary64_rank_bits": 15, "binary32_rank_bits": 16}


def entries(path):
    rows = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        for line in stream:
            row = json.loads(line)
            key = tuple(row[k] for k in ("prompt", "layer", "position", "group"))
            if key in rows:
                raise ValueError(f"duplicate replay group {key} in {path}")
            rows[key] = row
    return rows


def audit_pair(rank_path, raw_path):
    rank, raw = entries(rank_path), entries(raw_path)
    if rank.keys() != raw.keys():
        raise ValueError("paired rank and raw-backing replays used different query groups")
    comparisons, directed = 0, 0
    max_difference = 0.
    for key, row in rank.items():
        backed = raw[key]["methods"]
        for bits, packed in row["methods"].items():
            reference = backed[bits]
            max_difference = max(max_difference, abs(reference["error"] - packed["error"]))
            assert packed["refined_keys"] == reference["refined_keys"]
            assert packed["exact_integer_retry"] == reference["exact_retry"]
            assert packed["certified_upper"] == reference["certified_upper"]
            assert packed["raw_sealed_records"] == reference["raw_sealed_records"]
            assert packed.get("directed_error_upper") == reference.get("directed_error_upper")
            assert packed["raw_backing_key_bytes"] - reference["key_bytes"] == DESCRIPTOR_BYTES - 16
            assert packed["raw_backing_stored_key_bytes"] - reference["stored_key_bytes"] == DESCRIPTOR_BYTES - 16
            comparisons += 1
            directed += "directed_error_upper" in packed
    assert max_difference <= 1e-12
    return {"groups": len(rank), "width_group_comparisons": comparisons, "directed_comparisons": directed,
            "max_observed_error_normalization_difference": max_difference,
            "inputs": {path.name: sha256(path.read_bytes()).hexdigest() for path in (rank_path, raw_path)}}


def audit_maxima(trace_root, rank_path):
    rows = entries(rank_path)
    reference = {}
    validated = {}
    results = {}
    by_workload = sorted({r["workload"] for r in rows.values()})
    for workload in by_workload:
        panel = {key: row for key, row in rows.items() if row["workload"] == workload}
        methods = next(iter(panel.values()))["methods"]
        results[workload] = {}
        for width in methods:
            cases = {}
            for field in ("error", "certified_upper"):
                key, row = max(panel.items(), key=lambda item: item[1]["methods"][width][field])
                method = row["methods"][width]
                if (key, width) not in validated:
                    prompt, layer, count, group = key
                    with np.load(trace_root / prompt / f"layer_{layer:02d}.npz", allow_pickle=False) as data:
                        slot = int(np.flatnonzero(data["query_positions"] == count)[0])
                        query = expand_bf16(data["q"][slot, 6 * group:6 * (group + 1)])
                        word = np.ascontiguousarray(data["k"][:count + 1, group])
                        value = expand_bf16(data["v"][:count + 1, group])
                    stream, norms = encode_values(value[:-1])
                    coded_value = Values.read(stream, norms[:, count], count, value[-1])
                    cache, _ = append_stream(word[:-1], int(width))
                    tail = word[count // RECORD * RECORD:count]
                    result, ledger = run(query, word[-1], tail, coded_value, cache, count)
                    if key not in reference:
                        reference[key] = dense_reference_bounds(query, expand_bf16(word), value)
                    _, high = reference_error_bounds(result.output, reference[key])
                    upper = float(high.max())
                    assert upper <= result.upper.max() == method["certified_upper"] <= TARGET
                    assert ledger["refined_keys"] == method["refined_keys"] and ledger["key_bytes"] == method["key_bytes"]
                    validated[key, width] = upper
                cases[field] = {
                    "prompt": key[0], "layer": key[1], "position": key[2], "group": key[3],
                    "observed_error": method["error"], "certified_upper": method["certified_upper"],
                    "directed_error_upper": validated[key, width],
                }
            results[workload][width] = cases
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path, nargs=2, action="append", metavar=("RANK_JSONL", "RAW_JSONL"), default=[])
    parser.add_argument("--maxima", type=Path, nargs=2, action="append", metavar=("TRACES", "RANK_JSONL"), default=[])
    args = parser.parse_args()
    report = {"seed": 20261130, "rank_fields": audit_fields(), "fallback": audit_fallback(),
              "interoperability": audit_interoperability(),
              "paired_replays": [audit_pair(rank, raw) for rank, raw in args.compare],
              "directed_maxima": [audit_maxima(traces, rank) for traces, rank in args.maxima]}
    print(json.dumps(report, indent=2))
