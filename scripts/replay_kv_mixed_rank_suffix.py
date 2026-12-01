#!/usr/bin/env python3
"""Count and independently witness mixed-radix BF16 rank suffixes on pinned keys."""

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import io
import json
from math import prod
from pathlib import Path
from time import perf_counter

import numpy as np

from kv_bf16_rank_suffix import (
    DIRECTORY_BYTES, RankSuffix, _RANK_BITS, _restore_words, _word_order, bf16_bin_orders,
)
from kv_trace_provenance import LAYER_FILES, cohort_manifest, prompt_layer_hashes, verified_layer
from replay_kv_channel_bins import ChannelBins, bin_endpoints
from replay_kv_channel_rank_suffix import ALIGNMENT, base_lengths
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import KEY_BYTES, RECORD, WIDTH, prompts
from replay_kv_page_value_residuals import IDENTITY, matched_keys
from replay_kv_refined_key_scan import line_bytes
from summarize_kv_certificate_rows import describe


RADIX_GROUP = 8
CHUNK = 8
BITS = 8
U64_MAX = np.uint64((1 << 64) - 1)
FINITE_WORDS = np.r_[np.arange(0xff7f, 0x7fff, -1), np.arange(0x7f80)].astype(np.uint16)
FINITE_REALS = expand_bf16(FINITE_WORDS)


def bit_lengths_u64(values):
    remaining = values
    high_bits = np.zeros(values.shape, dtype=np.uint8)
    for shift in (32, 16):
        high = remaining >> shift
        large = high != 0
        remaining = np.where(large, high, remaining)
        high_bits += np.where(large, shift, 0).astype(np.uint8)
    return high_bits + _RANK_BITS[remaining]


def mixed_group_widths(radices):
    # A finite BF16 radix is at most 65,280. Each four-coordinate product
    # fits uint64. Detect a potentially overflowing eight-coordinate product
    # before multiplying it, then count that width with arbitrary precision.
    left = np.prod(radices[..., :4], axis=-1, dtype=np.uint64)
    right = np.prod(radices[..., 4:], axis=-1, dtype=np.uint64)
    wide = left > U64_MAX // right
    compact = np.ones_like(left)
    np.multiply(left, right, out=compact, where=~wide)
    widths = bit_lengths_u64(compact - 1)
    widths[wide] = np.fromiter(
        ((int(a) * int(b) - 1).bit_length() for a, b in zip(left[wide], right[wide])),
        dtype=np.uint8, count=np.count_nonzero(wide),
    )
    return widths, wide


def field_blocks(first, last):
    for low_row, high_row in zip(first, last):
        for start in range(0, len(low_row), RADIX_GROUP):
            columns = slice(start, start + RADIX_GROUP)
            bases = tuple(map(int, low_row[columns]))
            radices = tuple(int(top) - bottom + 1 for top, bottom in zip(high_row[columns], bases))
            yield bases, radices


def pack_reference(words, first, last):
    """Pack row-local blocks into a record, low radix and low bit first."""
    order = iter(map(int, _word_order(words).ravel()))
    payload = bytearray()
    buffer = held = bits = 0
    for bases, radices in field_blocks(first, last):
        ranks = tuple(next(order) - base for base in bases)
        code = 0
        for rank, radix in reversed(tuple(zip(ranks, radices))):
            if not 0 <= rank < radix:
                raise ValueError("BF16 word outside its numeric bin")
            code = code * radix + rank
        width = (prod(radices) - 1).bit_length()
        buffer |= code << held
        held += width
        bits += width
        while held >= 8:
            payload.append(buffer & 255)
            buffer >>= 8
            held -= 8
    if held:
        payload.append(buffer)
    return bytes(payload), bits


def unpack_reference(payload, first, last):
    """Decode exact words from one byte-aligned record."""
    order = np.empty(first.shape, dtype=np.uint16)
    flat = order.ravel()
    cursor = index = 0
    for bases, radices in field_blocks(first, last):
        capacity = prod(radices)
        width = (capacity - 1).bit_length()
        if width:
            stop = cursor + width
            if stop > len(payload) * 8:
                raise ValueError("truncated mixed-radix payload")
            chunk = int.from_bytes(payload[cursor // 8:(stop + 7) // 8], "little")
            code = (chunk >> (cursor % 8)) & ((1 << width) - 1)
            cursor = stop
        else:
            code = 0
        if code >= capacity:
            raise ValueError("unused mixed-radix codeword")
        for base, radix in zip(bases, radices):
            code, rank = divmod(code, radix)
            flat[index] = base + rank
            index += 1
    if (cursor + 7) // 8 != len(payload) or (cursor % 8 and payload[-1] >> (cursor % 8)):
        raise ValueError("mixed-radix record has extra bytes or nonzero padding")
    return _restore_words(order)


def audit_record(words, lower, upper, counted_bytes=None):
    """Independent sorted finite-word and positional-integer witness."""
    first, last = bf16_bin_orders(lower, upper)
    left = np.searchsorted(FINITE_REALS, lower, side="left")
    right = np.searchsorted(FINITE_REALS, upper, side="right")
    np.testing.assert_array_equal(first, left + 0x80)
    np.testing.assert_array_equal(last, right + 0x7f)
    payload, bits = pack_reference(words, first, last)
    np.testing.assert_array_equal(unpack_reference(payload, first, last), words)
    order = np.empty(1 << 16, dtype=np.uint16)
    order[FINITE_WORDS] = np.arange(len(FINITE_WORDS), dtype=np.uint16)
    encoded = int.from_bytes(payload, "little")
    pos = 0
    expected_group_widths = []
    for word_row, low_row, high_row in zip(words, left, right):
        for start in range(0, len(word_row), RADIX_GROUP):
            columns = slice(start, start + RADIX_GROUP)
            capacity, code = 1, 0
            for word, lo, hi in zip(word_row[columns], low_row[columns], high_row[columns]):
                rank = int(order[word]) - int(lo)
                assert 0 <= rank < hi - lo
                code += capacity * rank
                capacity *= int(hi - lo)
            width = (capacity - 1).bit_length()
            assert (encoded >> pos) & ((1 << width) - 1) == code
            expected_group_widths.append(width)
            pos += width
    assert pos == bits and encoded >> pos == 0
    capacities = (right - left).astype(np.uint32)
    padded_columns = (-words.shape[-1]) % RADIX_GROUP
    capacities = np.pad(capacities, ((0, 0), (0, padded_columns)), constant_values=1)
    calculated, wide = mixed_group_widths(capacities.reshape(*capacities.shape[:-1], -1, RADIX_GROUP))
    np.testing.assert_array_equal(calculated.ravel(), expected_group_widths)
    assert len(payload) == (bits + 7) // 8
    if counted_bytes is not None:
        assert len(payload) == counted_bytes
    return payload, bits, int(wide.sum())


def audit_edges():
    powers = sorted({0, *(2**e + d for e in range(64) for d in (-1, 0, 1))})
    np.testing.assert_array_equal(bit_lengths_u64(np.array(powers, dtype=np.uint64)),
                                  [x.bit_length() for x in powers])
    boundary_radices = np.array([[256] * 8, [256] * 7 + [255], [256] * 7 + [257]], dtype=np.uint32)
    boundary_widths, overflow = mixed_group_widths(boundary_radices)
    np.testing.assert_array_equal(boundary_widths, [64, 64, 65])
    np.testing.assert_array_equal(overflow, [True, False, True])

    n = len(FINITE_WORDS)
    radices = np.array([
        [n] * 8 + [1, 2, 4, 8, 1, 1, 1, 1] + [3, 3, 1],
        [2, 1, 1, 5, 1, 1, 1, 1] + [3, 3, 3, 3, 1, 1, 1, 1] + [1, 4, 1],
    ])
    left = np.where(radices == n, 0, 23)
    left[1, 0] = n // 2 - 1
    right = left + radices - 1
    index = np.where(np.indices(radices.shape).sum(axis=0) % 2, right, left)
    words = FINITE_WORDS[index]
    low, high = FINITE_REALS[left], FINITE_REALS[right]
    payload, bits, wide = audit_record(words, low, high)
    assert 0xff7f in words and 0x7f7f in words and wide == 1 and bits % 8 != 0
    for zero in (0x0000, 0x8000):
        audit_record(np.array([[zero]], np.uint16), np.array([[0.]]), np.array([[0.]]))
    one = np.array([[FINITE_WORDS[23]]], dtype=np.uint16)
    singleton = np.array([[FINITE_REALS[23]]])
    empty, singleton_bits, _ = audit_record(one, singleton, singleton)
    assert empty == b"" and singleton_bits == 0
    first, last = bf16_bin_orders(singleton, np.array([[FINITE_REALS[25]]]))
    for invalid in (b"", b"\x03", b"\x04", b"\x00\x00"):
        try:
            unpack_reference(invalid, first, last)
        except ValueError:
            pass
        else:
            raise AssertionError("accepted invalid mixed-radix bitstream")

    # Two coded records surround a raw exception and a zero-width
    # coded record. A raw open tail is separate from this directory.
    reversed_payload, reversed_bits, _ = audit_record(words[::-1], low[::-1], high[::-1])
    ends = [0, len(payload), len(payload), len(payload), len(payload) + len(reversed_payload)]
    suffix = RankSuffix(np.frombuffer(payload + reversed_payload, dtype=np.uint8),
                        np.asarray(ends, dtype="<u4"), 8 * ends[-1] - bits - reversed_bits)
    assert suffix.storage_cost() == (20, ends[-1])
    assert suffix.storage_cost(line=128, pad_records=True) == (128, 256)
    assert suffix.read_cost([1], line=128, pad_records=True) == (128, 0)
    np.testing.assert_array_equal(unpack_reference(suffix.payload[ends[0]:ends[1]].tobytes(),
                                                   *bf16_bin_orders(low, high)), words)
    np.testing.assert_array_equal(unpack_reference(suffix.payload[ends[3]:ends[4]].tobytes(),
                                                   *bf16_bin_orders(low[::-1], high[::-1])), words[::-1])
    base_without_tail = sum(base_lengths(4 * RECORD, 4, 3, BITS))
    base_with_tail = sum(base_lengths(4 * RECORD + 3, 4, 3, BITS))
    assert base_with_tail - base_without_tail == 3 * KEY_BYTES

    for start in range(0, n, RECORD * WIDTH):
        chunk = FINITE_WORDS[start:start + RECORD * WIDTH].reshape(-1, WIDTH)
        lower = np.full(chunk.shape, FINITE_REALS[0])
        upper = np.full(chunk.shape, FINITE_REALS[-1])
        _, full_range_bits, full_range_wide = audit_record(chunk, lower, upper)
        assert full_range_bits == 16 * chunk.size
        assert full_range_wide == chunk.size // RADIX_GROUP
    return {"synthetic_boundary_words": int(words.size * 2 + 3),
            "distinct_finite_words_at_full_range": n, "synthetic_wide_group_bits": 128,
            "uint64_product_boundary_cases": len(boundary_radices),
            "uint64_bit_length_boundary_cases": len(powers), "invalid_payload_cases": 4,
            "record_boundary_directory_slots": len(ends), "raw_tail_rows": 3}


def count_suffix(keys, audit_record_id):
    records = keys[:len(keys) // RECORD * RECORD].reshape(-1, RECORD, WIDTH)
    compact = np.zeros((len(records), 2), dtype=np.int64)
    raw = np.zeros(len(records), dtype=bool)
    stats = Counter()
    for start in range(0, len(records), CHUNK):
        block = records[start:start + CHUNK]
        bins = ChannelBins.encode(block, BITS)
        raw[start:start + len(block)] = bins.raw_record
        valid = np.flatnonzero(~bins.raw_record)
        if not len(valid):
            continue
        lower, upper = bin_endpoints(*bins.fields(valid), BITS)
        first, last = bf16_bin_orders(lower, upper)
        limits = last - first
        radix = limits.astype(np.uint32) + 1
        radix_groups = radix.reshape(len(valid), RECORD, WIDTH // RADIX_GROUP, RADIX_GROUP)
        mixed_widths, wide = mixed_group_widths(radix_groups)
        ordinary_widths = _RANK_BITS[limits].reshape(radix_groups.shape).sum(axis=-1, dtype=np.int16)
        savings = ordinary_widths - mixed_widths
        assert np.all((0 <= savings) & (savings < RADIX_GROUP))
        widths = np.column_stack((ordinary_widths.sum(axis=(1, 2)), mixed_widths.sum(axis=(1, 2))))
        compact[start + valid] = (widths + 7) // 8
        power_two = (radix & (radix - 1)) == 0
        stats.update({
            "sealed_coded_records": len(valid),
            "coded_words": radix.size,
            "singleton_cardinality_bins": int(np.count_nonzero(radix == 1)),
            "power_of_two_bins_including_singletons": int(np.count_nonzero(power_two)),
            "all_power_of_two_groups": int(np.count_nonzero(power_two.reshape(radix_groups.shape).all(axis=-1))),
            "mixed_groups": savings.size,
            "product_exceeds_uint64_groups": int(np.count_nonzero(wide)),
            "ordinary_bits": int(widths[:, 0].sum()),
            "mixed_bits": int(widths[:, 1].sum()),
        })
        stats.update({f"groups_saving_{gain}_bits": int(freq) for gain, freq in
                      enumerate(np.bincount(savings.ravel(), minlength=RADIX_GROUP))})
        in_block = np.flatnonzero(start + valid == audit_record_id)
        if in_block.size:
            index = int(in_block[0])
            audit_record(block[valid[index]], lower[index], upper[index], compact[audit_record_id, 1])
            stats["roundtripped_real_words"] += RECORD * WIDTH
            stats["roundtripped_real_records"] += 1
    stats["sealed_records"] = len(records)
    stats["sealed_raw_records"] = int(raw.sum())
    return compact, raw, stats


def rank_archive(artifacts, cohort):
    suffix = "" if cohort == "original" else "_follow_up"
    path = artifacts / f"kv_decoder_channel_rank_suffix_groups_16k{suffix}.jsonl.gz"
    with gzip.open(path, "rt") as stream:
        entries = [json.loads(line) for line in stream]
    result = {tuple(cohort if name == "cohort" else str(row[name]) for name in IDENTITY): row["methods"]["8"]
              for row in entries}
    if len(entries) != len(result) or len(result) != 3584:
        raise ValueError(f"unexpected rank8 archive identities at {path}")
    return result


def query_cost(identity, compact, raw, archived, paired):
    count = int(identity[4])
    whole = count // RECORD
    raw_records = int(raw[:whole].sum())
    base = base_lengths(count, whole, whole - raw_records, BITS)
    directory = (whole + 1) * DIRECTORY_BYTES
    rank = compact[:whole].sum(axis=0)
    aligned_rank = ((compact[:whole] + ALIGNMENT - 1) // ALIGNMENT * ALIGNMENT).sum(axis=0)
    keys = (sum(base) + directory + rank).tolist()
    aligned_keys = (sum(line_bytes(size, ALIGNMENT) for size in (*base, directory)) + aligned_rank).tolist()
    check = {"rank_stored_bytes": int(rank[0]), "padded_rank_stored_bytes": int(aligned_rank[0]),
             "rank_directory_stored_bytes": directory, "raw_sealed_records": raw_records,
             "tail_rows": count % RECORD, "stored_key_bytes": keys[0],
             "padded_stored_key_bytes": aligned_keys[0]}
    if (not archived["verified"] or any(archived[k] != v for k, v in check.items())
            or (keys[0], aligned_keys[0]) != paired[:2]):
        raise ArithmeticError(f"reconstructed rank8 layout differs from the pinned archives at {identity}")
    return {
        **dict(zip(IDENTITY, identity)), "dense_bytes": 2 * KEY_BYTES * count,
        "sealed_raw_records": raw_records, "tail_rows": count % RECORD, "rank_directory_bytes": directory,
        "ordinary_rank_bytes": int(rank[0]), "mixed_rank_bytes": int(rank[1]),
        "ordinary_rank_128_bytes": int(aligned_rank[0]), "mixed_rank_128_bytes": int(aligned_rank[1]),
        "ordinary_key_bytes": keys[0], "mixed_key_bytes": keys[1],
        "ordinary_key_128_bytes": aligned_keys[0], "mixed_key_128_bytes": aligned_keys[1],
        "compact_saving_bytes": keys[0] - keys[1], "padded_saving_bytes": aligned_keys[0] - aligned_keys[1],
    }


def replay(args):
    rows = []
    panels = defaultdict(Counter)
    for cohort, root in (("original", args.traces), ("follow-up", args.follow_up)):
        manifest = cohort_manifest(args.artifacts, cohort)
        archive = rank_archive(args.artifacts, cohort)
        paired = matched_keys(args.artifacts, cohort)
        layers = args.layer or list(range(len(LAYER_FILES)))
        expected = {name for name, meta in manifest.items()
                    if meta["split"] == "evaluation" and (not args.prompt or name in args.prompt)}
        seen = set()
        for folder, meta in prompts(root, "evaluation"):
            workload, name = meta["workload"], meta["id"]
            if args.prompt and name not in args.prompt:
                continue
            if name in seen:
                raise ValueError(f"duplicate evaluation prompt {name}")
            seen.add(name)
            begin = perf_counter()
            hashes = prompt_layer_hashes(folder, meta, manifest)
            audit_layer = layers[int.from_bytes(sha256(name.encode()).digest(), "big") % len(layers)]
            strata = panels[f"{cohort}/{workload}"]
            for layer in layers:
                path = folder / LAYER_FILES[layer]
                with verified_layer(path, hashes) as data:
                    words, positions = data["k"], data["query_positions"]
                if (positions.tolist() != meta["query_positions"] or words.dtype != np.uint16
                        or words.shape != (meta["length"], 2, WIDTH)):
                    raise ValueError(f"invalid pinned BF16 key shape or positions at {path}")
                count = int(positions.max())
                strata["verified_layers"] += 1
                for group in range(2):
                    history = np.ascontiguousarray(words[:count, group])
                    if np.any((history & 0x7f80) == 0x7f80):
                        raise ValueError(f"nonfinite BF16 key at {path}, group {group}")
                    audit_id = -1
                    if layer == audit_layer:
                        audit_id = int.from_bytes(sha256(f"{name}:{group}".encode()).digest(), "big") % (count // RECORD)
                    compact, raw, stats = count_suffix(history, audit_id)
                    strata.update(stats)
                    for position in positions:
                        identity = cohort, workload, name, str(layer), str(position), str(group)
                        rows.append(query_cost(identity, compact, raw, archive[identity], paired[identity]))
            print(f"{cohort}/{name}: {len(rows)} cumulative groups in {perf_counter() - begin:.1f}s", flush=True)
        if seen != expected:
            raise ValueError(f"evaluation prompt set differs from pinned manifest for {cohort}: {seen ^ expected}")
    if not rows or len({tuple(row[k] for k in IDENTITY) for row in rows}) != len(rows):
        raise ValueError("empty replay or duplicate query identities")
    if not args.prompt and not args.layer and len(rows) != 7168:
        raise ValueError("expected all 7,168 pinned evaluation groups")
    return rows, panels


def extreme_savings_profiles(rows, args):
    def saving(row):
        return row["compact_saving_bytes"] / int(row["position"])

    profiles = {}
    for name, row in (("least_compact_saving", min(rows, key=saving)),
                      ("most_compact_saving", max(rows, key=saving))):
        count, group = int(row["position"]), int(row["group"])
        cohort = row["cohort"]
        root = args.traces if cohort == "original" else args.follow_up
        folder = root / row["prompt"]
        meta = json.loads((folder / "prompt.json").read_text())
        hashes = prompt_layer_hashes(folder, meta, cohort_manifest(args.artifacts, cohort))
        with verified_layer(folder / LAYER_FILES[int(row["layer"])], hashes) as data:
            history = np.ascontiguousarray(data["k"][:count, group])
        _, _, stats = count_suffix(history, -1)
        profiles[name] = {**{k: row[k] for k in IDENTITY}, "key_bytes_saved_per_historical_token": saving(row),
                          "power_of_two_bin_fraction": stats["power_of_two_bins_including_singletons"] / stats["coded_words"],
                          "singleton_bin_fraction": stats["singleton_cardinality_bins"] / stats["coded_words"],
                          "zero_saving_group_fraction": stats["groups_saving_0_bits"] / stats["mixed_groups"]}
    return profiles


def summarize(rows, panels, audit, profiles):
    def per_token(items, name):
        samples = np.array([r[name] / int(r["position"]) for r in items])
        return {"min": float(samples.min()), **describe(samples), "max": float(samples.max())}

    totals = Counter()
    for counts in panels.values():
        totals.update(counts)
    slices = {"all": (rows, totals)}
    for name, stats in sorted(panels.items()):
        slices[name] = ([r for r in rows if name == f"{r['cohort']}/{r['workload']}"], stats)
    results = {}
    for name, (items, counts) in slices.items():
        fields = ("ordinary_key_bytes", "mixed_key_bytes", "ordinary_key_128_bytes", "mixed_key_128_bytes",
                  "compact_saving_bytes", "padded_saving_bytes")
        results[name] = {"query_groups": len(items), "query_groups_with_raw_tail": sum(r["tail_rows"] > 0 for r in items),
                         "sealed_key_counts_at_largest_prefix": dict(sorted(counts.items())),
                         "key_bytes_per_historical_token": {f: per_token(items, f) for f in fields}}
    return {"bin_bits": BITS, "radices_per_group": RADIX_GROUP, "group_scope": "adjacent columns within a row",
            "row_width": WIDTH, "record_rows": RECORD, "record_alignment_bytes": ALIGNMENT,
            "numpy_version": np.__version__, "numeric_audit": audit,
            "extreme_savings_profiles": profiles, "results": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--traces", type=Path, required=True)
    parser.add_argument("--follow-up", type=Path, required=True)
    parser.add_argument("--artifacts", type=Path, default=Path("artifacts"))
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--prompt", action="append")
    parser.add_argument("--layer", action="append", type=int, choices=range(len(LAYER_FILES)))
    args = parser.parse_args()
    if args.layer:
        args.layer = sorted(set(args.layer))
    audit = audit_edges()
    rows, panels = replay(args)
    with args.ledger.open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as packed:
            with io.TextIOWrapper(packed, encoding="utf-8", newline="") as stream:
                for row in rows:
                    stream.write(json.dumps(row, allow_nan=False, separators=(",", ":")) + "\n")
    profiles = extreme_savings_profiles(rows, args)
    args.summary.write_text(json.dumps(summarize(rows, panels, audit, profiles), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
