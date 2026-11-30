#!/usr/bin/env python3
"""Replay exact BF16 rank refinements of packed record-local channel bins."""

import argparse
from dataclasses import dataclass, replace
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from kv_bf16_rank_suffix import RankSuffix
from kv_cert_intervals import box_scores, exp_bounds, scores, scores_shifted_exact
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from replay_kv_channel_bins import ChannelBins, bin_endpoints
from replay_kv_decoder_certificates import independent_dense, shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import KEY_BYTES, NORM_BYTES, RECORD, VALUE_BYTES, WIDTH, prompts
from replay_kv_refined_key_scan import Certificate, TARGET, Values, encode_values, line_bytes, refine_batch, weight_certificate
from summarize_kv_certificate_rows import describe, percentile


ALIGNMENT = 128
DESCRIPTOR_BYTES = 64
ENDPOINT_BYTES = 4 * WIDTH


@dataclass(frozen=True)
class RankedKeys:
    """Separate base fields, sparse raw exceptions, and the packed rank suffix."""

    raw_tag: np.ndarray
    raw_exceptions: np.ndarray
    fields: ChannelBins
    suffix: RankSuffix

    @classmethod
    def encode(cls, words, bins):
        records = words.reshape(-1, RECORD, WIDTH)
        raw = bins.raw_record
        valid = np.flatnonzero(~raw)
        if np.any(raw):
            fields = replace(bins, endpoints=bins.endpoints[:, valid], low_byte=bins.low_byte[valid],
                             high_bits=bins.high_bits[:, valid], raw_record=np.zeros(len(valid), dtype=bool))
        else:
            fields = bins
        lo, hi, codes = fields.fields(slice(len(valid)))
        lower, upper = bin_endpoints(lo, hi, codes, fields.bits)

        def inputs():
            packed_index = 0
            for record, escape in enumerate(raw):
                if escape:
                    yield None
                else:
                    yield records[record], lower[packed_index], upper[packed_index]
                    packed_index += 1

        suffix = RankSuffix.from_records(inputs())
        cache = cls(raw, records[raw].copy(), fields, suffix)
        return cache, (valid, lower, upper)

    def verify_words(self, words, valid_bounds):
        valid, lower, upper = valid_bounds
        records = words.reshape(-1, RECORD, WIDTH)
        if not np.array_equal(self.raw_exceptions, records[self.raw_tag]):
            raise ArithmeticError("raw exception key words changed at append")
        for index, record in enumerate(valid):
            decoded = self.suffix.read(record, lower[index], upper[index])
            if not np.array_equal(decoded, records[record]):
                raise ArithmeticError(f"rank suffix changed BF16 words in record {record}")


def base_lengths(count, complete, coded_records, bits):
    coded_rows = coded_records * RECORD
    return (DESCRIPTOR_BYTES, complete, ENDPOINT_BYTES * coded_records, WIDTH * coded_rows,
            *([WIDTH // 8 * coded_rows] * (bits - 8)), (count - coded_rows) * KEY_BYTES)


def run(query, current_word, tail, coded_values, packed, count):
    complete = count // RECORD
    sealed = complete * RECORD
    if tail.shape != (count - sealed, WIDTH):
        raise ValueError("raw open tail disagrees with the visible key count")
    tags = packed.raw_tag[:complete]
    records = np.flatnonzero(~tags)
    starts = np.arange(0, count, RECORD)
    opened = np.ones(len(starts), dtype=bool)
    opened[records] = False
    interval = tuple(np.empty((len(query), count + 1), dtype=np.float64) for _ in range(2))
    known_words = np.empty((count + 1, WIDTH), dtype=np.uint16)
    offsets = np.arange(RECORD)

    def fill_exact(rows, words):
        known_words[rows] = words
        for bound, exact in zip(interval, scores(query, expand_bf16(words))):
            bound[:, rows] = exact

    raw_at_start = np.flatnonzero(tags)
    initial_rows = np.r_[(starts[raw_at_start, None] + offsets).ravel(), np.arange(sealed, count + 1)]
    initial_words = np.vstack((packed.raw_exceptions[:len(raw_at_start)].reshape(-1, WIDTH), tail, current_word))
    fill_exact(initial_rows, initial_words)
    if len(records):
        lo, hi, codes = packed.fields.fields(slice(len(records)))
        lower, upper = bin_endpoints(lo, hi, codes, packed.fields.bits)
        low_box, high_box = box_scores(query, lower.reshape(-1, WIDTH), upper.reshape(-1, WIDTH))
        scanned = (starts[records, None] + offsets).ravel()
        interval[0][:, scanned], interval[1][:, scanned] = low_box[0], high_box[1]

    directory = rank = aligned_directory = compact_aligned_rank = padded_rank = 0
    refined = batches = 0
    retry = False
    while True:
        if coded_values.cap_hi == 0:
            zero = np.zeros(len(query))
            certificate = Certificate(np.zeros((len(query), WIDTH)), zero, zero, zero, zero, None, None, None)
            break
        certificate = weight_certificate(*shifted_weights(interval, interval[1].max(axis=1)), coded_values)
        if np.all(certificate.upper <= TARGET):
            break
        if opened.all():
            retry = True
            certificate = weight_certificate(*exp_bounds(*scores_shifted_exact(query, expand_bf16(known_words))),
                                             coded_values)
            break
        rows = refine_batch(certificate, starts, opened, count, RECORD)
        selected = np.unique(rows // RECORD)
        compact = np.searchsorted(records, selected)
        ordered_rows = (starts[selected, None] + offsets).ravel()
        decoded = np.concatenate([packed.suffix.read(r, lower[i], upper[i]) for r, i in zip(selected, compact)])
        fill_exact(ordered_rows, decoded)
        index_bytes, payload_bytes = packed.suffix.read_cost(selected)
        line_index, line_payload = packed.suffix.read_cost(selected, line=ALIGNMENT)
        _, padded_payload = packed.suffix.read_cost(selected, line=ALIGNMENT, pad_records=True)
        directory += index_bytes
        rank += payload_bytes
        aligned_directory += line_index
        compact_aligned_rank += line_payload
        padded_rank += padded_payload
        refined += len(rows)
        batches += 1

    bits = packed.fields.bits
    streams = base_lengths(count, complete, len(records), bits)
    base = sum(streams)
    aligned_base = sum(line_bytes(n, ALIGNMENT) for n in streams)
    directory_storage, rank_storage = packed.suffix.storage_cost(complete)
    aligned_directory_storage, padded_rank_storage = packed.suffix.storage_cost(
        complete, line=ALIGNMENT, pad_records=True)
    key_bytes = base + directory + rank
    aligned_key_bytes = aligned_base + aligned_directory + padded_rank
    # All per-record bin fields are multiples of 128 bytes. This sensitivity
    # reopens them if the initial scan's bin data was not kept until refinement.
    prefix_reread = refined * (bits * WIDTH // 8 + ENDPOINT_BYTES // RECORD)
    return certificate, {
        "key_bytes": key_bytes, "aligned_key_bytes": aligned_key_bytes,
        "compact_aligned_key_bytes": aligned_base + aligned_directory + compact_aligned_rank,
        "key_bytes_with_bin_rereads": key_bytes + prefix_reread,
        "aligned_key_bytes_with_bin_rereads": aligned_key_bytes + prefix_reread,
        "raw_backing_key_bytes": base + refined * KEY_BYTES,
        "value_bytes": count * VALUE_BYTES, "value_norm_bytes": NORM_BYTES,
        "logical_kv_bytes": key_bytes + count * VALUE_BYTES + NORM_BYTES,
        "stored_key_bytes": base + directory_storage + rank_storage,
        "padded_stored_key_bytes": aligned_base + aligned_directory_storage + padded_rank_storage,
        "raw_backing_stored_key_bytes": base + len(records) * RECORD * KEY_BYTES,
        "rank_stored_bytes": rank_storage, "padded_rank_stored_bytes": padded_rank_storage,
        "rank_directory_stored_bytes": directory_storage,
        "rank_payload_read": rank, "rank_directory_read": directory,
        "padded_rank_payload_read": padded_rank, "aligned_rank_directory_read": aligned_directory,
        "refined_keys": refined, "raw_sealed_records": len(raw_at_start), "tail_rows": count - sealed,
        "refinement_batches": batches, "exact_integer_retry": retry,
    }


def append_stream(words, bits):
    count = len(words)
    complete = count // RECORD
    sealed = words[:complete * RECORD]
    begin = perf_counter()
    bins = ChannelBins.encode(sealed, bits)
    bin_seconds = perf_counter() - begin
    begin = perf_counter()
    packed, bounds = RankedKeys.encode(sealed, bins)
    rank_seconds = perf_counter() - begin
    packed.verify_words(sealed, bounds)
    coded_records = complete - int(bins.raw_record.sum())
    directory, rank = packed.suffix.storage_cost()
    aligned_directory, padded_rank = packed.suffix.storage_cost(line=ALIGNMENT, pad_records=True)
    base = sum(base_lengths(count, complete, coded_records, bits))
    return packed, {
        "append_rows": count, "sealed_records": complete, "raw_exception_records": complete - coded_records,
        "roundtripped_bf16_words": int(sealed.size), "rows_staged_raw_bytes": count * KEY_BYTES,
        "stored_key_bytes_at_last_query": base + directory + rank,
        "bin_pack_seconds": bin_seconds, "rank_pack_seconds": rank_seconds,
        "rank_pack_payload_bytes": rank, "rank_tail_padding_bits": packed.suffix.tail_padding_bits,
        "rank_directory_bytes": directory, "rank_record_padding_bytes_128": padded_rank - rank,
        "rank_directory_padding_bytes_128": aligned_directory - directory,
    }


def replay(args, output):
    rows = []
    appends = {}
    for folder, meta in prompts(args.traces, args.split):
        if args.prompt and meta["id"] not in args.prompt:
            continue
        paths = sorted(folder.glob("layer_*.npz"))
        paths = [path for path in paths if not args.layer or int(path.stem.split("_")[-1]) in args.layer]
        ranked = sorted(range(8 * len(paths)), key=lambda i: sha256(f"{meta['id']}:{i}".encode()).digest())
        audit = set(ranked[:args.audit_per_prompt])
        workload = meta["workload"]
        totals = appends.setdefault(workload, {str(bits): {} for bits in args.bits})
        start = perf_counter()
        for layer_index, path in enumerate(paths):
            layer = int(path.stem.split("_")[-1])
            with np.load(path, allow_pickle=False) as data:
                words, raw_values, queries, positions = (data[k] for k in ("k", "v", "q", "query_positions"))
            if (positions.tolist() != meta["query_positions"] or words.shape != (meta["length"], 2, WIDTH)
                    or raw_values.shape != words.shape or queries.shape != (4, 12, WIDTH)):
                raise ValueError(f"invalid six-head decoder trace {path}")
            last = int(positions.max())
            for group in range(2):
                keys = np.ascontiguousarray(words[:, group])
                values = expand_bf16(np.ascontiguousarray(raw_values[:, group]))
                stream, norms = encode_values(values[:last])
                caches = {}
                for bits in args.bits:
                    caches[bits], stats = append_stream(keys[:last], bits)
                    append = totals[str(bits)]
                    for field, value in stats.items():
                        append[field] = append.get(field, 0) + value
                for slot, count in enumerate(map(int, positions)):
                    query = expand_bf16(queries[slot, group * 6:(group + 1) * 6])
                    v = values[:count + 1]
                    coded_values = Values.read(stream, norms[:, count], count, v[-1])
                    tail = keys[count // RECORD * RECORD:count]
                    decisions = {bits: run(query, keys[count], tail, coded_values, cache, count)
                                 for bits, cache in caches.items()}
                    k = expand_bf16(keys[:count + 1])
                    dense = independent_dense(query, k, v)
                    scale = np.linalg.norm(v, axis=1).max()
                    reference = None
                    row = {"prompt": meta["id"], "workload": workload, "layer": layer, "history": count,
                           "position": count, "group": group, "methods": {}}
                    for bits, (result, entry) in decisions.items():
                        certified = float(result.upper.max())
                        if certified > TARGET:
                            raise ArithmeticError(f"uncertified {bits}-bit result at {path}, {slot}, {group}")
                        error = float(np.linalg.norm(result.output - dense, axis=1).max() / scale) if scale else 0.
                        check = 8 * layer_index + 4 * group + slot in audit
                        if check or entry["exact_integer_retry"] or error > certified + 1e-12:
                            if reference is None:
                                reference = dense_reference_bounds(query, k, v)
                            _, upper = reference_error_bounds(result.output, reference)
                            if upper.max() > certified:
                                raise ArithmeticError("independent directed reference exceeded the certificate")
                            entry["directed_error_upper"] = float(upper.max())
                            if error > certified + 1e-12:
                                error = float(upper.max())
                        entry.update(verified=True, error=error, certified_upper=certified)
                        row["methods"][str(bits)] = entry
                    output.write(json.dumps(row, allow_nan=False) + "\n")
                    rows.append(row)
        output.flush()
        print(f"{meta['id']}: {len(rows)} cumulative groups in {perf_counter() - start:.1f}s", flush=True)
    if not rows:
        raise ValueError("no eligible groups")
    return rows, appends


def summarize(rows, appends, bootstrap):
    panels = {}
    fields = ("key_bytes", "aligned_key_bytes", "compact_aligned_key_bytes", "key_bytes_with_bin_rereads",
              "aligned_key_bytes_with_bin_rereads", "raw_backing_key_bytes", "logical_kv_bytes", "stored_key_bytes",
              "padded_stored_key_bytes", "raw_backing_stored_key_bytes", "rank_stored_bytes", "padded_rank_stored_bytes",
              "rank_directory_stored_bytes", "rank_payload_read", "rank_directory_read", "padded_rank_payload_read",
              "aligned_rank_directory_read", "refined_keys")
    for workload in sorted({row["workload"] for row in rows}):
        selected = [row for row in rows if row["workload"] == workload]
        names = sorted({row["prompt"] for row in selected})
        clusters = [np.flatnonzero([row["prompt"] == name for row in selected]) for name in names]
        rng = np.random.default_rng(20261130)
        draws = [np.concatenate([clusters[i] for i in draw])
                 for draw in rng.integers(len(names), size=(bootstrap, len(names)))]
        methods = {}
        for bits in selected[0]["methods"]:
            entries = [r["methods"][bits] for r in selected]
            metrics = {field: np.array([e[field] / r["history"] for e, r in zip(entries, selected)]) for field in fields}
            sample = {field: [percentile(metrics[field][draw], .95) for draw in draws]
                      for field in ("key_bytes", "aligned_key_bytes", "padded_stored_key_bytes")}
            intervals = {field: [percentile(q, .025), percentile(q, .975)] if q else None for field, q in sample.items()}
            audit = [e["directed_error_upper"] for e in entries if "directed_error_upper" in e]
            append = appends[workload][bits]
            methods[bits] = {
                "per_historical_token": {field: describe(series) for field, series in metrics.items()},
                "prompt_clustered_p95_95_intervals": intervals,
                "refinement_groups": sum(e["refined_keys"] > 0 for e in entries),
                "refinement_batches": describe([e["refinement_batches"] for e in entries]),
                "all_coded_records_refined_groups": sum(e["refined_keys"] == r["history"] - e["tail_rows"]
                                                        - e["raw_sealed_records"] * RECORD and e["refined_keys"] > 0
                                                        for e, r in zip(entries, selected)),
                "raw_sealed_records_seen": sum(e["raw_sealed_records"] for e in entries),
                "groups_with_tail": sum(e["tail_rows"] > 0 for e in entries),
                "exact_integer_retries": sum(e["exact_integer_retry"] for e in entries),
                "max_observed_error": max(e["error"] for e in entries),
                "max_certified_upper": max(e["certified_upper"] for e in entries),
                "max_directed_error_upper": max(audit, default=None), "directed_audits": len(audit),
                "append": append,
            }
        panels[workload] = {"prompts": names, "groups": len(selected), "methods": methods}
    return panels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("traces", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--bits", nargs="+", type=int, choices=(8, 9, 10), default=[8, 9])
    parser.add_argument("--prompt", action="append")
    parser.add_argument("--layer", type=int, action="append")
    parser.add_argument("--split", default="evaluation")
    parser.add_argument("--audit-per-prompt", type=int, default=1)
    parser.add_argument("--bootstrap", type=int, default=2048)
    args = parser.parse_args()
    if min(args.audit_per_prompt, args.bootstrap) < 0:
        parser.error("audit and bootstrap counts must be nonnegative")
    args.bits = sorted(set(args.bits))
    with args.output.open("w") as output:
        rows, appended = replay(args, output)
    report = {
        "scope": "Nominal 16K frozen BF16 traces, width 128, six query heads per KV head, fixed INT8 historical V.",
        "target_normalized_error": 0.05, "record_rows": RECORD, "split": args.split, "bits": args.bits,
        "byte_model": {
            "historical_raw_key_bytes": KEY_BYTES, "historical_value_bytes": VALUE_BYTES, "norm_bytes": NORM_BYTES,
            "key_descriptor_bytes": DESCRIPTOR_BYTES, "tag_bytes_per_sealed_record": 1,
            "base_endpoint_bytes_per_coded_record": ENDPOINT_BYTES, "rank_offset_bytes": 4,
            "block_aligned_bytes": ALIGNMENT,
            "suffix_storage": "Chronological byte-aligned rank payloads and uint32 start offsets with end sentinel.",
            "raw_storage": "Exact open tail and tagged sealed exceptions. Valid sealed records store only bin fields and ranks.",
            "aligned_model": ("Align each base stream and the directory to 128 bytes. Charge a full directory line "
                              "for each touched range in each batch. Report compact suffix lines and a second layout "
                              "with each suffix record padded to 128 bytes."),
            "reread_sensitivity": ("Each selected record rereads its packed bins and endpoints if they are not retained. "
                                   "The normal ledger uses the decoded bins and exact keys buffered during replay."),
            "interoperability": ("The reader must reproduce the first and last finite BF16 ordinals computed at seal. "
                                 "They define both the rank base and its field width. The replay uses the same "
                                 "outward binary64 endpoint arithmetic at both ends."),
        },
        "append_model": ("Every new key writes 256 bytes of BF16 staging with at most 127 staged rows visible. "
                         "Sealing computes two min/max endpoints per channel, nearest-grid codes and a containment test, "
                         "then packs ordinal ranks for accepted records. Timings cover NumPy bin construction and rank "
                         "construction separately. The independent full-word checks are outside those timers."),
        "audit": ("All emitted groups use an independent dense binary64 comparison. Deterministic prompt-stratified "
                  "samples use exact BF16 integer scores and directed Decimal attention enclosures. "
                  "Each sealed key word is also checked against the stored representation at construction."),
        "percentiles": "Sample median and nearest-rank p95", "bootstrap_draws": args.bootstrap,
        "bootstrap_seed": 20261130, "workloads": summarize(rows, appended, args.bootstrap),
    }
    args.summary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
