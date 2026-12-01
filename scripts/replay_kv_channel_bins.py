#!/usr/bin/env python3
"""Certify record-local per-channel key quantization with exact refinements."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import box_scores, down, exp_bounds, scores, scores_shifted_exact, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from replay_kv_decoder_certificates import independent_dense, shifted_weights
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import KEY_BYTES, NORM_BYTES, RECORD, VALUE_BYTES, WIDTH, prompts
from replay_kv_refined_key_scan import TARGET, Values, bf16_words, encode_values, refine_batch, weight_certificate
from summarize_kv_certificate_rows import describe


def bin_endpoints(lo, hi, codes, bits):
    """Enclose the exact closest-grid cell for the stored BF16 endpoints."""
    span = hi - lo
    levels = (1 << bits) - 1
    lower = np.maximum(lo, down(lo + down(down(down(span) * np.maximum(0, codes - .5)) / levels)))
    upper = np.minimum(hi, up(lo + up(up(up(span) * np.minimum(levels, codes + .5)) / levels)))
    return lower, upper


@dataclass(frozen=True)
class ChannelBins:
    endpoints: np.ndarray
    low_byte: np.ndarray
    high_bits: np.ndarray
    raw_record: np.ndarray
    bits: int

    @classmethod
    def encode(cls, raw, bits):
        records = raw.reshape(-1, RECORD, WIDTH)
        keys = expand_bf16(records)
        lo, hi = keys.min(axis=1)[:, None, :], keys.max(axis=1)[:, None, :]
        span = hi - lo
        levels = (1 << bits) - 1
        quotient = np.divide((keys - lo) * levels, span, out=np.zeros_like(keys), where=span > 0)
        codes = np.clip(np.rint(quotient), 0, levels).astype(np.uint16)
        low_byte = codes.astype(np.uint8)
        high = np.empty((bits - 8, *records.shape[:-1], WIDTH // 8), dtype=np.uint8)
        for bit in range(bits - 8):
            high[bit] = np.packbits((codes >> (8 + bit)) & 1, axis=-1, bitorder="little")
        lower, upper = bin_endpoints(lo, hi, codes, bits)
        # Store the raw record if any chosen code fails the containment
        # check. The online certificate can then trust every coded cell.
        raw_record = np.any((keys < lower) | (keys > upper), axis=(1, 2))
        return cls(bf16_words(np.stack((lo, hi))), low_byte, high, raw_record, bits)

    def fields(self, record_ids):
        lo, hi = expand_bf16(self.endpoints[:, record_ids])
        codes = self.low_byte[record_ids].astype(np.uint16)
        for bit in range(self.bits - 8):
            high = np.unpackbits(self.high_bits[bit, record_ids], axis=-1, bitorder="little")
            codes |= high.astype(np.uint16) << (8 + bit)
        return lo, hi, codes


def common_score_radius(query, low, high):
    """Use one score radius per record and head with a score for each row."""
    middle = (low + high) * .5
    component = up(np.maximum(middle - low, high - middle)).max(axis=1)
    cap = np.repeat(scores(np.abs(query), component)[1], RECORD, axis=1)
    slo, shi = scores(query, middle.reshape(-1, WIDTH))
    return down(slo - cap), up(shi + cap)


def run(query, words, coded_values, packed, *, common_radius=False):
    count = len(words) - 1
    starts = np.arange(0, count, RECORD)
    complete = count // RECORD
    records = np.flatnonzero(~packed.raw_record[:complete])
    already_open = np.ones(len(starts), dtype=bool)
    already_open[records] = False
    opened = already_open.copy()
    score_low = np.empty((len(query), count + 1), dtype=np.float64)
    score_high = np.empty_like(score_low)
    raw_buffer = np.empty_like(words)
    offsets = np.arange(RECORD)
    initial_history = (starts[already_open, None] + offsets).ravel()
    initial_raw = np.r_[initial_history[initial_history < count], count]
    interval = (score_low, score_high)

    def fill_exact(rows):
        raw_buffer[rows] = words[rows]
        for target, source in zip(interval, scores(query, expand_bf16(raw_buffer[rows]))):
            target[:, rows] = source

    fill_exact(initial_raw)
    if len(records):
        lo, hi, codes = packed.fields(records)
        lower, upper = bin_endpoints(lo, hi, codes, packed.bits)
        if common_radius:
            bounds = common_score_radius(query, lower, upper)
        else:
            ell, u = box_scores(query, lower.reshape(-1, WIDTH), upper.reshape(-1, WIDTH))
            bounds = (ell[0], u[1])
        scanned = (starts[records, None] + offsets).ravel()
        score_low[:, scanned], score_high[:, scanned] = bounds
    coded_rows = len(records) * RECORD
    refined = 0
    rounds = 0
    retry = False
    while True:
        certificate = weight_certificate(*shifted_weights(interval, score_high.max(axis=1)), coded_values)
        if np.all(certificate.upper <= TARGET):
            break
        if opened.all():
            retry = True
            certificate = weight_certificate(*exp_bounds(*scores_shifted_exact(query, expand_bf16(raw_buffer))),
                                             coded_values)
            break
        rows = refine_batch(certificate, starts, opened, count, RECORD)
        fill_exact(rows)
        refined += len(rows)
        rounds += 1
    # Each valid record stores two BF16 endpoints per coordinate and
    # packed codes. Raw storage makes exact refinements available.
    metadata = 16 + complete + len(records) * 4 * WIDTH
    sidecar = metadata + packed.bits * (WIDTH // 8) * coded_rows
    key_reads = sidecar + (count - coded_rows + refined) * KEY_BYTES
    storage = count * KEY_BYTES + sidecar
    return certificate, dict(key_bytes=key_reads, stored_key_bytes=storage,
                             logical_bytes=key_reads + count * VALUE_BYTES + NORM_BYTES,
                             refined_keys=refined, raw_at_start=count - coded_rows,
                             raw_sealed_records=int(packed.raw_record[:complete].sum()),
                             refinement_rounds=rounds, exact_retry=retry)


def replay(args, output):
    rows = []
    for folder, meta in prompts(args.traces, args.split):
        if args.prompt and meta["id"] not in args.prompt:
            continue
        paths = sorted(folder.glob("layer_*.npz"))
        paths = [path for path in paths if not args.layer or int(path.stem.split("_")[-1]) in args.layer]
        ranked = sorted(range(8 * len(paths)), key=lambda i: sha256(f"{meta['id']}:{i}".encode()).digest())
        check = set(ranked[:args.audit_per_prompt])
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
                values = np.ascontiguousarray(expand_bf16(raw_values[:, group]))
                stream, norms = encode_values(values[:last])
                sealed = keys[:last // RECORD * RECORD]
                packed = {bits: ChannelBins.encode(sealed, bits) for bits in args.bits}
                for slot, count in enumerate(map(int, positions)):
                    q = expand_bf16(queries[slot, group * 6:(group + 1) * 6])
                    key_words = keys[:count + 1]
                    k = expand_bf16(key_words)
                    v = values[:count + 1]
                    dense = independent_dense(q, k, v)
                    coded = Values.read(stream, norms[:, count], count, v[-1])
                    reference = (dense_reference_bounds(q, k, v)
                                 if 8 * layer_index + 4 * group + slot in check else None)
                    row = dict(prompt=meta["id"], workload=meta["workload"], layer=layer, history=count,
                               position=count, group=group, methods={})
                    for bits, layout in packed.items():
                        result, entry = run(q, key_words, coded, layout, common_radius=args.common_radius)
                        distance = float(np.linalg.norm(result.output - dense, axis=1).max())
                        if coded.cap_hi == 0.:
                            if distance != 0.:
                                raise ArithmeticError("a zero-value cache requires an exact zero output")
                            error = 0.
                        else:
                            error = distance / coded.cap_hi
                        if not np.all((0. <= result.upper) & (result.upper <= TARGET)) or not 0. <= error <= TARGET:
                            raise ArithmeticError(f"uncertified {bits}-bit result at {path}, {slot}, {group}")
                        if reference is not None:
                            _, validated = reference_error_bounds(result.output, reference)
                            if validated.max() > TARGET:
                                raise ArithmeticError("directed dense comparison exceeds tolerance")
                            entry["directed_error_upper"] = float(validated.max())
                        entry.update(verified=True, error=error, certified_upper=float(result.upper.max()))
                        row["methods"][str(bits)] = entry
                    output.write(json.dumps(row, allow_nan=False) + "\n")
                    rows.append(row)
        output.flush()
        print(f"{meta['id']}: {len(rows)} cumulative groups", flush=True)
    if not rows:
        raise ValueError("no eligible groups")
    return rows


def summarize(rows):
    panels = {}
    normalized = {
        "key_bytes_per_token": "key_bytes",
        "stored_key_bytes_per_token": "stored_key_bytes",
        "total_bytes_per_token": "logical_bytes",
        "refined_token_share": "refined_keys",
    }
    for workload in sorted({row["workload"] for row in rows}):
        selected = [row for row in rows if row["workload"] == workload]
        panels[workload] = dict(groups=len(selected), methods={})
        for bits in selected[0]["methods"]:
            entries = [r["methods"][bits] for r in selected]
            # Endpoint and code payloads and the original key rows fit
            # 128-byte multiples. Round the separate tags and header.
            headers = [16 + r["history"] // RECORD for r in selected]
            aligned = [(e["key_bytes"] - h + (h + 127) // 128 * 128) / r["history"]
                       for e, h, r in zip(entries, headers, selected)]
            panels[workload]["methods"][bits] = dict(
                **{name: describe([e[field] / r["history"] for e, r in zip(entries, selected)])
                   for name, field in normalized.items()},
                aligned_key_bytes_per_token=describe(aligned),
                exact_refinement_groups=sum(e["refined_keys"] > 0 for e in entries),
                raw_sealed_records=sum(e["raw_sealed_records"] for e in entries),
                retries=sum(e["exact_retry"] for e in entries),
                max_observed_error=max(e["error"] for e in entries),
                max_certified_upper=max(e["certified_upper"] for e in entries),
                directed_audits=sum("directed_error_upper" in e for e in entries),
                max_directed_error_upper=max((e["directed_error_upper"] for e in entries
                                              if "directed_error_upper" in e), default=None),
                mean_additional_rounds=float(np.mean([e["refinement_rounds"] for e in entries])),
            )
    return panels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("traces", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--bits", nargs="+", type=int, choices=(8, 9, 10), default=[8, 9, 10])
    parser.add_argument("--prompt", action="append")
    parser.add_argument("--layer", action="append", type=int)
    parser.add_argument("--split", default="evaluation")
    parser.add_argument("--audit-per-prompt", type=int, default=1)
    parser.add_argument("--common-radius", action="store_true")
    args = parser.parse_args()
    with args.output.open("w") as output:
        rows = replay(args, output)
    args.summary.write_text(json.dumps(summarize(rows), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
