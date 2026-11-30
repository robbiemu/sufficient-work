#!/usr/bin/env python3
"""Replay a lossless BF16 exponent dictionary with a fixed INT8 value scan."""

import argparse
import json
from pathlib import Path

import numpy as np

from summarize_kv_certificate_rows import describe


WIDTH = 128
RECORD = 128
ALIGNMENT = 128
KEY_BYTES = 2 * WIDTH
VALUE_BYTES = WIDTH + 4
NORM_BYTES = 16
DIRECTORY_BYTES = 8
GROUP_HEADER_BYTES = 16
CODE_WIDTHS = (3, 4)


def prompts(root, split):
    for path in sorted(root.glob("*/prompt.json")):
        meta = json.loads(path.read_text())
        if meta["split"] == split and meta["nominal_history_length"] == 16384:
            yield path.parent, meta


def read_keys(path):
    with np.load(path, allow_pickle=False) as data:
        words, positions = data["k"], data["query_positions"]
    if words.dtype != np.uint16 or words.shape[1:] != (2, WIDTH):
        raise ValueError(f"expected width-128 BF16 keys in {path}")
    return words, positions


def exponents(words):
    return ((words >> 7) & 0xFF).astype(np.uint8)


def calibrate(root):
    counts = np.zeros(256, dtype=np.int64)
    seen = []
    for folder, meta in prompts(root, "calibration"):
        for path in sorted(folder.glob("layer_*.npz")):
            words, positions = read_keys(path)
            counts += np.bincount(exponents(words[:min(positions)]).ravel(), minlength=256)
        seen.append(meta["id"])
    if len(seen) == 0 or counts.sum() == 0:
        raise ValueError("no calibration keys available")
    ordered = np.argsort(-counts, kind="stable").astype(np.uint8)
    return {bits: ordered[:1 << bits] for bits in CODE_WIDTHS}, counts, seen


def pack_codes(codes, bits):
    if bits == 4:
        return (codes[::2] | (codes[1::2] << 4)).tobytes()
    return np.packbits((codes[None, :] >> np.arange(bits)[:, None]) & 1, axis=1,
                       bitorder="little").tobytes()


def unpack_codes(data, values, bits):
    codes = np.frombuffer(data, dtype=np.uint8)
    if bits == 4:
        expanded = np.empty(values, dtype=np.uint8)
        expanded[::2], expanded[1::2] = codes & 15, codes >> 4
        return expanded
    planes = np.unpackbits(codes.reshape(bits, values // 8), axis=1, bitorder="little")
    return np.bitwise_or.reduce(planes << np.arange(bits, dtype=np.uint8)[:, None], axis=0)


def encode_record(words, inverse, bits):
    if words.shape != (RECORD, WIDTH) or words.dtype != np.uint16:
        raise ValueError("only sealed full-size BF16 records can be compressed")
    flat = words.ravel()
    exponent = exponents(flat)
    selected = inverse[exponent]
    escape = np.flatnonzero(selected == 255)
    compressed_length = len(flat) + len(flat) * bits // 8 + 3 * len(escape)
    if compressed_length >= flat.nbytes:
        return b"\x00" + flat.astype("<u2", copy=False).tobytes(), len(escape)
    sign_fraction = ((flat & 127) | ((flat >> 8) & 128)).astype(np.uint8)
    selected[escape] = 0
    return (b"\x01" + sign_fraction.tobytes() + pack_codes(selected, bits)
            + escape.astype("<u2").tobytes() + exponent[escape].tobytes()), len(escape)


def decode_record(payload, codebook, bits):
    if payload[0] == 0:
        return np.frombuffer(payload, dtype="<u2", offset=1).reshape(-1, WIDTH)
    entries = RECORD * WIDTH
    code_start = 1 + entries
    escape_start = code_start + entries * bits // 8
    sm = np.frombuffer(payload, dtype=np.uint8, count=entries, offset=1).astype(np.uint16)
    codes = unpack_codes(memoryview(payload)[code_start:escape_start], entries, bits)
    exponent = codebook[codes]
    escape_count, remainder = divmod(len(payload) - escape_start, 3)
    if payload[0] != 1 or remainder:
        raise ValueError("invalid record tag or escape storage")
    positions = np.frombuffer(payload, dtype="<u2", count=escape_count, offset=escape_start)
    exponent[positions] = np.frombuffer(payload, dtype=np.uint8, offset=escape_start + 2 * escape_count)
    result = (sm & 127) | ((sm & 128) << 8) | (exponent.astype(np.uint16) << 7)
    return result.reshape(RECORD, WIDTH)


def rounded_bytes(size):
    return (size + ALIGNMENT - 1) // ALIGNMENT * ALIGNMENT


def replay(args, codebooks, output):
    inverse = {}
    stats = {}
    rows = []
    for bits, codebook in codebooks.items():
        codes = np.full(256, 255, dtype=np.uint8)
        codes[codebook] = np.arange(len(codebook), dtype=np.uint8)
        inverse[bits] = codes
    for folder, meta in prompts(args.traces, args.split):
        if args.prompt and meta["id"] not in args.prompt:
            continue
        workload = meta["workload"]
        counts = stats.setdefault(workload, {bits: dict(elements=0, escapes=0, records=0, raw_records=0)
                                             for bits in CODE_WIDTHS})
        for path in sorted(folder.glob("layer_*.npz")):
            layer = int(path.stem.split("_")[-1])
            if args.layer and layer not in args.layer:
                continue
            keys, positions = read_keys(path)
            if positions.tolist() != meta["query_positions"] or len(keys) != meta["length"]:
                raise ValueError(f"capture metadata disagree with tensors in {path}")
            for group in range(2):
                stream = np.ascontiguousarray(keys[:int(positions.max()), group])
                records = len(stream) // RECORD
                written = {}
                for bits, codebook in codebooks.items():
                    sizes = []
                    work = counts[bits]
                    for index in range(records):
                        full = stream[index * RECORD:(index + 1) * RECORD]
                        payload, escape_count = encode_record(full, inverse[bits], bits)
                        if not np.array_equal(decode_record(payload, codebook, bits), full):
                            raise ValueError(f"bitwise round trip failed for {path}, record {index}")
                        sizes.append(len(payload))
                        work["elements"] += full.size
                        work["escapes"] += escape_count
                        work["records"] += 1
                        work["raw_records"] += payload[0] == 0
                    written[bits] = (np.r_[0, np.cumsum(sizes, dtype=np.int64)],
                                     np.r_[0, np.cumsum([rounded_bytes(n) for n in sizes], dtype=np.int64)])
                for position in map(int, positions):
                    complete, tail = divmod(position, RECORD)
                    row = dict(prompt=meta["id"], layer=layer, group=group, position=position, workload=workload,
                               verified_keys=True, methods={})
                    for bits, (logical, padded) in written.items():
                        metadata = (1 << bits) + GROUP_HEADER_BYTES + DIRECTORY_BYTES * (complete + 1)
                        key_bytes = int(logical[complete]) + tail * KEY_BYTES + metadata
                        model_aligned = int(padded[complete]) + tail * KEY_BYTES + rounded_bytes(metadata)
                        total_value_bytes = position * VALUE_BYTES + NORM_BYTES
                        row["methods"][str(bits)] = dict(key_bytes=key_bytes, aligned_key_bytes=model_aligned,
                                                         logical_bytes=key_bytes + total_value_bytes,
                                                         key_fraction=key_bytes / (position * KEY_BYTES),
                                                         aligned_key_fraction=model_aligned / (position * KEY_BYTES),
                                                         dense_fraction=(key_bytes + total_value_bytes)
                                                         / (2 * position * KEY_BYTES), tail_tokens=tail)
                    output.write(json.dumps(row, allow_nan=False) + "\n")
                    rows.append(row)
        output.flush()
        print(f"{meta['id']}: {len(rows)} cumulative groups", flush=True)
    if not rows:
        raise ValueError("no eligible groups")
    return rows, stats


def summarize(rows, stats):
    panels = {}
    for workload in sorted(stats):
        selected = [row for row in rows if row["workload"] == workload]
        methods = {}
        for bits in CODE_WIDTHS:
            entries = [row["methods"][str(bits)] for row in selected]
            methods[bits] = dict(append=stats[workload][bits],
                                 **{name: describe([row[name] for row in entries]) for name in (
                                     "key_bytes", "key_fraction", "aligned_key_fraction", "dense_fraction")})
        panels[workload] = dict(groups=len(selected), methods=methods)
    return panels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("calibration", type=Path)
    parser.add_argument("traces", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--prompt", action="append", default=[])
    parser.add_argument("--layer", type=int, action="append", default=[])
    parser.add_argument("--split", default="evaluation")
    args = parser.parse_args()
    dictionaries, counts, calibration = calibrate(args.calibration)
    with args.output.open("w") as output:
        rows, stats = replay(args, dictionaries, output)
    result = dict(calibration=calibration, calibration_histogram=counts.tolist(),
                  exponent_dictionaries={bits: book.tolist() for bits, book in dictionaries.items()},
                  record_tokens=RECORD, width=WIDTH, offset_bytes=DIRECTORY_BYTES,
                  alignment_model_bytes=ALIGNMENT, groups=len(rows), panels=summarize(rows, stats))
    args.summary.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
