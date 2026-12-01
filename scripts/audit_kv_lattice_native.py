#!/usr/bin/env python3
"""Audit the native 79-byte wire codec against independent arbitrary-integer Python calculations."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from random import Random

import numpy as np

from kv_lattice_finite import KINDS, ShellIndex, bf16_units, scale_code
from kv_lattice_native import NativeLatticeCodec


def digest(payload):
    return sha256(payload).hexdigest()


def rank_case(rank, code=1):
    return code.to_bytes(2, "little") + rank.to_bytes(77, "little")


def rank_audit(codec, reference):
    total = reference.suffix[0][-1]
    rng = Random(614134)
    # The bit neighborhoods cross machine limbs and both ends of the wire domain.
    probes = {0, 1, total - 1, total - 2, *(rng.randrange(total) for _ in range(512))}
    for bit in range(total.bit_length()):
        probes.update((1 << bit) + d for d in (-1, 0, 1))

    def near(rank):
        probes.update((rank - 1, rank, rank + 1))

    # Slice the product in exact Python order. At several successive block
    # prefixes include the beginnings and ends of shells, residue classes,
    # Golay words and first-coordinate branches (including unreachable gaps).
    remaining = reference.limit
    start = 0
    chosen_prefix = (197, 428, 61, 831, 233, 0)
    for b, kind in enumerate(KINDS):
        suffix = reference.suffix[b + 1]
        shell_prefix = [0]
        for shell in range(remaining + 1):
            shell_prefix.append(shell_prefix[-1] + reference.shells[kind][shell] * suffix[remaining - shell])
        sample = {0, 1, 2, 3, 8, 31, 32, 33, 63, 64, 127, 128, remaining // 2, remaining - 1, remaining}
        for shell in sorted(s for s in sample if 0 <= s <= remaining):
            base, unit = start + shell_prefix[shell], suffix[remaining - shell]
            near(base)
            for odd, words, digits, k, count in reference.groups(kind, shell):
                if count:
                    for i in {0, 1, len(words) // 2, len(words) - 1, len(words)}:
                        near(base + i * count * unit)
                    first = 0
                    for energy, t in reference.choices[digits[0]]:
                        if energy > k: break
                        n = reference.count(digits[1:], k - energy, int(kind == "Leech" and odd) ^ (t & 1))
                        if n and (abs(t) <= 2 or first + n == count):
                            near(base + first * unit)
                            near(base + (first + n) * unit)
                        first += n
                    if first != count:
                        raise ArithmeticError("first-coordinate branches do not partition the component")
                base += len(words) * count * unit
            if base != start + shell_prefix[shell + 1]:
                raise ArithmeticError("reference residue sizes do not cover shell")
        chosen = chosen_prefix[b]
        start += shell_prefix[chosen]
        remaining -= chosen

    ordered = sorted(r for r in probes if 0 <= r < total)
    hashes = sha256()
    scales = (1, 128, 129, 16611, 33920)
    for start in range(0, len(ordered), 128):
        cases = [rank_case(r, scales[(start + i) % len(scales)]) for i, r in enumerate(ordered[start:start + 128])]
        records = np.frombuffer(b"".join(cases), dtype=np.uint8).reshape(-1, 79)
        if not np.array_equal(codec.rerank(records), records):
            raise ArithmeticError("native point-to-rank round trip differs")
        expected = np.array([reference.decode(row) for row in cases], dtype="<f8").tobytes()
        if codec.decode(records).astype("<f8").tobytes() != expected:
            raise ArithmeticError("native unranking disagrees with reference")
        hashes.update(records.tobytes())
    return {"cases": len(ordered), "payload_sha256": hashes.hexdigest(), "seed": 614134}


def finite_audit(codec, reference, archived):
    # A singleton has exactly representable norm. Its scale equals its absolute
    # value, so its normalized target, hence its rank, depends only on sign and
    # coordinate. Reference-encode both signs at every coordinate independently.
    anchors = {}
    for sign in (0, 0x8000):
        for column in range(128):
            row = [0] * 128
            row[column] = sign | 0x3f80
            anchors[sign, column] = reference.encode(row)[2:]
    finite = [w for w in range(65536) if (w & 0x7f80) != 0x7f80]
    hashes, wide = sha256(), 0
    for start in range(0, len(finite), 512):
        chunk = finite[start:start + 512]
        rows = np.zeros((len(chunk), 128), dtype=np.uint16)
        expected = bytearray()
        for i, w in enumerate(chunk):
            column = (53 + 37 * (w & 32767)) % 128
            rows[i, column] = w
            code = scale_code(bf16_units(w) ** 2)
            expected += code.to_bytes(2, "little") + (anchors[w & 0x8000, column] if code else bytes(77))
        packed, fallback = codec.pack_with_stats(rows)
        wide += fallback
        if packed.tobytes() != expected:
            raise ArithmeticError("a finite singleton differs in scale or rank")
        hashes.update(expected)

    rng = Random(923104)
    fixtures = {
        "signed_zero": [0, 0x8000] * 64,
        "one_min_subnormal": [1] + [0] * 127,
        "all_min_subnormal": [1] * 128,
        "subnormal_normal_boundary": [0x7e, 0x807f, 0x80, 0x8081] * 32,
        "maximum_single": [0xff7f] + [0] * 127,
        "maximum_row": [0x7f7f] * 128,
        "mixed_extremes": [0xff7f, 1, 0x7f7e, 0x8001, 0x3f80, 0, 2, 0x7f7f] * 16,
    }
    for gap in range(22, 66):
        # These span both sides of the integer fast-path exponent cutoff.
        base = 0x7e00 - 128 * gap
        fixtures[f"gap_{gap}"] = [base, 0xfe00, 0x7e01, base | 32768] * 32
    for i in range(16):
        fixtures[f"dynamic_{i}"] = [rng.randrange(0x7f80) | (rng.randrange(2) << 15) for _ in range(128)]
        fixtures[f"small_{i}"] = [rng.randrange(1, 254) | (rng.randrange(2) << 15) for _ in range(128)]
    for i in range(12):
        # Most coordinates have equal magnitude, with alternating signs,
        # adjacent mantissas or tiny perturbations in multiple residue classes.
        large = 0x435e
        small = 1 if i % 2 else large - 1
        palette = [0, large, large | 0x8000, small, small | 0x8000]
        fixtures[f"ties_{i}"] = [rng.choice(palette) for _ in range(128)]
    rows = np.array(list(fixtures.values()), dtype=np.uint16)
    packed, branch = codec.pack_with_stats(rows)
    decoded = codec.decode(packed)
    pinned_count = 0
    for i, (name, words) in enumerate(fixtures.items()):
        exact = reference.encode(words)
        if name in archived:
            if exact.hex() != archived[name]["payload_hex"]:
                raise ArithmeticError(f"published BF16 fixture {name} changed")
            pinned_count += 1
        if exact != packed[i].tobytes() or decoded[i].tolist() != reference.decode(exact):
            raise ArithmeticError(f"mixed finite fixture {name} differs")
    # Every archived fixture (including its original RNG sequence) has
    # independently published bytes; decode and rerank the complete wire set.
    pinned_bytes = [bytes.fromhex(archived[key]["payload_hex"]) for key in sorted(archived)]
    pinned = np.frombuffer(b"".join(pinned_bytes), dtype=np.uint8).reshape(-1, 79)
    if (not np.array_equal(codec.rerank(pinned), pinned)
            or not np.array_equal(codec.decode(pinned), [reference.decode(w) for w in pinned_bytes])):
        raise ArithmeticError("archived payload decode disagrees")
    if not 0 < branch < len(rows):
        raise ArithmeticError("both native nearest-point arithmetic paths must be exercised")
    return {"singletons": len(finite), "singleton_anchor_rows": len(anchors), "singleton_wide_rows": wide,
            "singleton_payload_sha256": hashes.hexdigest(), "mixed_rows": len(rows), "mixed_wide_rows": branch,
            "mixed_payload_sha256": digest(packed.tobytes()), "regenerated_archived_fixture_rows": pinned_count,
            "archived_payloads_decoded_and_reranked": len(pinned), "mixed_seed": 923104}


def malformed(codec):
    def rejects(task):
        try:
            task()
        except ValueError:
            return
        raise ArithmeticError("malformed input was accepted")

    for w in range(65536):
        if (w & 0x7f80) == 0x7f80:
            row = np.zeros((1, 128), dtype=np.uint16)
            row[0, w % 128] = w
            rejects(lambda: codec.pack(row))
    bad = [rank_case(1, 0), rank_case(1 << 615, 0), rank_case(0, 33921), rank_case(0, 65535),
           rank_case(codec.cardinality), rank_case(codec.cardinality + 1), rank_case(1 << 614),
           bytes([255]) * 79, rank_case((1 << 616) - 1)]
    for record in bad:
        packed = np.frombuffer(bytes(79) + record, dtype=np.uint8).reshape(-1, 79)
        rejects(lambda: codec.decode(packed))
        rejects(lambda: codec.rerank(packed))
        rejects(lambda: codec.weighted("lattice", packed, np.ones((2, 6))))
    rejects(lambda: codec.pack(np.zeros((2, 127), dtype=np.uint16)))
    rejects(lambda: codec.decode(np.zeros((1, 78), dtype=np.uint8)))
    rejects(lambda: codec.decode_into(np.zeros((2, 79), dtype=np.uint8), np.zeros((1, 128))))
    if codec.decode(codec.pack(np.zeros((0, 128), dtype=np.uint16))).shape != (0, 128):
        raise ArithmeticError("empty batch failed")
    if np.any(codec.decode(np.zeros((1, 79), dtype=np.uint8))):
        raise ArithmeticError("failed batch disturbed subsequent decoding")
    return {"nonfinite_words_rejected": 256, "invalid_payloads_rejected_by_each_reader": len(bad),
            "wrong_shapes_rejected": 3, "empty_batch_and_reuse_after_failure": True}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("library", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    args = ap.parse_args()
    codec, reference = NativeLatticeCodec(args.library), ShellIndex()
    pinned = args.artifacts / "kv_decoder_lattice_finite_16k.json"
    evidence = json.loads(pinned.read_bytes())
    total = evidence["formats"]["leech_e8_79"]["exact_points"]
    if total != reference.suffix[0][-1] or total != codec.cardinality:
        raise ArithmeticError("product ball cardinality mismatch")
    report = {"cardinality": str(total), "rank_bits": total.bit_length(),
              "archived_finite_codec_sha256": digest(pinned.read_bytes()),
              "arbitrary_ranks": rank_audit(codec, reference),
              "bf16": finite_audit(codec, reference, evidence["cpu_codec"]["row_fixtures"]),
              "malformed": malformed(codec)}
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
