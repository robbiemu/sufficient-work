#!/usr/bin/env python3
"""Compare direct residue and canonical row reads, append, and fused weighted V on real histories."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
from random import Random
from statistics import median
from tempfile import TemporaryDirectory

import numpy as np

from benchmark_kv_lattice_native import f64, sample_specs, stream, summary, timed
from kv_cert_intervals import distance_upper
from kv_guarded_e8_values import classes_for, lattice_radius
from kv_lattice_native import NativeLatticeCodec
from kv_lattice_residue import ResidueCodec, ResidueStream, line, price


def digest(data):
    return sha256(data).hexdigest()


def repeats(call, count):
    return summary([timed(call)[1] for _ in range(count)])


class PositionedReads:
    """Count bytes actually returned by pread and the union of touched 128-byte lines per request."""

    def __init__(self, path):
        self.fd = os.open(path, os.O_RDONLY)

    def begin(self):
        self.bytes, self.calls, self.lines = 0, 0, set()

    def take(self, offset, size):
        out = os.pread(self.fd, size, offset)
        if len(out) != size:
            raise OSError("short physical read")
        self.bytes += size
        self.calls += 1
        if size:
            self.lines.update(range(offset // 128, (offset + size - 1) // 128 + 1))
        return out

    def cost(self):
        return self.bytes, self.calls, 128 * len(self.lines)

    def close(self):
        os.close(self.fd)


def physical_reads(native, direct, packed, represented, src, tags, folder):
    archive = folder / "canonical.bin"
    alternative = folder / "residue.bin"
    archive.write_bytes(packed.tobytes())
    alternative.write_bytes(src.wire())
    a, b = PositionedReads(archive), PositionedReads(alternative)
    n = len(packed)
    start_data = line(4 * ((n + 127) // 128 + 1))
    rng = Random(790128)
    out = {}
    try:
        for count, number in ((1, 128), (128, 16)):
            starts = ([rng.randrange(n) for _ in range(number)] if count == 1 else
                      [128 * rng.randrange(n // 128) for _ in range(number)])
            costs = {"canonical": [], "residue": []}
            clock = {m: [] for m in costs}
            for index in starts:
                a.begin()
                def read_canonical():
                    buf = a.take(79 * index, 79 * count)
                    return native.decode(np.frombuffer(buf, dtype=np.uint8).reshape(-1, 79))
                decoded, timing = timed(read_canonical)
                if not np.array_equal(decoded, represented[index:index + count]):
                    raise ArithmeticError("canonical file read differed")
                costs["canonical"].append(a.cost())
                clock["canonical"].append(timing)
                b.begin()
                def read_alternative():
                    record, row = divmod(index, 128)
                    bounds = b.take(4 * record, 8)
                    begin, end = [int.from_bytes(bounds[u:u + 4], "little") for u in (0, 4)]
                    if count == 128:
                        data = np.frombuffer(b.take(start_data + begin, end - begin), dtype=np.uint8)
                        local = ResidueStream(128, True, np.array([0, len(data)], dtype=np.uint32), data)
                        return direct.decode(local)
                    slot = row // 16
                    # Prefix directory plus Rice parameters occupies sixteen bytes.
                    meta = b.take(start_data + begin + 128, 16)
                    modes = int.from_bytes(meta[-2:], "little")
                    before = int.from_bytes(meta[2 * (slot - 1):2 * slot], "little") if slot else 0
                    desc = b.take(start_data + begin + 16 * slot, row % 16 + 1)
                    position = start_data + begin + 144 + before + sum(x or 79 for x in desc[:-1])
                    payload = b.take(position, desc[-1] or 79)
                    value, tag = direct.single(payload, modes, desc[-1])
                    return value[None, :], [tag]
                (decoded, received_tags), timing = timed(read_alternative)
                if (not np.array_equal(decoded, represented[index:index + count])
                        or not np.array_equal(received_tags, tags[index:index + count])):
                    raise ArithmeticError("file-backed residue fetch differed")
                costs["residue"].append(b.cost())
                clock["residue"].append(timing)
            out[str(count)] = {"requests": number, "formats": {}}
            for mode in costs:
                v = np.asarray(costs[mode])
                out[str(count)]["formats"][mode] = {"mean_pread_bytes": float(v[:, 0].mean()),
                    "mean_syscalls": float(v[:, 1].mean()), "mean_cold_128_line_bytes": float(v[:, 2].mean()),
                    "median_cpu_us_per_call": 1e6 * median(t["cpu_s"] for t in clock[mode]),
                    "median_wall_us_per_call": 1e6 * median(t["wall_s"] for t in clock[mode])}
    finally:
        a.close()
        b.close()
    return out


def worst_fixed_width(native, direct):
    from kv_lattice_finite import ShellIndex, from_coordinates

    # q=floor(zigzag(t)/4) requires |u| >= 8q for classical coordinate u.
    # Equality is attainable simultaneously with the zero Golay word, even
    # cosets and t=2q. The remaining integer budget is exactly 3018/2.
    budget = 1509
    increments = sorted((w * (2 * j + 1), i) for i, w in enumerate([2] * 120 + [1] * 8)
                        for j in range(40))  # even a lone q=39 costs more than the budget
    qs, spent = [0] * 128, 0
    for marginal, i in increments:
        if spent + marginal > budget: break
        spent += marginal
        qs[i] += 1
    if (sum(qs), spent, marginal) != (314, 1500, 10):
        raise ArithmeticError("integer shell optimization changed")
    ref = ShellIndex()
    pts = [from_coordinates("Leech" if b < 5 else "E8", 0, 0,
                            [2 * q for q in qs[24 * b:24 * b + (24 if b < 5 else 8)]]) for b in range(6)]
    rank = ref.product_rank(pts)
    wire = b"\x01\x00" + rank.to_bytes(77, "little")
    rows = np.frombuffer(wire * 128, dtype=np.uint8).reshape(-1, 79)
    lengths, _ = direct.widths(rows)
    if np.any(lengths[:, 0] != 99):
        raise ArithmeticError("maximal valid row failed to attain 99 direct bytes")
    for cap, expected_descriptor in ((98, 0), (99, 99)):
        s = direct.encode(rows, adaptive=False, cap=cap)
        if np.any(s.data[:128] != expected_descriptor) or not np.array_equal(direct.decode(s)[0], native.decode(rows)):
            raise ArithmeticError("witness failed the escape or direct boundary")
    return {"maximum_unary_quotient_sum": sum(qs), "minimum_cost_at_maximum": spent,
            "minimum_cost_for_one_more": spent + marginal, "budget": budget, "wire_bound_per_row": 99,
            "witness_half_norm_sq": 2 * spent, "canonical_witness_hex": wire.hex()}


def audit(native, direct):
    rng = Random(128612)
    total = native.cardinality
    ranks = [0, 1, total - 2, total - 1]
    for bit in range(0, total.bit_length(), 7):
        ranks.extend(x for x in [(1 << bit) - 1, 1 << bit, (1 << bit) + 1] if x < total)
    ranks.extend(rng.randrange(total) for _ in range(1024))
    rows = [bytes(79)]
    for i, rank in enumerate(ranks):
        code = (1, 128, 129, 33920)[i % 4]
        rows.append(code.to_bytes(2, "little") + rank.to_bytes(77, "little"))
    packed = np.frombuffer(b"".join(rows), dtype=np.uint8).reshape(-1, 79)
    ref = native.decode(packed)
    tags = np.arange(len(ref), dtype=np.uint16).astype(np.uint8) % 4
    lengths, _ = direct.widths(packed)
    branches = {"direct": 0, "escape": 0}
    for adapt, cap, pad in ((False, 79, False), (True, 79, True), (True, 88, True), (False, 254, False)):
        encoded = direct.encode(packed, adaptive=adapt, cap=cap, padded=pad, tags=tags)
        wire = encoded.wire()
        if len(wire) != price(lengths, len(packed), cap, adapt, pad):
            raise ArithmeticError("rank-probe storage price mismatch")
        wire_src = ResidueStream.from_wire(wire, len(packed), pad)
        actual, decoded_tags = direct.decode(wire_src)
        if not np.array_equal(actual, ref) or not np.array_equal(decoded_tags, tags):
            raise ArithmeticError("adversarial rank or radius tag changed")
        for r, begin in enumerate(wire_src.directory[:-1]):
            count = min(128, len(packed) - 128 * r)
            desc = wire_src.data[int(begin):int(begin) + count]
            branches["direct"] += int(np.count_nonzero(desc))
            branches["escape"] += int(np.sum(desc == 0))
    if min(branches.values()) <= 0:
        raise ArithmeticError("both direct and canonical escape must be exercised")

    # Include signed zero, subnormals, uniform maxima and arbitrary exponent
    # spreads in one partially open record. Test seal crossings separately.
    raw = np.zeros((259, 128), dtype=np.uint16)
    for i, w in enumerate((0x8000, 1, 0x807f, 0x80, 0x3f80, 0xff7f)):
        raw[i, i] = w
    raw[6] = 0x7f7f
    for i in range(7, 259):
        if i < 15:
            raw[i] = [rng.randrange(0x7f80) | (rng.randrange(2) << 15) for _ in range(128)]
        else:
            raw[i] = [rng.randrange(0x3d00, 0x4100) | (rng.randrange(2) << 15) for _ in range(128)]
    rank = native.pack(raw)
    lengths, _ = direct.widths(rank)
    for n in (0, 1, 15, 16, 17, 127, 128, 129, 255, 256, 259):
        src = direct.encode(raw[:n], tags=tags[:n], padded=True)
        if (src.wire() != direct.encode(rank[:n], tags=tags[:n], padded=True).wire()
                or len(src.wire()) != price(lengths, n, 88, True, True)):
            raise ArithmeticError("BF16 append differs from canonical transcode or causal prefix price")
        result, levels = direct.decode(src)
        if not np.array_equal(result, native.decode(rank[:n])) or not np.array_equal(levels, tags[:n]):
            raise ArithmeticError("open/closed prefix reconstruction changed")

    def reject(f):
        try:
            f()
        except ValueError:
            return
        raise ArithmeticError("malformed direct packet accepted")

    reject(lambda: direct.encode(raw[:1], cap=78))
    reject(lambda: direct.encode(raw[:1], tags=np.array([4], dtype=np.uint8)))
    reject(lambda: direct.encode(np.full((1, 128), 0xffff, dtype=np.uint16)))
    reject(lambda: direct.encode(np.full((1, 79), 255, dtype=np.uint8)))
    reject(lambda: direct.single(b"\x01", 0, 1))
    reject(lambda: direct.single(bytes(79), 4096, 0))
    reject(lambda: direct.single(bytes(78), 0, 0))
    src = direct.encode(rank, cap=254, padded=True)
    wire = src.wire()
    reject(lambda: ResidueStream.from_wire(wire[:-1], len(raw), True))
    header_start = line((len(raw) // 128 + 2) * 4)
    damaged = bytearray(wire)
    damaged[header_start + 143] |= 240
    reject(lambda: direct.decode(ResidueStream.from_wire(damaged, len(raw), True)))
    # Replace the first nonzero direct row's unary suffix by zeros.
    d = src.data
    index = next(i for i in range(128) if d[i] > 1)
    desc = int(d[index])
    at = 144 + sum(int(x) or 79 for x in d[:index])
    direct_row = bytearray(d[at:at + desc])
    params = int.from_bytes(d[142:144].tobytes(), "little")
    low_bytes = sum((3 if b < 5 else 1) * (1 + ((params >> (2 * b)) & 3)) for b in range(6))
    direct_row[11 + low_bytes:] = bytes(len(direct_row) - 11 - low_bytes)
    reject(lambda: direct.single(direct_row, params, desc))
    return {"arbitrary_rank_rows": len(packed), "finite_bf16_rows": len(raw),
            "crossing_prefixes": 11, "malformed_conditions": 10, "rank_probe_branches": branches,
            "radius_tags": [0, 1, 2, 3], "seed": 128612, "sharp_fixed2_bound": worst_fixed_width(native, direct)}


def benchmark(spec, args, native, direct, folder):
    words, local, weight, workload = stream(spec, args)
    weights = weight[:-1]
    packed = native.pack(words)
    expected = native.decode(packed)
    ref = native.weighted("lattice", packed, weights)
    n = len(words)
    lengths, _ = direct.widths(packed)
    scale_codes = np.ascontiguousarray(packed[:, :2]).view("<u2").ravel()
    calibration = json.loads((args.artifacts / "kv_decoder_guarded_e8_calibration_16k.json").read_bytes())
    levels = np.array(calibration["levels"], dtype=np.float64) / calibration["denominator"]
    residual = distance_upper(f64(words), expected)
    tags = classes_for(residual, scale_codes, levels)
    if np.any(residual > lattice_radius(scale_codes, tags, levels)):
        raise ArithmeticError("captured row exceeds its directed radius tag")
    fields = {k: spec[k] for k in ("source", "cohort", "prompt", "layer", "group")}
    output = {**fields, "workload": workload, "rows": n, "source_layer_sha256": spec["source_layer_sha256"],
              "canonical_sha256": digest(packed.tobytes()), "decoded_f64_le_sha256": digest(expected.astype("<f8").tobytes()),
              "weights_f64_le_sha256": digest(weight.astype("<f8").tobytes()), "radius_tags_sha256": digest(tags.tobytes()),
              "radius_tag_counts": np.bincount(tags, minlength=4).tolist(),
              "output_f64_le_sha256": digest((ref + weight[-1, :, None] * local).astype("<f8").tobytes()), "formats": {}}
    tm = np.empty_like(expected)
    base = {"pack_from_bf16": lambda: native.pack(words), "decode": lambda: native.decode_into(packed, tm),
            "weighted_lattice": lambda: native.weighted("lattice", packed, weights),
            "weighted_dense_bf16": lambda: native.weighted("bf16", words, weights)}
    output["canonical_timing"] = {k: repeats(v, args.repeats) for k,v in base.items()}
    for adaptive in (False, True):
        for cap in (79, 82, 84, 88, 96, 254):
            src = direct.encode(packed, adaptive=adaptive, cap=cap, padded=True, tags=tags)
            wire = src.wire()
            if len(wire) != price(lengths, n, cap, adaptive, True):
                raise ArithmeticError("physical stream price differs")
            stored = ResidueStream.from_wire(wire, n, True)
            got, levels = direct.decode(stored)
            if (not np.array_equal(got, expected) or not np.array_equal(levels, tags)
                    or not np.array_equal(direct.weighted(stored, weights), ref)):
                raise ArithmeticError("native weighted direct result or radius changed")
            label = ("adaptive" if adaptive else "fixed") + str(cap)
            result = {"wire_bytes": len(wire), "wire_sha256": digest(wire),
                      "canonical_escapes": sum(int(np.sum(stored.data[int(s):int(s) + min(128, n - 128 * i)] == 0))
                                               for i,s in enumerate(stored.directory[:-1])),
                      "decode": repeats(lambda: direct.decode(stored), args.repeats),
                      "weighted": repeats(lambda: direct.weighted(stored, weights), args.repeats)}
            if adaptive and cap == 88:
                direct_raw = direct.encode(words, adaptive=True, cap=cap, padded=True, tags=tags)
                if direct_raw.wire() != wire:
                    raise ArithmeticError("append from captured BF16 differs from transcoding its canonical rank")
                result["pack_from_bf16"] = repeats(lambda: direct.encode(words, adaptive=True, cap=cap,
                                                                          padded=True, tags=tags), args.repeats)
                output["file_reads"] = physical_reads(native, direct, packed, expected, stored, tags, folder)
                # Re-encode all query prefixes. This checks the fixed-k open
                # tail even if a later query has caused its record to seal.
                for prefix in {n, max(0,n-1), max(0,n-2), max(0,n-3)}:
                    causal = direct.encode(packed[:prefix], adaptive=True, cap=cap, padded=True, tags=tags[:prefix])
                    if len(causal.wire()) != price(lengths, prefix, cap, True, True):
                        raise ArithmeticError("causal prefix layout mismatch")
            output["formats"][label] = result
    return output


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("original", type=Path)
    p.add_argument("follow_up", type=Path)
    p.add_argument("library", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    p.add_argument("--repeats", type=int, default=3)
    args = p.parse_args()
    env = {k: os.getenv(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}
    if any(v != "1" for v in env.values()) or args.repeats < 1:
        p.error("set all three BLAS threading variables to 1 and choose a positive repetition count")
    direct, native = ResidueCodec(args.library), NativeLatticeCodec(args.library)
    report = {"machine": platform.platform(), "compiler": native.compiler, "gmp": native.gmp,
              "single_thread_environment": env, "repeats": args.repeats, "arithmetic_audit": audit(native, direct),
              "radius_calibration_sha256": digest((args.artifacts / "kv_decoder_guarded_e8_calibration_16k.json").read_bytes()),
              "streams": [], "protocol": ("Prepared CPU kernels with supplied historical normalized six-head weights. "
              "Fused outputs match canonical exactly. Timed direct decode allocates binary64 values and tag output; "
              "canonical decode reuses its binary64 buffer. File trials use actual positioned reads in a warm "
              "temporary file and compare values with the canonical input. Cold line spans are a layout model.")}
    with TemporaryDirectory() as scratch:
        for spec in sample_specs(args.artifacts):
            if spec["source"] != "finite":
                continue
            example = benchmark(spec, args, native, direct, Path(scratch))
            report["streams"].append(example)
            print(f'Checked {example["cohort"]}, {example["prompt"]}', flush=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
