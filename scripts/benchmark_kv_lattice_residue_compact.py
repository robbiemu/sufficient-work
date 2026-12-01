#!/usr/bin/env python3
"""Benchmark independently removable wire bits, file-backed reads and two-bit certificate transport."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from multiprocessing import get_context
import os
from pathlib import Path
from random import Random
import resource
from statistics import median
import sys
from tempfile import TemporaryDirectory

import numpy as np

from benchmark_kv_lattice_native import f64, sample_specs, stream, timed
from benchmark_kv_lattice_residue import PositionedReads, repeats
from kv_cert_intervals import distance_upper
from kv_guarded_e8_values import classes_for, lattice_radius
from kv_lattice_native import NativeLatticeCodec
from kv_lattice_residue import ResidueCodec, line
from kv_lattice_residue_compact import CompactCodec, CompactStream, prefix_price, prices


def digest(data):
    return sha256(data).hexdigest()


def read_one(native, packet, rows, file, index, number):
    record, row = divmod(index, 128)
    size = (rows + 127) // 128
    front = line(4 * (size + 1))
    bounds = file.take(4 * record, 8)
    begin, end = (int.from_bytes(bounds[j : j + 4], "little") for j in (0, 4))
    if number == 128:
        data = np.frombuffer(file.take(front + begin, end - begin), dtype=np.uint8)
        s = CompactStream(128, True, np.array([0, len(data)], dtype=np.uint32), data, packet.flags)
        return native.decode(s)
    meta = file.take(front + begin, 18)
    modes, base, selector = int.from_bytes(meta[:2], "little"), meta[2], meta[3]
    bits, esc, raw = selector & 15, bool(selector & 16), bool(selector & 32)
    if bits > 8:
        raise ArithmeticError("invalid descriptor width")
    slot, inside = divmod(row, 16)
    before = 0 if not slot else int.from_bytes(meta[4 + 2 * (slot - 1) : 4 + 2 * slot], "little")
    bitstream = (
        int.from_bytes(file.take(front + begin + 18 + 2 * slot * bits, ((inside + 1) * bits + 7) // 8), "little")
        if bits
        else 0
    )
    mask = (1 << bits) - 1
    descs = []
    for j in range(inside + 1):
        value = (bitstream >> (bits * j)) & mask
        descs.append(value if raw else (0 if esc and value == mask else base + value))
    desc = descs[-1]
    pos = front + begin + 18 + 16 * bits + before + sum(x or 79 for x in descs[:-1])
    value, tag = native.single(file.take(pos, desc or 79), modes, desc, packet.flags)
    return value[None], [tag]


def file_trials(native, s, expected, tags, path):
    path.write_bytes(s.wire())
    file = PositionedReads(path)
    rng = Random(790128)
    result = {}
    try:
        for number, trials in ((1, 128), (128, 16)):
            starts = (
                [rng.randrange(s.rows) for _ in range(trials)]
                if number == 1
                else [128 * rng.randrange(s.rows // 128) for _ in range(trials)]
            )
            costs, cpu, wall = [], [], []
            for i in starts:
                file.begin()
                (values, levels), timing = timed(lambda: read_one(native, s, s.rows, file, i, number))
                if not np.array_equal(values, expected[i : i + number]) or not np.array_equal(
                    levels, tags[i : i + number]
                ):
                    raise ArithmeticError("direct positioned read failed")
                costs.append(file.cost())
                cpu.append(timing["cpu_s"] * 1e6)
                wall.append(timing["wall_s"] * 1e6)
            c = np.mean(costs, axis=0)
            result[str(number)] = {
                "requests": trials,
                "mean_pread_bytes": c[0],
                "mean_pread_calls": c[1],
                "mean_cold_line_bytes": c[2],
                "median_cpu_us": median(cpu),
                "median_wall_us": median(wall),
            }
    finally:
        file.close()
    return result


def isolated_reader(job):
    library, path, weights_path, n, want = job
    data = path.read_bytes()
    weights = np.load(weights_path, allow_pickle=False)
    s = CompactStream.from_wire(data, n, True, 7)
    factor = 1 if sys.platform == "darwin" else 1024
    before = factor * resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    c = CompactCodec(library)
    loaded = factor * resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    answer, timing = timed(lambda: c.weighted(s, weights))
    after = factor * resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if digest(answer.astype("<f8").tobytes()) != want:
        raise ArithmeticError("fresh reader differs from canonical")
    return {
        "peak_rss_before_library_bytes": before,
        "peak_rss_after_library_bytes": loaded,
        "peak_rss_after_first_weighted_read_bytes": after,
        "fused_first_read": timing,
    }


def audit(native, original, compact, artifacts):
    rng = Random(320179)
    total = native.cardinality
    ranks = {0, 1, total - 1, total - 2, *(rng.randrange(total) for _ in range(1024))}
    for i in range(0, total.bit_length(), 5):
        ranks.update(x for x in ((1 << i) - 1, 1 << i, (1 << i) + 1) if 0 <= x < total)
    golden = json.loads((artifacts / "kv_decoder_lattice_residue_benchmark_16k.json").read_text())[
        "arithmetic_audit"
    ]["sharp_fixed2_bound"]
    cases = [bytes(79)] * 128 + [bytes.fromhex(golden["canonical_witness_hex"])] * 128
    cases += [
        ((1, 128, 129, 33920)[i % 4]).to_bytes(2, "little") + r.to_bytes(77, "little")
        for i, r in enumerate(sorted(ranks))
    ]
    p = np.frombuffer(b"".join(cases), dtype=np.uint8).reshape(-1, 79)
    tags = np.arange(len(p), dtype=np.uint16).astype(np.uint8) % 4
    ref = native.decode(p)
    lengths, hist, _ = compact.stats(p)
    if not np.all(hist["coordinates"].sum(axis=1) == len(p) - 128) or hist["scales"].sum() != len(p):
        raise ArithmeticError("edge-case symbol census differs")
    dir_bits = Counter()
    for adapt in (False, True):
        for f in range(8):
            for cap in (79, 88, 99):
                s = compact.encode(p, flags=f, adaptive=adapt, cap=cap, padded=True, tags=tags)
                wire = s.wire()
                if f == 0 and wire != original.encode(p, adaptive=adapt, cap=cap, padded=True, tags=tags).wire():
                    raise ArithmeticError("the all-disabled variant changed the original direct format")
                v, t = compact.decode(CompactStream.from_wire(wire, len(p), True, f))
                if not np.array_equal(v, ref) or not np.array_equal(t, tags):
                    raise ArithmeticError("rank, parity or tag differs across wire variants")
                costs, bits = prices(lengths, adapt, cap, f)
                if len(wire) != prefix_price(lengths, len(p), adapt, cap, f, costs)[1]:
                    raise ArithmeticError("rank fixture physical prices differ")
                if f & 4:
                    dir_bits.update(map(int, bits))
                    for i in (0, 127, 128, 255, 256, len(p) - 1):
                        one, cls = compact.decode(s, i, 1)
                        if not np.array_equal(one, ref[i : i + 1]) or cls[0] != tags[i]:
                            raise ArithmeticError("independent compact row fetch differs")
    w = np.zeros((259, 128), dtype=np.uint16)
    for i in range(1, len(w)):
        if i < 10:
            w[i] = [rng.randrange(0x7F80) | (rng.randrange(2) << 15) for _ in range(128)]
        else:
            w[i] = [rng.randrange(0x3E00, 0x4100) | (rng.randrange(2) << 15) for _ in range(128)]
    w[1] = 0x7F7F
    w[2, ::2] = 1
    w[3] = 0x8000
    p = native.pack(w)
    lengths, _, _ = compact.stats(p)
    for size in (0, 1, 15, 16, 17, 127, 128, 129, 255, 256, 259):
        for flags in (1, 2, 4, 7):
            actual = compact.encode(w[:size], flags=flags, padded=True, tags=tags[:size])
            stored = compact.encode(p[:size], flags=flags, padded=True, tags=tags[:size])
            estimate = prefix_price(lengths, size, True, 88, flags, prices(lengths, True, 88, flags)[0])
            if (
                actual.wire() != stored.wire()
                or len(actual.wire()) != estimate[1]
                or not np.array_equal(compact.decode(actual)[0], native.decode(p[:size]))
            ):
                raise ArithmeticError("open record BF16 append or prefix price differs")

    def rejects(fn):
        try:
            fn()
        except ValueError:
            return
        raise ArithmeticError("invalid compact packet accepted")

    s = compact.encode(p, flags=7, padded=True)
    for idx, bad in ((3, 15), (3, 40), (3, 192), (1, 255)):
        d = s.data.copy()
        d[idx] = bad
        corrupt = CompactStream(s.rows, s.padded, s.directory, d, 7)
        rejects(lambda: compact.decode(corrupt))
    rejects(lambda: compact.single(bytes(12), 0, 12, 7))
    rejects(lambda: compact.single(b"\x05", 0, 1, 7))
    return {
        "rank_domain_rows": len(cases),
        "variant_options_checked": 48,
        "bf16_rows": len(w),
        "causal_prefixes": 11,
        "sealed_descriptor_widths_exercised": dict(sorted(dir_bits.items())),
        "malformed": 6,
        "seed": 320179,
    }


def benchmark(spec, args, native, original, compact, scratch):
    w, local, weight, workload = stream(spec, args)
    n = len(w)
    weights = weight[:-1]
    packed = native.pack(w)
    values = native.decode(packed)
    scales = np.ascontiguousarray(packed[:, :2]).view("<u2").ravel()
    calibration = json.loads((args.artifacts / "kv_decoder_guarded_e8_calibration_16k.json").read_bytes())
    levels = np.array(calibration["levels"], dtype=np.float64) / calibration["denominator"]
    residual = distance_upper(f64(w), values)
    tags = classes_for(residual, scales, levels)
    canonical = native.weighted("lattice", packed, weights)
    baseline = original.encode(packed, padded=True, tags=tags)
    lens, _, _ = compact.stats(packed)
    out = {k: spec[k] for k in ("cohort", "prompt", "layer", "group", "source_layer_sha256")}
    out.update(
        workload=workload,
        rows=n,
        calibrated_radius_class_counts=np.bincount(tags, minlength=4).tolist(),
        canonical_output_sha256=digest(canonical.astype("<f8").tobytes()),
        weighted_bf16=repeats(lambda: native.weighted("bf16", w, weights), args.repeats),
        weighted_canonical=repeats(lambda: native.weighted("lattice", packed, weights), args.repeats),
        basic_original_reader=repeats(lambda: original.weighted(baseline, weights), args.repeats),
        formats={},
    )
    for name, flags, cap in (
        ("baseline", 0, 88),
        ("parity", 1, 88),
        ("header", 2, 88),
        ("parity_header", 3, 88),
        ("directory", 4, 88),
        ("compact79", 7, 79),
        ("compact82", 7, 82),
        ("compact88", 7, 88),
    ):
        s = compact.encode(packed, flags=flags, cap=cap, padded=True, tags=tags)
        wire = s.wire()
        if not flags and wire != baseline.wire():
            raise ArithmeticError("basic format mismatch")
        if len(wire) != prefix_price(lens, n, True, cap, flags, prices(lens, True, cap, flags)[0])[1]:
            raise ArithmeticError("physical compact layout differs from ledger")
        stored = CompactStream.from_wire(wire, n, True, flags)
        got, cls = compact.decode(stored)
        if (
            not np.array_equal(got, values)
            or not np.array_equal(cls, tags)
            or np.any(residual > lattice_radius(scales, cls, levels))
            or not np.array_equal(compact.weighted(stored, weights), canonical)
        ):
            raise ArithmeticError("decoded values, directed tags or six-head sum differs")
        entry = {
            "wire_bytes": len(wire),
            "wire_sha256": digest(wire),
            "decode": repeats(lambda: compact.decode(stored), args.repeats),
            "weighted": repeats(lambda: compact.weighted(stored, weights), args.repeats),
        }
        if name == "compact88":
            if compact.encode(w, flags=flags, cap=cap, padded=True, tags=tags).wire() != wire:
                raise ArithmeticError("raw append and compact transcode differ")
            entry["append_bf16"] = repeats(
                lambda: compact.encode(w, flags=flags, cap=cap, padded=True, tags=tags), args.repeats
            )
            save = scratch / "compact.u8"
            entry["positioned_reads"] = file_trials(compact, stored, values, tags, save)
            weights_path = scratch / "weights.npy"
            np.save(weights_path, weights, allow_pickle=False)
            with get_context("spawn").Pool(1) as pool:
                entry["fresh_reader"] = pool.apply(
                    isolated_reader, ((args.library, save, weights_path, n, out["canonical_output_sha256"]),)
                )
        out["formats"][name] = entry
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("original", type=Path)
    ap.add_argument("follow_up", type=Path)
    ap.add_argument("library", type=Path)
    ap.add_argument("output", type=Path)
    ap.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    ap.add_argument("--repeats", type=int, default=5)
    args = ap.parse_args()
    env = {k: os.getenv(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}
    if args.repeats < 1 or any(x != "1" for x in env.values()):
        ap.error("use a positive repeat count and single-threaded BLAS")
    native, original, compact = (
        NativeLatticeCodec(args.library),
        ResidueCodec(args.library),
        CompactCodec(args.library),
    )
    report = {
        "repeats": args.repeats,
        "threads": env,
        "compiler": native.compiler,
        "gmp": native.gmp,
        "audit": audit(native, original, compact, args.artifacts),
        "streams": [],
    }
    with TemporaryDirectory() as tmp:
        for spec in sample_specs(args.artifacts):
            if spec["source"] == "finite":
                report["streams"].append(benchmark(spec, args, native, original, compact, Path(tmp)))
                print(f"Checked {spec['cohort']} {spec['prompt']}", flush=True)
    args.output.write_text(json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
