#!/usr/bin/env python3
"""Exercise real synopsis and value-body reads on calibrated held-out streams and adversarial files."""

import argparse
from collections import Counter
import json
import os
from pathlib import Path
from random import Random
from statistics import median
from tempfile import TemporaryDirectory

import numpy as np

from benchmark_kv_lattice_native import f64, sample_specs, stream, timed
from benchmark_kv_lattice_residue import PositionedReads, repeats
from kv_cert_intervals import distance_upper
from kv_guarded_e8_values import classes_for, lattice_radius
from kv_lattice_native import NativeLatticeCodec
from kv_lattice_plane_pread import PlaneFile, symbols
from kv_lattice_residue import line
from kv_lattice_scale_planes import ScalePlaneCodec, ScalePlaneStream
from replay_kv_lattice_residue import digest


def assert_same(x, y):
    if not np.array_equal(x, y):
        raise ArithmeticError("physical data differs from the reference")


def must_reject(f):
    try:
        f()
    except ValueError:
        return
    raise ArithmeticError("malformed plane was accepted")


def trials(file, fn, items, check):
    costs = []
    cpu = []
    wall = []
    for item in items:
        file.begin()
        res, t = timed(lambda: fn(item))
        check(item, res)
        costs.append(file.cost())
        cpu.append(t["cpu_s"] * 1e6)
        wall.append(t["wall_s"] * 1e6)
    m = np.mean(costs, axis=0)
    return {
        "requests": len(items),
        "mean_pread_bytes": m[0],
        "mean_pread_calls": m[1],
        "mean_cold_128B_line_bytes": m[2],
        "median_cpu_us": median(cpu),
        "median_wall_us": median(wall),
    }


def audit(k, c, artifacts, scratch):
    rng = Random(503921)
    gold = json.loads((artifacts / "kv_decoder_lattice_residue_benchmark_16k.json").read_bytes())[
        "arithmetic_audit"
    ]["sharp_fixed2_bound"]
    golden = bytes.fromhex(gold["canonical_witness_hex"])
    rows = [bytes(79)] * 128
    for b in range(17):
        for j in range(128):
            scale = 1 + ((1 << (b - 1)) if b > 0 and (j % 2) else 0)
            rank = (0, k.cardinality - 1, rng.randrange(k.cardinality))[j % 3]
            rows.append(scale.to_bytes(2, "little") + rank.to_bytes(77, "little"))
    rows += [golden] * 128 + [
        bytes(2) + (bytes(77))
        if i % 3 == 0
        else (33920).to_bytes(2, "little") + rng.randrange(k.cardinality).to_bytes(77, "little")
        for i in range(113)
    ]
    p = np.frombuffer(b"".join(rows), dtype=np.uint8).reshape(-1, 79)
    n = len(p)
    tags = np.array([rng.randrange(4) for _ in range(n)], dtype=np.uint8)
    expected = k.decode(p)
    scales = np.ascontiguousarray(p[:, :2]).view("<u2").ravel()
    escape_counts = {}
    scale_widths = {}
    for cap in (79, 88, 97, 99):
        for adaptive in (False, True):
            for pad in (False, True):
                s = c.encode(p, cap=cap, adaptive=adaptive, padded=pad, tags=tags)
                stored = ScalePlaneStream.from_wire(s.wire(), n, pad)
                layout = c.layout(stored)
                v, t = c.decode(stored)
                h, tc = c.headers(stored)
                assert_same(v, expected)
                assert_same(t, tags)
                assert_same(h, scales)
                assert_same(tc, tags)
                assert_same(layout.scale_bits[1:18], np.arange(17))
                for r in (0, 1, 16, 17, 18, 19):
                    assert_same(c.record(stored, layout, r, h, tc), expected[128 * r : 128 * (r + 1)])
                if pad and not adaptive:
                    path = scratch / "adversarial.bin"
                    path.write_bytes(s.wire())
                    meter = PositionedReads(path)
                    f = PlaneFile(meter, n, c)
                    meter.begin()
                    try:
                        # All b=0..16, including row/byte transitions and the last incomplete record.
                        for at in (
                            0,
                            1,
                            7,
                            8,
                            15,
                            16,
                            31,
                            32,
                            63,
                            64,
                            126,
                            127,
                            128,
                            129,
                            255,
                            256,
                            2047,
                            2175,
                            n - 1,
                        ):
                            length = min(3, n - at)
                            sc, tc, _ = f.headers(at, length)
                            assert_same(sc, scales[at : at + length])
                            assert_same(tc, tags[at : at + length])
                            one, tag = f.single(at)
                            assert_same(one, expected[at])
                            assert_same(tag, tags[at])
                        full = f.headers()
                        exact = np.zeros((n, 128))
                        all_reads = 0
                        for r, reg in enumerate(full[2]):
                            a = 128 * r
                            b = min(a + 128, n)
                            meter.begin()
                            buf = f.body(reg, b - a, exact=True)
                            all_reads += meter.cost()[0]
                            exact[a:b] = c.decode_body(buf, full[0][a:b], full[1][a:b])
                        assert_same(exact, expected)
                        assert_same(all_reads, layout.body.sum())
                    finally:
                        meter.close()
                    scale_widths[str(cap)] = sorted(set(map(int, layout.scale_bits)))
                    # The sharp V2 witness takes its canonical rank at cap 88, its direct coordinates at 97.
                    off = int(s.directory[18] + layout.reserved_header[18])
                    low, code = s.data[off + 2 : off + 4]
                    escape_counts[str(cap)] = bool(code & 16 and (code & 15) == 0 and low == 0)
    if escape_counts != {"79": True, "88": True, "97": False, "99": False}:
        raise ArithmeticError("sharp witness did not traverse the expected rank/direct pathways")
    w = np.array(
        [[rng.randrange(0x7F80) | (rng.randrange(2) << 15) for _ in range(128)] for _ in range(259)],
        dtype=np.uint16,
    )
    w[0] = 0
    w[1] = 0x7F7F
    w[2] = 0x8000
    w[3] = 1
    w[4, ::2] = 0x8001
    cp = k.pack(w)
    ref = k.decode(cp)
    for n0 in (0, 1, 15, 16, 17, 63, 126, 127, 128, 129, 255, 256, 259):
        s = c.encode(w[:n0], tags=tags[:n0], padded=True)
        assert_same(s.wire(), c.encode(cp[:n0], tags=tags[:n0], padded=True).wire())
        assert_same(c.decode(s)[0], ref[:n0])
        if n0 % 128:
            r = n0 // 128
            at = int(s.directory[r])
            source = s.data[at : at + 4]
            assert_same(source[:3], np.array([0, 0, 16], dtype=np.uint8))
            assert_same(int.from_bytes(s.data[at + 292 : at + 294], "little"), 1365)
    s = c.encode(cp[1:128], padded=True)
    at = 292
    for idx, bad in ((0, 1), (2, 17), (3, 0), (at + 1, 255), (at + 3, 192), (at + 4, 255)):
        d = s.data.copy()
        d[idx] = bad
        bad_stream = ScalePlaneStream(s.rows, s.padded, s.directory, d)
        must_reject(lambda: c.decode(bad_stream))
    must_reject(lambda: c.single(bytes(76) + bytes([192]), 33920, 3, 0, 0))
    must_reject(lambda: c.single(bytes([1]), 0, 0, 1365, 1))
    must_reject(lambda: c.single(bytes(19), 1, 3, 1365, 19))
    return {
        "rank_domain_rows": n,
        "bf16_rows": len(w),
        "direct_escape_padding_and_adaptation_combinations": 16,
        "sealed_scale_widths_exercised": scale_widths,
        "fixed_sharp_witness_escapes": escape_counts,
        "causal_prefixes": 13,
        "malformed_checks": 9,
        "seed": 503921,
    }


def side_headers(file, n, start, length):
    a, b = start, start + length
    pt = line(2 * n)
    codes = np.frombuffer(file.take(2 * a, 2 * length), dtype="<u2")
    tags = symbols(file.take(pt + a // 4, (b + 3) // 4 - a // 4), 2, (2 * a) % 8, length).astype(np.uint8)
    return codes, tags


def physical(c, s, expected, codes, tags, weights, correct, tmp, count):
    n = s.rows
    rng = Random(316128)
    layout = c.layout(s)
    path = tmp / "plane.bin"
    path.write_bytes(s.wire())
    side = tmp / "sidecar.bin"
    packed_tags = np.packbits((tags[:, None] >> np.arange(2)) & 1, bitorder="little").tobytes()
    side.write_bytes(
        codes.astype("<u2").tobytes()
        + bytes(line(2 * n) - 2 * n)
        + packed_tags
        + bytes(line(len(packed_tags)) - len(packed_tags))
    )
    f, side_file = PositionedReads(path), PositionedReads(side)
    reader = PlaneFile(f, n, c)
    report = {"stored_wire_bytes": path.stat().st_size, "stored_sidecar_padded_bytes": side.stat().st_size}

    def check_h(item, result):
        a, l = item
        assert_same(result[0], codes[a : a + l])
        assert_same(result[1], tags[a : a + l])

    try:
        sets = {
            "full": [(0, n)] * count,
            "random_single": [(rng.randrange(n), 1) for _ in range(128)],
            "random_sealed_record": [(128 * rng.randrange(n // 128), 128) for _ in range(24)],
            "cross_record_two": [(128 * rng.randrange(1, n // 128) - 1, 2) for _ in range(64)],
            "cross_record_128": [(128 * rng.randrange(1, n // 128) - 1, 128) for _ in range(24)],
            "open_or_final_record": [(128 * ((n - 1) // 128), (n - 1) % 128 + 1)] * count,
        }
        report["synopsis"] = {
            m: {
                "integrated": trials(f, lambda x: reader.headers(*x), items, check_h),
                "separate": trials(side_file, lambda x: side_headers(side_file, n, *x), items, check_h),
            }
            for m, items in sets.items()
        }
        full = report["synopsis"]["full"]["integrated"]
        if (
            full["mean_pread_bytes"] != layout.directory + layout.header.sum()
            or full["mean_cold_128B_line_bytes"] != layout.directory_lines + layout.header_lines.sum()
        ):
            raise ArithmeticError(
                "header-only positioned reads disagree with independent record line and field sizing"
            )
        f.begin()
        retained = reader.headers()
        assert_same(retained[0], codes)
        assert_same(retained[1], tags)
        report["value_single_cold"] = trials(
            f,
            reader.single,
            [a for a, l in sets["random_single"]],
            lambda i, r: (assert_same(r[0], expected[i]), assert_same(r[1], tags[i])),
        )
        stages = {}
        for exact, name in ((True, "logical_body"), (False, "to_record_end")):
            result = trials(
                f,
                lambda _: reader.weighted_bodies(retained, weights, exact=exact),
                range(count),
                lambda _, r: assert_same(r, correct),
            )
            want = int(layout.body.sum()) if exact else int((layout.padded - layout.reserved_header).sum())
            if (
                result["mean_pread_bytes"] != want
                or result["mean_cold_128B_line_bytes"] != layout.body_lines.sum()
            ):
                raise ArithmeticError("retained-synopsis body read disagrees with exact byte/line count")
            stages[name] = result
        report["full_six_head_stage_after_retaining_synopsis"] = stages
        choices = [rng.randrange(n // 128) for _ in range(24)]
        for exact, name in ((True, "exact"), (False, "to_record_end")):

            def read_record(i):
                a = 128 * i
                b = min(n, a + 128)
                raw = reader.body(retained[2][i], b - a, exact=exact)
                return c.decode_body(raw, codes[a:b], tags[a:b])

            report["random_retained_record_" + name] = trials(
                f, read_record, choices, lambda i, res: assert_same(res, expected[128 * i : 128 * (i + 1)])
            )
    finally:
        f.close()
        side_file.close()
    return report


def benchmark(k, c, spec, args, tmp):
    words, _, all_weights, workload = stream(spec, args)
    weights = all_weights[:-1]
    n = len(words)
    canonical = k.pack(words)
    values = k.decode(canonical)
    sizes = np.ascontiguousarray(canonical[:, :2]).view("<u2").ravel()
    residual = distance_upper(f64(words), values)
    cal = json.loads((args.artifacts / "kv_decoder_guarded_e8_calibration_16k.json").read_bytes())
    levels = np.array(cal["levels"]) / cal["denominator"]
    tags = classes_for(residual, sizes, levels)
    packed = c.compact.encode(canonical, tags=tags, padded=False, cap=88, flags=7)
    s = c.transcode(packed, padded=True)
    stored = ScalePlaneStream.from_wire(s.wire(), n, True)
    expected = k.weighted("lattice", canonical, weights)
    got, t = c.decode(stored)
    assert_same(got, values)
    assert_same(t, tags)
    assert_same(c.weighted(stored, weights), expected)
    codes, levels_actual = c.headers(stored)
    assert_same(codes, sizes)
    assert_same(levels_actual, tags)
    if np.any(residual > lattice_radius(codes, levels_actual, levels)):
        raise ArithmeticError("directed tag invalid")
    out = {field: spec[field] for field in ("cohort", "prompt", "layer", "group", "source_layer_sha256")}
    out.update(
        rows=n,
        workload=workload,
        layout="adaptive88",
        radius_class_counts=np.bincount(tags, minlength=4).tolist(),
        wire_sha256=digest(s.wire()),
        weighted_sha256=digest(expected.astype("<f8").tobytes()),
        timing={
            label: repeats(fn, args.repeats)
            for label, fn in (
                ("packed_to_compact", lambda: c.compact.encode(canonical, tags=tags, flags=7)),
                ("compact_to_plane", lambda: c.transcode(packed, padded=True)),
                ("append_bf16", lambda: c.encode(words, tags=tags, padded=True)),
                ("synopsis_only", lambda: c.headers(stored)),
                ("decode_plane", lambda: c.decode(stored)),
                ("weighted_plane", lambda: c.weighted(stored, weights)),
                ("weighted_compact", lambda: c.compact.weighted(packed, weights)),
                ("weighted_canonical", lambda: k.weighted("lattice", canonical, weights)),
                ("weighted_dense_bf16", lambda: k.weighted("bf16", words, weights)),
            )
        },
        physical=physical(c, stored, values, codes, tags, weights, expected, tmp, args.repeats),
    )
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for f in ("original", "follow_up", "library", "output"):
        p.add_argument(f, type=Path)
    p.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    p.add_argument("--repeats", type=int, default=5)
    args = p.parse_args()
    threads = {k: os.getenv(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}
    if args.repeats < 1 or set(threads.values()) != {"1"}:
        p.error("use single-threaded BLAS and positive repetitions")
    k = NativeLatticeCodec(args.library)
    c = ScalePlaneCodec(args.library)
    result = {"threads": threads, "compiler": k.compiler, "gmp": k.gmp, "repeats": args.repeats, "streams": []}
    with TemporaryDirectory() as temp:
        tmp = Path(temp)
        result["audit"] = audit(k, c, args.artifacts, tmp)
        for spec in sample_specs(args.artifacts):
            if spec["source"] == "finite":
                result["streams"].append(benchmark(k, c, spec, args, tmp))
                print(f"Verified {spec['cohort']} {spec['prompt']}", flush=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
