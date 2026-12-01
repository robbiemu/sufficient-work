"""Compare interleaved and colocated arena file calls, staged CPU kernels and an actual append writer."""

import argparse
import json
import os
from pathlib import Path
from random import Random
from statistics import median
from tempfile import TemporaryDirectory

import numpy as np
from benchmark_kv_lattice_native import f64, sample_specs, stream, timed
from benchmark_kv_lattice_residue import PositionedReads, repeats
from benchmark_kv_lattice_scale_planes import assert_same, side_headers, trials
from kv_cert_intervals import distance_upper
from kv_guarded_e8_values import classes_for
from kv_lattice_arena_append import ArenaAppender
from kv_lattice_arenas_native import ArenaNative
from kv_lattice_native import NativeLatticeCodec
from kv_lattice_plane_arenas import ArenaFile, ArenaStream, prices, transpose
from kv_lattice_plane_pread import PlaneFile
from kv_lattice_residue import line
from kv_lattice_scale_planes import ScalePlaneCodec
from replay_kv_lattice_residue import digest


def append_trial(c, words, canonical, tags, scratch, marks):
    scratch.mkdir()
    app = ArenaAppender(scratch, c, words.dtype)
    snapshots = {}
    cpu = {"live": [], "seal": []}
    wall = {"live": [], "seal": []}
    n = len(words)
    try:
        for i in range(n):
            _, t = timed(lambda i=i: app.append(words[i], tags[i]))
            phase = app.phase
            cpu[phase].append(t["cpu_s"] * 1e6)
            wall[phase].append(t["wall_s"] * 1e6)
            if i + 1 in marks:
                frame = c.encode(canonical[: i + 1], padded=True, tags=tags[: i + 1])
                expected = transpose(frame, c.layout(frame), padded=True).wire()
                raw = app.wire()
                assert_same(raw, expected)
                snapshot = ArenaStream.from_wire(raw, i + 1, True)
                _, levels = snapshot.complete_headers(c)
                assert_same(levels, tags[: i + 1])
                if i + 1 in (1, 127, 128, 129, 255, 256, 257, 259, 3968, 3969, 4096, 4097):
                    snapshots[str(i + 1)] = {
                        "wire_bytes": len(raw),
                        "hdir": app.state["hdir"],
                        "bdir": app.state["bdir"],
                        "header_arena_allocated": app.state["headers"],
                        "body_arena_allocated": app.state["bodies"],
                        "active_rows": app.fill,
                        "cumulative_pwrite_bytes": sum(app.writes.values()),
                        "wire_sha256": digest(raw),
                    }
        return {
            "rows": n,
            "verified_prefixes": len(marks),
            "source_buffer_bytes": app.queue.nbytes,
            "selector_buffer_bytes": app.tags.nbytes,
            "pwrite_bytes": dict(app.writes),
            "pwrite_calls": dict(app.calls),
            "ftruncate_calls": dict(app.resize),
            "actual_written_bytes_by_phase": dict(app.by_phase),
            "snapshots": snapshots,
            "cpu_us": {k: {"median": median(v), "sum": sum(v), "max": max(v)} for k, v in cpu.items()},
            "wall_us": {k: {"median": median(v), "sum": sum(v), "max": max(v)} for k, v in wall.items()},
        }
    finally:
        app.close()


def sparse_audit(c, k, tmp):
    words = np.zeros((4097, 128), dtype=np.uint16)
    canonical = k.pack(words)
    rng = Random(492114)
    tags = np.array([rng.randrange(4) for _ in words], dtype=np.uint8)
    out = append_trial(
        c,
        words,
        canonical,
        tags,
        tmp / "zeros",
        {
            1,
            2,
            15,
            16,
            17,
            126,
            127,
            128,
            129,
            255,
            256,
            257,
            259,
            383,
            384,
            385,
            3967,
            3968,
            3969,
            3970,
            4095,
            4096,
            4097,
        },
    )
    if out["snapshots"]["3968"]["hdir"] != 128 or out["snapshots"]["3969"]["hdir"] != 256:
        raise ArithmeticError("directory crossing failed")
    # Force a rank escape and every radius class, including the last row of a sealed record.
    golden = json.loads(
        (
            Path(__file__).resolve().parents[1] / "artifacts/kv_decoder_lattice_residue_benchmark_16k.json"
        ).read_bytes()
    )["arithmetic_audit"]["sharp_fixed2_bound"]
    packed = np.tile(np.frombuffer(bytes.fromhex(golden["canonical_witness_hex"]), dtype=np.uint8), (259, 1))
    ss = c.encode(packed, padded=True, tags=tags[:259], cap=79)
    a = transpose(ss, c.layout(ss), padded=True)
    path = tmp / "escapes"
    path.write_bytes(a.wire())
    file = PositionedReads(path)
    af = ArenaFile(file, 259, c)
    file.begin()
    h, t, ranges = af.scan(retain=True)
    want = k.decode(packed)
    try:
        for r, b in enumerate(ranges):
            start = 128 * r
            stop = min(259, start + 128)
            assert_same(
                c.decode_body(af.body(b, stop - start, exact=True), h[start:stop], t[start:stop]), want[start:stop]
            )
        for i in (0, 126, 127, 128, 255, 256, 258):
            v, t0 = af.single(i)
            assert_same(v, want[i])
            assert_same(t0, tags[i])
    finally:
        file.close()
    return {"directory_crossing_live_append": out, "escaped_packet_rows": 259, "seed": 492114}


def physical(c, s, a, layout, values, scales, tags, weight, expected, tmp, count):
    n = s.rows
    bill = prices(a, layout.body)
    rng = Random(316128)
    raw = tmp / "interleaved"
    raw.write_bytes(s.wire())
    wire = tmp / "arenas"
    wire.write_bytes(a.wire())
    side = tmp / "sidecar"
    tb = np.packbits((tags[:, None] >> np.arange(2)) & 1, bitorder="little").tobytes()
    side.write_bytes(
        scales.astype("<u2").tobytes() + bytes(line(2 * n) - 2 * n) + tb + bytes(line(len(tb)) - len(tb))
    )
    af, orig, sep = map(PositionedReads, (wire, raw, side))
    arena = ArenaFile(af, n, c)
    plane = PlaneFile(orig, n, c)

    native = ArenaNative(c)

    def native_side(pair):
        start, length = pair
        raw = sep.take(2 * start, 2 * length)
        tp = line(2 * n) + start // 4
        packed = sep.take(tp, (start + length + 3) // 4 - start // 4)
        return native.sidecar(raw, packed, start % 4, length)

    def chk_h(pair, val):
        x, l = pair
        assert_same(val[0], scales[x : x + l])
        assert_same(val[1], tags[x : x + l])

    result = {}
    try:
        patterns = {
            "single": [(rng.randrange(n), 1) for _ in range(128)],
            "sealed": [(128 * rng.randrange(n // 128), 128) for _ in range(24)],
            "boundary_two": [(128 * rng.randrange(1, n // 128) - 1, 2) for _ in range(64)],
            "boundary_128": [(128 * rng.randrange(1, n // 128) - 1, 128) for _ in range(24)],
            "tail": [(128 * ((n - 1) // 128), (n - 1) % 128 + 1)] * count,
            "all": [(0, n)] * count,
        }
        result["headers"] = {}
        for req, items in patterns.items():
            result["headers"][req] = {
                key: trials(file, fn, items, chk_h)
                for key, file, fn in (
                    ("arena_fields", af, lambda z: arena.headers(*z)),
                    ("arena_contiguous", af, lambda z: arena.headers_coalesced(*z)),
                    ("interleaved", orig, lambda z: plane.headers(*z)),
                    ("separate_copy", sep, lambda z: side_headers(sep, n, *z)),
                    ("separate_copy_native", sep, native_side),
                )
            }
        header = result["headers"]["all"]["arena_fields"]
        assert_same(header["mean_pread_bytes"], bill["header_returned"])
        assert_same(header["mean_cold_128B_line_bytes"], bill["header_lines"])
        result["header_and_body_directory"] = trials(
            af, lambda _: arena.scan(retain=True), [(0, n)] * count, chk_h
        )
        assert_same(result["header_and_body_directory"]["mean_pread_bytes"], bill["retained_header_returned"])
        assert_same(
            result["header_and_body_directory"]["mean_cold_128B_line_bytes"], bill["retained_header_lines"]
        )
        af.begin()
        held = arena.scan(retain=True)
        orig.begin()
        prior = plane.headers()
        result["retained_weighted_pass"] = {}
        for exact, style in ((True, "exact"), (False, "end")):
            for kind, reader, file, h in (("arena", arena, af, held), ("interleaved", plane, orig, prior)):
                res = trials(
                    file,
                    lambda _, reader=reader, h=h, exact=exact: reader.weighted_bodies(h, weight, exact=exact),
                    range(count),
                    lambda _, v: assert_same(v, expected),
                )
                if kind == "arena":
                    assert_same(res["mean_pread_bytes"], bill["body_useful" if exact else "body_lines"])
                    assert_same(res["mean_cold_128B_line_bytes"], bill["body_lines"])
                result["retained_weighted_pass"][kind + "_" + style] = res
        result["cold_value_row"] = {
            key: trials(
                file,
                reader.single,
                [i for i, _ in patterns["single"]],
                lambda i, out: (assert_same(out[0], values[i]), assert_same(out[1], tags[i])),
            )
            for key, file, reader in (("arena", af, arena), ("interleaved", orig, plane))
        }
        selected = [rng.randrange(n // 128) for _ in range(24)]

        def row(r):
            lo = 128 * r
            return c.decode_body(
                arena.body(held[2][r], 128, exact=False), held[0][lo : lo + 128], held[1][lo : lo + 128]
            )

        result["retained_sealed_body"] = trials(
            af, row, selected, lambda i, out: assert_same(out, values[128 * i : 128 * (i + 1)])
        )
    finally:
        af.close()
        orig.close()
        sep.close()
    return result


def bench(c, k, spec, args, tmp):
    words, _, all_weights, workload = stream(spec, args)
    w = all_weights[:-1]
    n = len(words)
    x = k.pack(words)
    vals = k.decode(x)
    codes = np.ascontiguousarray(x[:, :2]).view("<u2").ravel()
    cal = json.loads((args.artifacts / "kv_decoder_guarded_e8_calibration_16k.json").read_bytes())
    tags = classes_for(distance_upper(f64(words), vals), codes, np.array(cal["levels"]) / cal["denominator"])
    s = c.encode(x, tags=tags, padded=True)
    v = c.layout(s)
    a = transpose(s, v, padded=True)
    stored = ArenaStream.from_wire(a.wire(), n, True)
    correct = k.weighted("lattice", x, w)
    retained = stored.complete_headers(c)
    assert_same(stored.weighted(c, w, retained), correct)
    controls = ArenaNative(c)
    assert_same(controls.weighted(stored, w, retained), correct)
    raw_scales = codes.astype("<u2", copy=False).tobytes()
    raw_tags = np.packbits((tags[:, None] >> np.arange(2)) & 1, bitorder="little").tobytes()
    s0, t0 = controls.sidecar(raw_scales, raw_tags, 0, n)
    assert_same(s0, codes)
    assert_same(t0, tags)
    out = {key: spec[key] for key in ("cohort", "prompt", "layer", "group", "source_layer_sha256")}
    return {
        **out,
        "workload": workload,
        "n": n,
        "arena_wire_sha256": digest(a.wire()),
        "weighted_sha256": digest(correct.astype("<f8").tobytes()),
        "bill": prices(a, v.body),
        "physical": physical(c, s, a, v, vals, codes, tags, w, correct, tmp, args.repeats),
        "cpu_controls": {
            key: repeats(fn, args.repeats)
            for key, fn in (
                ("interleaved_to_arenas", lambda: transpose(s, v, padded=True)),
                ("arena_native_synopsis", lambda: a.complete_headers(c)),
                ("dense_sidecar_native_synopsis", lambda: controls.sidecar(raw_scales, raw_tags, 0, n)),
                ("arena_native_retained_weighted", lambda: controls.weighted(stored, w, retained)),
                ("arena_per_record_weighted", lambda: a.weighted(c, w, retained)),
                ("interleaved_native_weighted", lambda: c.weighted(s, w)),
                ("dense_bf16_weighted", lambda: k.weighted("bf16", words, w)),
            )
        },
        "real_file_append": append_trial(
            c, words[:259], x[:259], tags[:259], tmp / (spec["cohort"] + spec["prompt"]), set(range(1, 260))
        ),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for f in ("original", "follow_up", "library", "output"):
        p.add_argument(f, type=Path)
    p.add_argument("--artifacts", type=Path, default=Path(__file__).resolve().parents[1] / "artifacts")
    p.add_argument("--repeats", type=int, default=5)
    args = p.parse_args()
    threads = {k: os.getenv(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}
    if args.repeats < 1 or set(threads.values()) != {"1"}:
        p.error("single-threaded BLAS and positive repeats required")
    c = ScalePlaneCodec(args.library)
    k = NativeLatticeCodec(args.library)
    result = {"repeats": args.repeats, "threads": threads, "compiler": k.compiler, "gmp": k.gmp, "streams": []}
    with TemporaryDirectory() as temp:
        tmp = Path(temp)
        result["audit"] = sparse_audit(c, k, tmp)
        for spec in sample_specs(args.artifacts):
            if spec["source"] == "finite":
                result["streams"].append(bench(c, k, spec, args, tmp))
                print(f"Verified arenas for {spec['cohort']} {spec['prompt']}", flush=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
