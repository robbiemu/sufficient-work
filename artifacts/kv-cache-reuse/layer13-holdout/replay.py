"""Replay the frozen policy with independent cold-byte and original-BF16 output checks."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch
import zlib

for name in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
PACKET = HERE.parent
REPO = PACKET.parents[1]
ART = REPO / "artifacts"
PLAN = json.loads((HERE / "plan.json").read_bytes())


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def dump(path, obj):
    payload = (json.dumps(obj, separators=(",", ":"), allow_nan=False) + "\n").encode()
    path.write_bytes(gzip.compress(payload, mtime=0))


def setup(work):
    # An archived dependency resolves its exponent dictionary against the working directory.
    os.chdir(REPO)
    sys.path[:0] = [str(x) for x in (work, PACKET, PACKET / "projection", PACKET / "layout",
                    PACKET / "temporal", ART / "kv-bridge", ART / "kv-key-discovery",
                    ART / "kv-lazy-tree", ART / "kv-summary-sprint", REPO / "scripts")]


def raw_errors(q, key, raw, output):
    w = q @ key.T / np.sqrt(128.)
    w = np.exp(w - w.max(axis=1, keepdims=True))
    w /= w.sum(axis=1, keepdims=True)
    dense = w @ raw
    rms = np.sqrt(w @ np.einsum("nd,nd->n", raw, raw))
    return np.linalg.norm(dense - output, axis=1) / rms


def wire_data(kw, vw, pool):
    """Verify physical K and tagged V records. Extract the 2% widths from the serialized header."""
    import coded_value_stream as wire
    import greedy_baselines as b

    k = b.li.decode(kw)
    v = b.li.decode(vw)
    full = wire.WireCache(kw, vw, pool)
    with patch.object(b, "CODE_BUDGET", PLAN["candidate"]["budget"]):
        sparse = wire.WireCache(kw, vw, pool)
    full.begin()
    sparse.begin()
    full_bits, full_values = b.encode(v[:pool], b.CODE_BUDGET)
    sparse_bits, sparse_values = b.encode(v[:pool], PLAN["candidate"]["budget"])
    tiles = []
    for start in range(0, pool, 128):
        end = start + 128
        assert np.array_equal(full.key(start, end), k[start:end])
        assert np.array_equal(full.value(start, end), full_values[start:end])
        assert np.array_equal(sparse.value(start, end), sparse_values[start:end])
        address = int(sparse.offsets[start // 128])
        tags = np.frombuffer(sparse.values, "u1", count=32, offset=address)
        unrolled = ((tags[:, None] >> np.arange(0, 8, 2, dtype="u1")) & 3).ravel()
        tiles.append(np.array(wire.WIDTHS)[unrolled])
    header_bits = np.concatenate(tiles)
    assert np.array_equal(header_bits, sparse_bits)
    for cache, bits in ((full, full_bits), (sparse, sparse_bits)):
        assert len(cache.values) + len(cache.directory) == b.coded_bytes(bits)
    return dict(full=full, value=v, bits=header_bits, key=k, sparse_decoded=sparse_values,
                full_sealed_v=len(full.values) + len(full.directory),
                sparse_sealed_v=len(sparse.values) + len(sparse.directory))


def replay_case(inputs):
    import audit_deflate as verify
    import check_mass_formats as fmt
    import coded_projection as cp
    import coded_value_stream as wire
    from replay_join import read_operands

    captures, manifest_path, prompt, work = inputs
    positions = prompt["query_positions"]
    if not positions:
        return dict(prompt=prompt["id"], layouts=[], rows=[], static=[], missing_all=True)
    kname = "layer_13.npz"
    qq, kk, vv = read_operands(captures, prompt, kname, prompt["layer_file_sha256"][kname])
    pool = (positions[0] + 1 - 64) // 128 * 128
    offsets = [off for off in PLAN["offsets"] if off < len(positions)]
    layouts, groups, expected = [], [], []
    for g in range(2):
        layout = fmt.verified_layouts(kk[:pool, g])
        layouts.append(dict(prompt=prompt["id"], layer=13, group=g, pool=pool, layouts=layout))
        groups.append(wire_data(kk[:, g], vv[:, g], pool))
        for off in offsets:
            for mode in (("static", "shared") if off else ("shared",)):
                expected.append((g, off, mode))
    fmt_path = work / (prompt["id"] + "-formats.gz")
    dump(fmt_path, {"layouts": layouts})
    opts = argparse.Namespace(manifest=manifest_path, captures=captures, formats=fmt_path,
                              prompt=[prompt["id"]], layer=[13], offset=PLAN["offsets"][1:],
                              budget=[.02], residual_bits=16, tail_priority=True,
                              compress_spool=True, residual_margin=.006)
    engine = cp.engine
    old_execute, old_hashes, old_plan = engine.execute, engine.hashes, engine.opening_plan
    flags, observed, measured = {}, {}, []

    def keep_output(a):
        if a.shape == (6, 128) and a.dtype.kind == "f":
            observed["output"] = a.copy()
        return old_hashes(a)

    def opening(code, units, caps, scale, tail, fixed):
        result = old_plan(code, units, caps, scale, tail, fixed)
        if flags["check"]:
            # Construct, decode and compare the actual compressed-or-verbatim record for each tile.
            observed["spool"] = np.asarray([verify.spool_size(tile) for tile in code.transpose(1, 0, 2)])
        return result

    def execute(q, k, v, sealed, static, cap, bank, write, *args, **kwargs):
        g, off, mode = expected[len(measured)]
        data = groups[g]
        n, t = len(k), pool // 128
        assert n == positions[off] + 1 and sealed == pool
        assert np.array_equal(q, engine.decode(qq[off, 6 * g:6 * g + 6]))
        assert np.array_equal(k, data["key"][:n])
        assert np.array_equal(v[:pool], data["sparse_decoded"]) and np.array_equal(v[pool:], data["value"][pool:n])
        assert write == (off == 0) and (mode != "static" or not bank)
        observed.clear()
        flags["check"] = mode == "shared"
        r, snapshot = old_execute(q, k, v, sealed, static, cap, bank, write, *args, **kwargs)
        if mode == "static":
            measured.append(None)
            return r, snapshot
        upper = engine.ci.up(engine.ci.up(engine.ci.up(1. + .02) * np.array(r["bound"])) + .02)
        errors = raw_errors(q, k, data["value"][:n], observed["output"])
        assert np.all(np.isfinite(errors) & (errors <= upper) & (upper <= .05))
        control_out, control_up, retry, extra = wire.decision(q, data["full"], n, .045)
        control_errors = raw_errors(q, k, data["value"][:n], control_out)
        assert np.all(np.isfinite(control_errors) & (control_errors <= control_up) & (control_up <= .05))
        key_bytes, value_bytes = data["full"].traffic()
        details = dict(history=prompt["id"], group=g, offset=off, n=n, pool=pool,
                       shared_bound=upper.tolist(), shared_observed=errors.tolist(),
                       full_bound=control_up.tolist(), full_observed=control_errors.tolist(),
                       retry=bool(retry), retry_extra=list(extra), full_key_read=key_bytes,
                       full_value_read=value_bytes, full_sealed_v=data["full_sealed_v"],
                       sparse_sealed_v=data["sparse_sealed_v"], fallback=bool(r["fallback"]),
                       fallback_reason=r.get("fallback_reason"), missing_snapshot=(snapshot is None if write else not bank),
                       kept=r["kept"], mask_sha256=r["mask_sha"], output_sha256=r["output_sha"])
        if not r["fallback"]:
            mask = r["mask"].reshape(t, 128)
            saved = observed["spool"]
            assert np.array_equal(saved, r["compressed_spool"])
            align = verify.align
            archive = 6 * align(256) + align(t*128) + align(t*8) + align(t*4) + align(pool//8)
            # Nonoverlapping charges. The scratch terms are the two-pass tail-priority schedule.
            bill = dict(key=layouts[g]["layouts"]["deflate"]["packed"] + 256*(n-pool),
                sparse_value=verify.lines(data["bits"], mask) + 256*(n-pool),
                static=align(t*256) + 2*align(t*4) + align(pool*4) + 128,
                spool_write=int(saved.sum()), spool_read=int(saved[mask.any(1)].sum()),
                spool_directories=2*align(8*(t+1)), cutoff_histogram=2*align(6*257*8),
                tile_priorities=2*align(2*t), exponents=2*align(2*6*t),
                spectral_reread=align(4*t), center_reread=align(256*t),
                snapshot_read=archive if bank else 0, snapshot_write=archive if write else 0,
                feature_staging=2*align(pool) if write else 0)
            details.update(bill=bill, cutoff=r["cut"], correction_tiles=int(mask.any(1).sum()))
        measured.append(details)
        return r, snapshot

    with patch.object(engine, "execute", execute), patch.object(engine, "hashes", keep_output), patch.object(engine, "opening_plan", opening):
        archived = cp.run(opts)
    assert len(archived) == len(expected) == len(measured)
    rows, static_rows = [], []
    for legacy, check, (g, off, mode) in zip(archived, measured, expected):
        assert (legacy["group"], legacy["offset"], legacy["mode"]) == (g, off, mode)
        if mode == "static":
            static_rows.append(dict(group=g, offset=off, total=legacy["total"], fallback=legacy["fallback"]))
            continue
        check.update(workload=prompt["workload"], context=prompt["nominal_context"],
                     candidate=legacy["total"], full_coded=legacy["full_coded"])
        assert legacy["full_pressure"] == max(check["shared_bound"])
        if not check["retry"]:
            assert legacy["packed_key"] == check["full_key_read"]
            assert legacy["full_coded"] == check["full_key_read"] + check["full_value_read"]
        if not check["fallback"]:
            bill = check["bill"]
            assert legacy["total"] == sum(bill.values()) and legacy["coded_value"] == bill["sparse_value"]
            assert legacy["old_traffic"] == bill["snapshot_read"] + bill["snapshot_write"] + bill["feature_staging"]
        rows.append(check)
    print(f'{prompt["id"]} verified {len(rows)} primary calls', flush=True)
    return dict(prompt=prompt["id"], layouts=layouts, rows=rows, static=static_rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    captures, manifest_path, out = (p.resolve() for p in (args.captures, args.manifest, args.output))
    manifest = json.loads(manifest_path.read_bytes())
    assert manifest["plan_sha256"] == digest(HERE / "plan.json") and manifest["layers"] == [13]
    assert manifest["primary_offsets"] == PLAN["offsets"]
    assert args.jobs > 0
    with TemporaryDirectory() as name:
        work = Path(name)
        hybrid = work / "hybrid_engine.py"
        subprocess.run(["patch", "-s", "-o", str(hybrid), str(PACKET / "projection/cert_projection.py"),
                        str(PACKET / "hybrid-options.patch")], check=True)
        import gzip as gz
        with gz.open(PACKET / "coded-projection-deflate.json.gz") as f:
            archived = json.load(f)
        assert digest(PACKET / "coded_projection.py") == archived["source_sha256"]
        assert digest(hybrid) == archived["engine_sha256"]
        setup(work)
        from check_mass_formats import codec_tests
        codec_tests()
        inputs = [(captures, manifest_path, p, work) for p in manifest["prompts"]]
        if args.jobs == 1:
            cases = list(map(replay_case, inputs))
        else:
            with ProcessPoolExecutor(max_workers=args.jobs, initializer=setup, initargs=(work,)) as workers:
                cases = list(workers.map(replay_case, inputs))
        sources = [HERE / "replay.py", HERE / "plan.json", PACKET / "coded_projection.py",
                   PACKET / "greedy_baselines.py", PACKET / "projection/audit_deflate.py",
                   PACKET / "projection/coded_value_stream.py", PACKET / "projection/shared_projection.py",
                   PACKET / "projection/compact_projection.py", ART / "kv-key-discovery/check_mass_formats.py"]
        dump(out, dict(plan_sha256=digest(HERE / "plan.json"), manifest_sha256=digest(manifest_path),
                       engine_sha256=digest(hybrid), hashes={str(p.relative_to(REPO)): digest(p) for p in sources},
                       python=platform.python_version(), numpy=np.__version__, zlib=zlib.ZLIB_RUNTIME_VERSION, cases=cases))


if __name__ == "__main__":
    main()
