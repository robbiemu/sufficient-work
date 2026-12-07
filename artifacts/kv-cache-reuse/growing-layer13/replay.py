"""Replay every reached append and query with matched serialized-form bills."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter_ns

for variable in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
PACKET = HERE.parent
REPO = HERE.parents[2]
PLAN_PATH = HERE / "plan.json"
PLAN = json.loads(PLAN_PATH.read_bytes())

loader = importlib.util.spec_from_file_location("prior_reader", PACKET / "layer13-holdout/replay.py")
prior = importlib.util.module_from_spec(loader)
loader.loader.exec_module(prior)

TILE = 128
ROW = 256
HEADS = 6
MODES = ("static", "shared", "complete")
ETA = {"static": 0.02, "shared": 0.02, "complete": 0.045}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def setup(work):
    prior.setup(work)


def receipt_output(out, bound, target, rms):
    error = np.linalg.norm(out - target, axis=1)
    observed = np.divide(error, rms, out=np.full_like(error, np.inf), where=rms > 0)
    observed[(error == 0) & (rms == 0)] = 0.0
    assert np.all(np.isfinite(bound) & (observed <= bound) & (bound <= 0.05))
    return dict(bound=np.asarray(bound).tolist(), observed=observed.tolist(), output_sha256=digest(out.astype("<f8").tobytes()))


def fields_size(pool):
    if pool == 0:
        return 0
    from cert_projection import align

    tiles = pool // TILE
    return align(tiles * 256) + 2 * align(tiles * 4) + align(pool * 4) + 128


def fields_written(before, after):
    if before == 0:
        return fields_size(after)
    from cert_projection import align

    first, last = before // TILE, after // TILE
    # Rewriting a line whose previous end was padded also touches that line.
    scalar_lines = align(4 * last) - (4 * first // 128) * 128
    return (last - first) * 256 + (after - before) * 4 + 2 * scalar_lines + 128


def snapshot_size(pool):
    if pool == 0:
        return 0
    from compact_projection import concrete_sizes

    direction, array, mask = concrete_sizes(pool)
    return direction + array // HEADS + mask


def old_projection(snapshot, kints, pool):
    from compact_projection import feature
    from shared_projection import old_features, reduce_features

    covered = snapshot["point"].shape[1]
    total = pool // TILE
    saved_k = tuple(value[:covered] for value in kints)
    grouped = reduce_features(feature(snapshot["q"], saved_k), 1)
    bank = old_features(snapshot, grouped)
    extra = total - covered
    if extra:
        bank["code"] = np.pad(bank["code"], ((0, 0), (0, extra), (0, 0)))
        bank["point"] = np.pad(bank["point"], ((0, 0), (0, extra), (0, 0)))
        bank["gamma"] = np.pad(bank["gamma"], ((0, 0), (0, extra)))
    return bank, covered * TILE


def sparse_call(q, keys, values, fields, cap, pool, key_size, bits, kints, snapshot, publish, target, rms):
    import coded_projection as cp
    import compact_projection as compact
    from shared_projection import reduce_features

    engine = cp.engine
    align = engine.align
    bank, previous_pool = old_projection(snapshot, kints, pool) if snapshot is not None else (None, 0)
    new_feature = reduce_features(compact.feature(q, kints), 1) if publish else None
    captured = []
    old_hashes = engine.hashes

    def capture_hash(data):
        if data.shape == (HEADS, TILE) and data.dtype.kind == "f":
            captured.append(data.copy())
        return old_hashes(data)

    def capture_feature(query, unused, mask, paid, center):
        return compact.capture(new_feature, query, mask, paid, center, "shared")

    engine.hashes = capture_hash
    try:
        row, new = engine.execute(q, keys, values, pool, fields, cap, [] if bank is None else [bank],
                                  publish, capture_feature if publish else None)
    finally:
        engine.hashes = old_hashes
    output, = captured
    bound = engine.ci.up(engine.ci.up(engine.ci.up(1.0 + 0.02) * np.asarray(row["bound"])) + 0.02)
    checked = receipt_output(output, bound, target, rms)
    assert checked["output_sha256"] == row["output_sha"]
    tiles = pool // TILE
    fallback = bool(row["fallback"])
    mask = np.ones(pool, dtype=bool) if fallback else row["mask"].ravel()
    value_bytes = cp.bytes_for_mask(bits, mask) + ROW * (len(keys) - pool)
    exponent_bytes = align(2 * HEADS * tiles)
    spool_directory = align(8 * (tiles + 1))
    if fallback:
        # Charge an entire unsuccessful selective pass (at the uncompressed allowance)
        # and a complete coded-value reread with the possible exact-score retry.
        spool_write = spool_read = tiles * align(2 * HEADS * TILE)
    else:
        sizes = row["compressed_spool"]
        spool_write = int(sizes.sum())
        spool_read = int(sizes[mask.reshape(tiles, TILE).any(1)].sum())

    bill = dict(
        key_read=key_size, value_read=value_bytes, static_read=fields_size(pool),
        spool_write=spool_write, spool_read=spool_read, spool_directory=2 * spool_directory,
        histogram=2 * align(HEADS * 257 * 8), tile_priority=2 * align(2 * tiles),
        exponents=2 * exponent_bytes, spectral_reread=align(4 * tiles), center_reread=align(256 * tiles),
        snapshot_read=snapshot_size(previous_pool),
        snapshot_write=snapshot_size(pool) if publish and new is not None else 0,
        feature_staging=2 * align(pool) if publish else 0,
        fallback_read=(3 * (key_size + value_bytes)) if fallback else 0,
    )
    assert not publish or new is not None or fallback
    cold_spool = spool_write + spool_directory + exponent_bytes + align(2 * tiles) + align(HEADS * 257 * 8)
    checked.update(
        bill=bill, fallback=fallback, reason=row.get("fallback_reason"), kept=row["kept"], cut=row["cut"],
        mask_sha256=row["mask_sha"], snapshot_rows=previous_pool, snapshot_published=new is not None,
        unread_value_mass=row["unread_probability"],
        scratch_bytes=cold_spool + (align(pool) if publish else 0),
    )
    return checked, new if new is not None else snapshot


def replay_group(group, prompt, qq, kw, vw, limit):
    import check_mass_formats as fmt
    import coded_projection as cp
    import coded_value_stream as wire
    import compact_projection as compact
    from growing_wire import Values, seal_ledger

    engine = cp.engine
    engine.RESIDUAL_BITS, engine.TAIL_PRIORITY, engine.COMPRESS_SPOOL = 16, True, True
    engine.TARGET = engine.ci.down(engine.ci.down(0.05 - 0.02) / engine.ci.up(1.0 + 0.02))
    positions = prompt["query_positions"]
    if limit is not None:
        positions = positions[:limit]
    if not positions:
        return []
    queries = engine.decode(qq[:, group * HEADS:(group + 1) * HEADS])
    keys, values = engine.decode(kw[:, group]), engine.decode(vw[:, group])
    original_energy = np.einsum("ij,ij->i", values, values)
    decoded = values.copy()
    kstore = fmt.DeflateCache()
    stores = {name: Values(ETA[name]) for name in ("static", "complete")}
    width = np.empty(len(values), dtype="u1")
    fields, cap, snapshot = None, 0.0, None
    pool = 0
    records = []

    for offset, position in enumerate(positions):
        n = position + 1
        end = max(0, (n - 64) // TILE * TILE)
        grow = end != pool
        cold = offset == 0
        writer_timing = {}
        writer_bills = {"static": {}, "complete": {}}
        if grow:
            assert cold or end - pool == TILE
            start = perf_counter_ns()
            key_before = len(kstore.stream)
            kstore.append(kw[pool:end, group])
            kdir = fmt.DeflateReader(kstore)
            writer_timing["key_ns"] = perf_counter_ns() - start
            for i in range(pool, end, TILE):
                t = i // TILE
                hi, sizes = kdir.peek(t)
                actual = kdir.reveal(t, hi, sizes, fmt.packed.REGIONS)
                assert np.array_equal(actual, kw[i:i + TILE, group])
                del hi, sizes, actual
            key_bytes, key_directory = kdir.exact_bytes, kdir.fixed
            del kdir
            for mode, tape in stores.items():
                start = perf_counter_ns()
                value_before = len(tape.stream)
                new_values, tags = tape.append(vw[pool:end, group])
                if mode == "static":
                    decoded[pool:end] = new_values
                    width[pool:end] = tags
                    new_fields, new_cap = engine.seal(new_values)
                    assert new_fields is not None
                    fields = new_fields if fields is None else tuple(
                        np.concatenate((old, new)) for old, new in zip(fields, new_fields)
                    )
                    cap = max(cap, new_cap)
                writer_timing[f"{mode}_ns"] = perf_counter_ns() - start
                writer_bills[mode] = seal_ledger(
                    pool, end, key_before, len(kstore.stream), key_directory, value_before, len(tape.stream),
                    len(tape.directory()), fields_written(pool, end) if mode == "static" else 0, n,
                )
            kints = compact.integer_tiles(keys[:end].reshape(-1, TILE, TILE), (1, 2))
            pool = end
        assert 64 <= n - pool <= 191
        q = queries[offset]
        raw_weight = q @ keys[:n].T / np.sqrt(TILE)
        raw_weight = np.exp(raw_weight - raw_weight.max(axis=1, keepdims=True))
        raw_weight /= raw_weight.sum(axis=1, keepdims=True)
        target, rms = raw_weight @ values[:n], np.sqrt(raw_weight @ original_energy[:n])
        per_call_key = key_bytes + ROW * (n - pool)
        arms, timing = {}, {}
        for mode in ("static", "shared"):
            start = perf_counter_ns()
            publish = mode == "shared" and (cold or grow)
            previous_snapshot_bytes = 0
            if mode == "shared" and snapshot is not None:
                previous_snapshot_bytes = snapshot_size(snapshot["point"].shape[1] * TILE)
            arm, following = sparse_call(
                q, keys[:n], decoded[:n], fields, cap, pool, per_call_key, width[:pool], kints,
                snapshot if mode == "shared" else None, publish, target, rms,
            )
            timing[f"{mode}_ns"] = perf_counter_ns() - start
            if mode == "shared":
                snapshot = following
            arm["bill"].update(writer_bills["static"])
            arm["persistent_bytes"] = key_bytes + stores["static"].size + fields_size(pool) + 2 * ROW * (n - pool)
            if mode == "shared" and snapshot is not None:
                arm["persistent_bytes"] += snapshot_size(snapshot["point"].shape[1] * TILE)
            if arm["snapshot_published"]:
                arm["scratch_bytes"] += previous_snapshot_bytes
            arms[mode] = arm

        full_store = stores["complete"].reader(kstore, kw[pool:n, group], vw[pool:n, group])
        start = perf_counter_ns()
        output, bound, retry, extra = wire.decision(q, full_store, n, ETA["complete"])
        timing["complete_ns"] = perf_counter_ns() - start
        kpaid, vpaid = full_store.traffic()
        del full_store
        assert kpaid == per_call_key + extra[0] or retry
        assert vpaid == stores["complete"].size + (n - pool) * ROW + extra[1] or retry
        complete = receipt_output(output, bound, target, rms)
        complete.update(
            bill={"key_read": kpaid - extra[0], "value_read": vpaid - extra[1],
                  "fallback_read": sum(extra), **writer_bills["complete"]},
            fallback=bool(retry), reason="directed score-shift retry" if retry else None,
            persistent_bytes=key_bytes + stores["complete"].size + 2 * ROW * (n - pool),
            scratch_bytes=0,
        )
        arms["complete"] = complete
        for mode, arm in arms.items():
            if not cold:
                arm["bill"]["append_raw_pair_write"] = 2 * ROW
            arm["bytes"] = sum(arm["bill"].values())
        records.append(dict(
            group=group, offset=offset, rows=n, sealed=pool, phase="cold" if cold else "seal" if grow else "warm",
            arms=arms, timing_ns=timing, writer_timing_ns=writer_timing,
        ))
    return records


def run_case(args):
    captures, prompt, limit, output, source_hashes, manifest_hash = args
    from replay_join import read_operands

    path = output / (prompt["id"] + ".json.gz")
    if path.is_file():
        done = json.loads(gzip.decompress(path.read_bytes()))
        assert done["manifest_sha256"] == manifest_hash and done["source_sha256"] == source_hashes
        assert done["limit"] == limit and done["prompt"] == prompt["id"]
        return prompt["id"], len(done["rows"]), "cached"
    name = "layer_13.npz"
    q, k, v = read_operands(captures, prompt, name, prompt["layer_file_sha256"][name])
    rows = [entry for group in range(2) for entry in replay_group(group, prompt, q, k, v, limit)]
    payload = dict(
        prompt=prompt["id"], workload=prompt["workload"], context=prompt["nominal_context"],
        manifest_sha256=manifest_hash, source_sha256=source_hashes, limit=limit,
        rows=rows, process_peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    temporary = path.with_suffix(".tmp")
    temporary.write_bytes(gzip.compress((json.dumps(payload, separators=(",", ":"), allow_nan=False) + "\n").encode(), mtime=0))
    temporary.replace(path)
    return prompt["id"], len(rows), "replayed"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--case", action="append")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--development", action="store_true")
    args = parser.parse_args()
    captures, manifest, output = (path.resolve() for path in (args.captures, args.manifest, args.output))
    mf = json.loads(manifest.read_bytes())
    if not args.development:
        assert mf["plan_sha256"] == prior.digest(PLAN_PATH)
        assert mf["primary_offsets"] == list(range(PLAN["greedy_steps"]))
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as location:
        work = Path(location)
        hybrid = work / "hybrid_engine.py"
        subprocess.run(["patch", "-s", "-o", str(hybrid), str(PACKET / "projection/cert_projection.py"),
                        str(PACKET / "hybrid-options.patch")], check=True)
        with gzip.open(PACKET / "coded-projection-deflate.json.gz") as stream:
            baseline = json.load(stream)
        assert prior.digest(hybrid) == baseline["engine_sha256"]
        sources = (
            PLAN_PATH, Path(__file__), HERE / "growing_wire.py", HERE / "capture_panel.py",
            PACKET / "projection/cert_projection.py", PACKET / "hybrid-options.patch",
            PACKET / "projection/coded_value_stream.py", PACKET / "coded_projection.py",
        )
        digests = {str(path.relative_to(REPO)): prior.digest(path) for path in sources}
        digests["rebuilt hybrid"] = prior.digest(hybrid)
        inputs = [
            (captures, row, args.limit, output, digests, prior.digest(manifest))
            for row in mf["prompts"] if args.case is None or row["id"] in args.case
        ]
        assert inputs
        with ProcessPoolExecutor(max_workers=args.jobs, initializer=setup, initargs=(work,)) as workers:
            pending = [workers.submit(run_case, case) for case in inputs]
            for finished in as_completed(pending):
                print(*finished.result(), flush=True)


if __name__ == "__main__":
    main()
