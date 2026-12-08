"""Run the unchanged paid regional policy with a regenerated packed-static arm."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

for variable in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"
import numpy as np

WORK = Path(__file__).resolve().parent
TILE, GROUPS, HEADS, DIM, ROW = 128, 2, 6, 128, 256
REGIONAL_FRACTION, OUTPUT_TOLERANCE, MASS_TOLERANCE = .125, .05, .025
COST_ON_KEY_SIDE = (
    "key_read", "synopsis_read", "router_order", "regional_aggregates",
    "regional_priority_and_mask", "nominal_mass_tape", "route_sort_tape", "streaming_accumulators", "static_read",
)


def file_hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def array_hash(values):
    return hashlib.sha256(values.tobytes()).hexdigest()


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    loaded = importlib.util.module_from_spec(spec)
    sys.modules[name] = loaded
    spec.loader.exec_module(loaded)
    return loaded


def prepare(repo):
    packet = repo / "artifacts/kv-cache-reuse"
    with gzip.open(packet / "coded-projection-deflate.json.gz") as stream:
        pinned = json.load(stream)
    hybrid = WORK / "hybrid_engine.py"
    if not hybrid.exists():
        subprocess.run(["patch", "-s", "-o", str(hybrid),
                        str(packet / "projection/cert_projection.py"),
                        str(packet / "hybrid-options.patch")], check=True)
    assert file_hash(hybrid) == pinned["engine_sha256"]
    paid_source = packet / "layer13-key-regions/budget-screen/no-value-margin/paid_regions.py"
    ref_source = packet / "layer13-key-regions/stream-extension/reference_regions.py"
    assert file_hash(WORK / "paid_regions.py") == file_hash(paid_source)
    assert file_hash(WORK / "reference_regions.py") == file_hash(ref_source)


def replay_case(job):
    repo, case, layer, route_groups, out = job
    path = out / f"{case['id']}-L{layer:02d}.json.gz"
    if path.is_file():
        print("Cached", case["id"], layer, flush=True)
        return
    print("Replaying", case["id"], layer, flush=True)
    packet = repo / "artifacts/kv-cache-reuse/growing-layer13"
    growing = load("cross_layer_growing_reader", packet / "replay.py")
    growing.setup(WORK)
    sys.path.insert(0, str(packet))
    import check_mass_formats as fmt
    import coded_projection as cp
    import hybrid_engine as e
    import paid_regions as paid
    from growing_wire import Values, seal_ledger

    assert cp.engine is e
    e.RESIDUAL_BITS, e.TAIL_PRIORITY, e.COMPRESS_SPOOL = 16, True, True
    e.TARGET = e.ci.down(e.ci.down(OUTPUT_TOLERANCE - .02) / e.ci.up(1. + .02))
    paid.REGION_BUDGET = .015
    paid.MASS_LIMIT = MASS_TOLERANCE
    name = f"layer_{layer:02d}.npz"
    raw_path = Path(case["capture_root"]) / case["id"] / name
    assert file_hash(raw_path) == case["layer_file_sha256"][name]
    with np.load(raw_path, allow_pickle=False) as data:
        positions = data["query_positions"]
        assert positions.tolist() == case["query_positions"]
        qwords, kwords, vwords = (data[key] for key in ("q", "k", "v"))
    observed_hashes = {key: array_hash(data) for key, data in zip(("q", "k", "v"), (qwords, kwords, vwords))}
    assert observed_hashes == case["operand_sha256_le_u16"][str(layer)]
    assert kwords.shape == vwords.shape == (positions[-1] + 1, GROUPS, DIM)
    assert qwords.shape == (len(positions), GROUPS * HEADS, DIM)
    assert np.array_equal(positions, np.arange(positions[0], positions[-1] + 1))

    rows = []
    source = {field: case[field] for field in ("id", "workload", "nominal_context", "capture_root")}
    source.update(layer=layer, operand_hashes=observed_hashes, anchor_reproduced=case.get("anchor_reproduced"),
                  layer_hash=file_hash(raw_path), replay_source=file_hash(Path(__file__)),
                  paid_source=file_hash(WORK / "paid_regions.py"), route_groups=list(route_groups))
    for group in range(GROUPS):
        kk, vv = e.decode(kwords[:, group]), e.decode(vwords[:, group])
        qq = e.decode(qwords[:, group*HEADS:(group+1)*HEADS])
        raw_energy = np.einsum("ij,ij->i", vv, vv)
        decoded = vv.copy()
        widths = np.empty(len(kk), dtype="u1")
        kstore, vstore = fmt.DeflateCache(), Values(.02)
        synopsis = paid.Synopsis(paid.widths_for(kk[:TILE], qq[0], 4, True)) if group in route_groups else None
        pool, fields, cap, order = 0, None, 0., None
        for offset, pos in enumerate(positions):
            n = int(pos)+1
            end = (n-64) // TILE * TILE
            phase = "cold" if offset == 0 else "seal" if end != pool else "warm"
            writer = {} if offset == 0 else {"append_raw_pair_write": 2 * ROW}
            publication = 0
            if phase != "warm":
                assert offset == 0 or end - pool == TILE
                if synopsis is not None:
                    cursor = len(synopsis.stream)
                    synopsis.append(kk[pool:end])
                    publication = len(synopsis.stream) - cursor + (len(synopsis.header) if pool == 0 else 0)
                before_k, before_v = len(kstore.stream), len(vstore.stream)
                kstore.append(kwords[pool:end, group])
                kdir = fmt.DeflateReader(kstore)
                for start in range(pool, end, TILE):
                    high, sizes = kdir.peek(start//TILE)
                    words = kdir.reveal(start//TILE, high, sizes, fmt.packed.REGIONS)
                    assert np.array_equal(words, kwords[start:start+TILE, group])
                kfixed, kpacked = kdir.fixed, kdir.exact_bytes
                del kdir
                recons, tags = vstore.append(vwords[pool:end, group])
                decoded[pool:end], widths[pool:end] = recons, tags
                part, new_cap = e.seal(recons)
                fields = part if fields is None else tuple(np.concatenate((a, b)) for a, b in zip(fields, part))
                cap = max(cap, new_cap)
                writer.update(seal_ledger(pool, end, before_k, len(kstore.stream), kfixed, before_v,
                                          len(vstore.stream), len(vstore.directory()),
                                          growing.fields_written(pool, end), n))
                pool = end
            assert 64 <= n - pool <= 191
            q = qq[offset]
            scores = q @ kk[:n].T / np.sqrt(DIM)
            raw = np.exp(scores - scores.max(axis=1, keepdims=True))
            raw /= raw.sum(axis=1, keepdims=True)
            dense, rms = raw @ vv[:n], np.sqrt(raw @ raw_energy[:n])
            masses = raw[:, :pool].reshape(HEADS, -1, TILE).sum(axis=2)
            baseline, _ = growing.sparse_call(q, kk[:n], decoded[:n], fields, cap, pool, kpacked + ROW*(n-pool),
                                             widths[:pool], None, None, False, dense, rms)
            baseline["bill"].update(writer)
            baseline["bytes"] = sum(baseline["bill"].values())
            baseline_key = baseline["bill"]["key_read"] * (4 if baseline["fallback"] else 1)
            pages = pool // TILE
            row = {
                "group": group, "offset": offset, "phase": phase, "rows": n, "sealed": pool,
                "static": baseline, "static_key_bytes": baseline_key,
                "mass_in_local_by_head": raw[:,pool:].sum(axis=1).tolist(),
                "static_capacity": kpacked + vstore.size + growing.fields_size(pool) + 2*ROW*(n-pool),
            }
            rows.append(row)
            control = dict(bytes=baseline["bytes"], bill=dict(baseline["bill"]),
                           used_static=True, fallback=False, exact_fallback=baseline["fallback"],
                           missed_mass_upper=[0.]*HEADS, ignored_mass=[0.]*HEADS, mass_reopened_pages=0, closed_pages=0,
                           bound_max=max(baseline["bound"]), observed_max=max(baseline["observed"]),
                           output_sha256=baseline["output_sha256"], mask_sha256=baseline["mask_sha256"])
            if synopsis is None:
                row.update(paid=control, conservative_paid_key_bytes=baseline_key, persistent_index=0)
                continue
            row["persistent_index"] = synopsis.size + paid.align(2*pages)
            if phase != "warm":
                order = np.argsort(masses.max(0), kind="stable")
                control["bill"].update(synopsis_write=publication, router_order=paid.align(2*pages))
                control["bytes"] = sum(control["bill"].values())
                row.update(paid=control, conservative_paid_key_bytes=baseline_key + control["bill"]["router_order"])
                continue
            try:
                arm = paid.run(q, kk[pool:n], vv[pool:n], fields, cap, synopsis, kstore,
                               decoded[:pool], widths[:pool], order, REGIONAL_FRACTION)
            except (ArithmeticError, AssertionError, ValueError) as failure:
                witness = {"id": case["id"], "layer": layer, "group": group, "offset": offset,
                           "exception": repr(failure), "score_low": float(scores.min()), "score_high": float(scores.max())}
                (out / f"failure-{case['id']}-L{layer:02d}.json").write_text(json.dumps(witness, indent=2))
                raise
            failures = float(arm["bound"].max()) > OUTPUT_TOLERANCE
            observed = np.linalg.norm(arm["out"]-dense, axis=1)/rms
            closed = arm["closed"]
            mass_missed = masses[:,closed].sum(1)
            assert np.all(np.isfinite(arm["bound"])) and np.all(observed<=arm["bound"]+1.e-11)
            assert np.all(mass_missed<=arm["missed_mass_upper"]+1.e-12)
            assert np.all(arm["missed_mass_upper"]<=MASS_TOLERANCE)
            cost = dict(arm["bill"])
            key_cost = sum(cost.get(component, 0) for component in COST_ON_KEY_SIDE)
            if failures:
                order = np.argsort(masses.max(0), kind="stable")
                cost["static_retry"] = baseline["bytes"]
                key_cost += baseline_key
            else:
                order = arm["following_order"]
                cost.update(writer)
            row["conservative_paid_key_bytes"] = key_cost
            row["paid"] = dict(
                bytes=sum(cost.values()), bill=cost, fallback=failures, used_static=failures,
                exact_fallback=failures and baseline["fallback"],
                cut=arm["cut"], kept=arm["kept"], candidates=arm["candidates"],
                key_avoided=arm["key_avoided"], closed_pages=0 if failures else int(closed.sum()),
                attempt_closed_pages=int(closed.sum()), mass_reopened_pages=arm["mass_reopened_pages"],
                missed_mass_upper=([0.]*HEADS if failures else arm["missed_mass_upper"].tolist()),
                ignored_mass=([0.]*HEADS if failures else mass_missed.tolist()),
                attempt_missed_mass_upper=arm["attempt_mass_upper"].tolist(),
                bound_max=control["bound_max"] if failures else float(arm["bound"].max()),
                observed_max=control["observed_max"] if failures else float(observed.max()),
                output_sha256=control["output_sha256"] if failures else array_hash(arm["out"].astype("<f8")),
                mask_sha256=control["mask_sha256"] if failures else arm["mask_sha256"],
                attempt_bound_max=float(arm["bound"].max()),
                attempt_mask_sha256=arm["mask_sha256"],
                closed_mask_hex=np.packbits(closed, bitorder="little").tobytes().hex(),
            )
    temp = path.with_suffix(".tmp")
    doc = dict(source=source, rows=rows)
    temp.write_bytes(gzip.compress((json.dumps(doc, separators=(",", ":"), allow_nan=False)+"\n").encode(), mtime=0))
    temp.replace(path)
    by_group = [sum(r["paid"]["bytes"]-r["static"]["bytes"] for r in rows if r["group"]==group)
                for group in range(GROUPS)]
    print("Replayed", case["id"], layer, "n", len(positions), "group deltas", by_group,
          "closed", sum(r["paid"]["closed_pages"] for r in rows),
          "fallbacks", sum(r["paid"]["fallback"] for r in rows), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("repo", "captures", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--anchor-manifest", type=Path)
    parser.add_argument("--layer", type=int, action="append")
    parser.add_argument("--case", action="append")
    parser.add_argument("--route-group", type=int, action="append")
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    prepare(args.repo)
    if args.anchor_manifest is None:
        index = [json.loads(p.read_text()) for p in sorted(args.captures.glob("*/manifest.json"))]
    else:
        index = json.loads(args.anchor_manifest.read_text())["prompts"]
    ordered = [case for case in index if args.case is None or case["id"] in args.case]
    layers = (6, 20, 27) if args.layer is None else tuple(args.layer)
    groups = (1,) if args.route_group is None else tuple(args.route_group)
    assert ordered and all(0 <= g < GROUPS for g in groups)
    jobs = [(args.repo, dict(case, capture_root=str(args.captures)), layer, groups, args.out)
            for case in ordered for layer in layers]
    with ProcessPoolExecutor(max_workers=args.jobs) as executor:
        futures = [executor.submit(replay_case, job) for job in jobs]
        for future in as_completed(futures):
            future.result()


if __name__ == "__main__":
    main()
