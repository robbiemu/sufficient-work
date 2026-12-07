"""Same-operand diagnostic for omitting whole sealed K records at layer 13."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

for variable in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np

TILE = 128
HEADS = 6
MANIFEST_SHA = "70eefc4d30803cbfc1abd4101877a8c296fd42a8d2de25e36d9e1e482869fce0"
SAMPLE = (0, 1, 7, 31, 63, 95, 127, 159, 191, 223, 255)


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def digest_bytes(blob):
    return hashlib.sha256(blob).hexdigest()


def load(name, path):
    loader = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(loader)
    sys.modules[name] = module
    loader.loader.exec_module(module)
    return module


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def prepare(packet, work):
    hybrid = work / "hybrid_engine.py"
    subprocess.run(
        ["patch", "-s", "-o", str(hybrid), str(packet.parent / "projection/cert_projection.py"),
         str(packet.parent / "hybrid-options.patch")],
        check=True,
    )
    pinned = archive(packet.parent / "coded-projection-deflate.json.gz")
    assert digest(hybrid) == pinned["engine_sha256"]
    return hybrid


def replay_case(spec, repo, work, captures, offsets, paid_bits, adaptive, epsilon, route_fraction,
                trust_archive, baseline_dir, manifest_sha, verify_reference, mass_limit):
    packet = repo / "artifacts/kv-cache-reuse/growing-layer13"
    growing = load("growing_reader", packet / "replay.py")
    growing.setup(work)
    sys.path.insert(0, str(packet))
    import check_mass_formats as fmt
    import coded_projection as cp
    import hybrid_engine as e
    import paid_regions as paid
    import reference_regions as reference
    from growing_wire import Values
    from replay_join import read_operands

    e.RESIDUAL_BITS, e.TAIL_PRIORITY, e.COMPRESS_SPOOL = 16, True, True
    paid.REGION_BUDGET = reference.REGION_BUDGET = epsilon
    paid.MASS_LIMIT = mass_limit
    e.TARGET = e.ci.down(e.ci.down(0.05 - 0.02) / e.ci.up(1.0 + 0.02))
    choice = "layer_13.npz"
    qwords, kwords, vwords = read_operands(captures, spec, choice, spec["layer_file_sha256"][choice])
    published_path = baseline_dir / (spec["id"] + ".json.gz")
    published = archive(published_path)
    assert published["manifest_sha256"] == manifest_sha
    original = {(r["group"], r["offset"]): r for r in published["rows"]}
    selected = set(offsets)
    for row in published["rows"]:
        if row["phase"] == "seal":
            selected.update((row["offset"] - 1, row["offset"]))
    positions = spec["query_positions"]
    records = []
    for group in range(2):
        kk, vv = e.decode(kwords[:, group]), e.decode(vwords[:, group])
        queries = e.decode(qwords[:, group * HEADS:(group + 1) * HEADS])
        raw_energy = np.einsum("ij,ij->i", vv, vv)
        decoded = vv.copy()
        widths = np.empty(len(kk), dtype=np.uint8)
        kstore = fmt.DeflateCache()
        vstore = Values(.02)
        pool, fields, cap, route_order = 0, None, 0., None
        synopsis = (paid.Synopsis(paid.widths_for(kk[:TILE],queries[0],paid_bits,adaptive))
                    if paid_bits and group==1 else None)
        for offset, pos in enumerate(positions):
            n = pos + 1
            synopsis_write = 0
            end = (n - 64) // TILE * TILE
            if end != pool:
                if synopsis is not None:
                    cursor=len(synopsis.stream)
                    synopsis.append(kk[pool:end])
                    synopsis_write=len(synopsis.stream)-cursor+(len(synopsis.header) if pool==0 else 0)
                kstore.append(kwords[pool:end, group])
                kdir = fmt.DeflateReader(kstore)
                for start in range(pool, end, TILE):
                    hi, sizes = kdir.peek(start // TILE)
                    actual = kdir.reveal(start // TILE, hi, sizes, fmt.packed.REGIONS)
                    assert np.array_equal(actual, kwords[start:start+TILE, group])
                    del hi, sizes, actual
                pages = np.diff(kdir.entries.astype(np.uint64) >> np.uint64(16)).astype(np.int64)
                fixed = kdir.fixed
                del kdir
                recons, tags = vstore.append(vwords[pool:end, group])
                decoded[pool:end], widths[pool:end] = recons, tags
                part, new_cap = e.seal(recons)
                fields = part if fields is None else tuple(np.concatenate((a, b)) for a, b in zip(fields, part))
                cap, pool = max(cap, new_cap), end
            if offset not in selected:
                continue
            control = original[group, offset]
            assert (control["rows"], control["sealed"]) == (n, pool)
            q = queries[offset]
            raw = q @ kk[:n].T / np.sqrt(TILE)
            raw = np.exp(raw - raw.max(axis=1, keepdims=True))
            raw /= raw.sum(axis=1, keepdims=True)
            target, rms = raw @ vv[:n], np.sqrt(raw @ raw_energy[:n])
            base_execute = e.execute
            live = {}

            def instrument(*args, **kwargs):
                data, following = base_execute(*args, **kwargs)
                live.update(data)
                return data, following

            baseline = control["arms"]["static"]
            assert not baseline["fallback"]
            if not trust_archive:
                with patch.object(e, "execute", instrument):
                    checked, _ = growing.sparse_call(
                        q, kk[:n], decoded[:n], fields, cap, pool, fixed + int(pages.sum()) + 256*(n-pool),
                        widths[:pool], None, None, False, target, rms,
                    )
                assert not checked["fallback"]
                for key in ("mask_sha256", "output_sha256", "cut", "kept", "bound"):
                    assert checked[key] == baseline[key], (spec["id"], group, offset, key)
                for key, value in checked["bill"].items():
                    assert value == baseline["bill"][key], (spec["id"], group, offset, key)
                closed = ~live["mask"].any(axis=1)
                spool = live["compressed_spool"]
            else:
                closed=np.zeros(pool//TILE,dtype=bool)
                spool=np.zeros(pool//TILE,dtype=np.int64)
                assert int(pages.sum())+fixed+256*(n-pool)==baseline["bill"]["key_read"]
            mass = raw[:, :pool].reshape(HEADS, -1, TILE).sum(axis=2)
            key_saved = int(pages[closed].sum())
            spool_saved = int(spool[closed].sum())
            charges = dict(baseline["bill"])
            charges["key_read"] -= key_saved
            charges["spool_write"] -= spool_saved
            assert sum(charges.values()) == baseline["bytes"] - key_saved - spool_saved
            radius_headroom = np.divide(.05-np.array(baseline["bound"]), 1.02)
            records.append({
                "offset": offset, "group": group, "rows": n, "sealed": pool,
                "phase": control["phase"], "static_bytes": baseline["bytes"],
                "static_key_bytes": baseline["bill"]["key_read"],
                "complete_bytes": control["arms"]["complete"]["bytes"],
                "static_v_bytes": baseline["bill"]["value_read"],
                "static_pages_opened": int((~closed).sum()),
                "closed_pages": int(closed.sum()), "key_saved": key_saved,
                "spool_saved": spool_saved, "oracle_bytes": sum(charges.values()),
                "oracle_closed_mass_by_head": mass[:, closed].sum(axis=1).tolist(),
                "bound_headroom": radius_headroom.tolist(),
                "closed_pages_mask_hex": np.packbits(closed, bitorder="little").tobytes().hex(),
                "oracle_paid_256_byte_per_closed_page_bytes": sum(charges.values()) + 256*int(closed.sum()),
                "base_mask_sha256": baseline["mask_sha256"],
                "base_output_sha256": baseline["output_sha256"],
            })
            if synopsis is None:
                records[-1]["paid"] = {
                    "bytes": baseline["bytes"], "synopsis_write": 0, "closed_pages": 0,
                    "fallback": bool(baseline["fallback"]), "used_static": True,
                    "bound_max": max(baseline["bound"]), "observed_max": max(baseline["observed"]),
                    "bill": dict(baseline["bill"]), "ignored_mass": [0.]*6, "missed_mass_upper": [0.]*6,
                }
            else:
                if control["phase"] != "warm":
                    use_router = route_fraction is not None
                    route_order=np.argsort(mass.max(0),kind="stable") if use_router else None
                    rank_write=paid.align(2*len(route_order)) if use_router else 0
                    records[-1]["paid"] = {
                        "bytes": baseline["bytes"]+synopsis_write+rank_write,
                        "synopsis_write": synopsis_write, "closed_pages": 0,
                        "fallback": False, "used_static": True, "bound_max": max(baseline["bound"]),
                        "observed_max": max(baseline["observed"]),
                        "bill": dict(baseline["bill"],synopsis_write=synopsis_write,router_order=rank_write),
                        "ignored_mass": [0.]*6, "missed_mass_upper": [0.]*6,
                    }
                    continue
                arm=paid.run(q,kk[pool:n],vv[pool:n],fields,cap,synopsis,kstore,decoded[:pool],widths[:pool],
                             route_order,1. if route_fraction is None else route_fraction)
                reference_check = None
                if verify_reference:
                    prior=reference.run(q,kk[pool:n],vv[pool:n],fields,cap,synopsis,kstore,
                                        decoded[:pool],widths[:pool],route_order,
                                        1. if route_fraction is None else route_fraction)
                    reference_check = {
                        "same_closures":bool(np.array_equal(arm["closed"],prior["closed"])),
                        "same_values":bool(arm["mask_sha256"]==prior["mask_sha256"]),
                        "same_cut":bool(arm["cut"]==prior["cut"]),
                        "same_route":bool(np.array_equal(arm["following_order"],prior["following_order"])),
                        "bit_identical_output":bool(np.array_equal(arm["out"],prior["out"])),
                        "max_output_difference":float(np.max(np.abs(arm["out"]-prior["out"]))),
                        "byte_change":sum(arm["bill"].values())-sum(prior["bill"].values()),
                    }
                errors=np.linalg.norm(arm["out"]-target,axis=1)/rms
                max_bound=float(arm["bound"].max())
                assert np.all(np.isfinite(arm["bound"])) and np.all(errors<=arm["bound"]+1.e-11)
                failed=bool(max_bound>.05)
                bill=dict(arm["bill"])
                if failed:
                    bill["static_retry"]=baseline["bytes"]
                elif "append_raw_pair_write" in baseline["bill"]:
                    bill["append_raw_pair_write"] = baseline["bill"]["append_raw_pair_write"]
                closed=arm["closed"]
                missed=mass[:,closed].sum(axis=1)
                assert np.all(missed <= arm["missed_mass_upper"] + 1.e-12)
                if route_fraction is not None:
                    route_order=(np.argsort(mass.max(0),kind="stable") if failed
                                 else arm["following_order"])
                records[-1]["paid"] = {
                    "bytes":sum(bill.values()), "closed_pages": int(closed.sum()), "kept": arm["kept"],
                    "candidates":arm["candidates"],
                    "key_avoided":arm["key_avoided"], "fallback":failed, "used_static":failed,
                    "bill":bill, "bound_max":max(baseline["bound"]) if failed else max_bound,
                    "observed_max":max(baseline["observed"]) if failed else float(errors.max()),
                    "attempt_bound_max":max_bound, "attempt_observed_max":float(errors.max()),
                    "ignored_mass":([0.]*6 if failed else missed.tolist()),
                    "missed_mass_upper":([0.]*6 if failed else arm["missed_mass_upper"].tolist()),
                    "attempt_missed_mass_upper":arm["attempt_mass_upper"].tolist(),
                    "mass_reopened_pages":arm["mass_reopened_pages"],
                    "stream_reference_check":reference_check,
                    "output_sha256":digest_bytes(arm["out"].astype("<f8").tobytes()),
                    "closed_shifted_mass_upper":arm["closed_shifted_mass_upper"].tolist(),
                    "open_shifted_mass_lower":arm["open_shifted_mass_lower"].tolist(),
                    "mask_sha256":arm["mask_sha256"],
                    "closed_mask_hex":np.packbits(closed,bitorder="little").tobytes().hex(),
                }
    result = {
        "id": spec["id"], "context": spec["nominal_context"], "workload": spec["workload"],
        "source": {
            "capture_npz_sha256": spec["layer_file_sha256"][choice],
            "operand_sha256_le_u16": spec["operand_sha256_le_u16"]["13"],
            "published_receipt_sha256": digest(published_path),
            "published_source_sha256": published["source_sha256"],
        },
        "rows": records, "baseline_replayed": not trust_archive,
    }
    path = work / (spec["id"] + ".json")
    path.write_text(json.dumps(result, indent=2) + "\n")
    return result


def nearest95(values):
    return sorted(values)[(95*len(values) + 99)//100 - 1]


def orient(case):
    warm=[r for r in case["rows"] if r["group"]==1 and r["phase"]=="warm"]
    paid=[r["paid"] for r in warm]
    print(case["id"], "warm calls",len(warm),"group-1 wins",
          sum(r["paid"]["bytes"]<r["static_bytes"] for r in warm),
          "closed page range",[min(r["closed_pages"] for r in paid),max(r["closed_pages"] for r in paid)],
          "max missed mass upper",max(max(r["missed_mass_upper"]) for r in paid),
          "fallbacks",sum(r["fallback"] for r in paid),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "captures", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--case", action="append")
    parser.add_argument("--manifest",type=Path)
    parser.add_argument("--baseline-dir",type=Path)
    parser.add_argument("--verify-reference",action="store_true")
    parser.add_argument("--mass-limit",type=float,default=.025)
    parser.add_argument("--offsets", type=int, nargs="+", default=SAMPLE)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--paid-bits", type=int, choices=(3,4,5,6,8))
    parser.add_argument("--adaptive", action="store_true")
    parser.add_argument("--regional-budget",type=float,default=.015)
    parser.add_argument("--route-fraction",type=float)
    parser.add_argument("--all-offsets",action="store_true")
    parser.add_argument("--trust-archive",action="store_true",
                        help="compare to verified published static calls without regenerating each mask")

    args = parser.parse_args()
    if args.all_offsets: args.offsets=list(range(256))
    repo, captures, work = [p.resolve() for p in (args.repo, args.captures, args.output)]
    packet = repo / "artifacts/kv-cache-reuse/growing-layer13"
    manifest = (args.manifest or packet / "manifest.json").resolve()
    baseline_dir=(args.baseline_dir or packet/"calls").resolve()
    manifest_sha=digest(manifest)
    assert manifest_sha in (MANIFEST_SHA, "9f9fa2ba5d7eda1d6d7d381eccf3c7c0565850c29531c82c596c61f078320ee5")
    work.mkdir(parents=True, exist_ok=True)
    hybrid = prepare(packet, work)
    cases = [spec for spec in json.loads(manifest.read_bytes())["prompts"]
             if args.case is None or spec["id"] in args.case]
    assert cases and (args.case is None or len(cases) == len(args.case))
    runner = partial(replay_case, repo=repo, work=work, captures=captures, offsets=args.offsets,
                     paid_bits=args.paid_bits, adaptive=args.adaptive, epsilon=args.regional_budget,
                     route_fraction=args.route_fraction,trust_archive=args.trust_archive,
                     baseline_dir=baseline_dir,manifest_sha=manifest_sha,
                     verify_reference=args.verify_reference,mass_limit=args.mass_limit)
    if args.jobs == 1:
        reports = list(map(runner, cases))
        for case in reports:
            orient(case)
    else:
        from concurrent.futures import as_completed
        with ProcessPoolExecutor(max_workers=args.jobs) as workers:
            pending = [workers.submit(runner, case) for case in cases]
            reports = []
            for done in as_completed(pending):
                case = done.result()
                orient(case)
                reports.append(case)
    metadata = {
        "manifest_sha256": manifest_sha, "replay_sha256": digest(__file__),
        "numpy": np.__version__, "hybrid_sha256": digest(hybrid),
        "offsets": args.offsets, "also": "both sides of each decode seal",
        "paid_bits":args.paid_bits,"adaptive":args.adaptive,"regional_budget":args.regional_budget,
        "route_fraction":args.route_fraction,"trust_archive":args.trust_archive,
        "dispatch":"group 0 static, group 1 streaming regional",
        "mass_limit":args.mass_limit,"verify_reference":args.verify_reference,
        "paid_source_sha256":digest(Path(__file__).with_name("paid_regions.py")),
        "cases": [case["id"] for case in sorted(reports, key=lambda c: c["id"])],
    }
    (work / "run.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    main()
