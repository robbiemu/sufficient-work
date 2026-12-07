"""Price growing layer-0 sealed key-bank layouts from pinned native operands."""
import argparse
import gzip
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np


VARIANTS = ("packed", "drop1", "drop2", "drop3", "drop4")


def setup(repo):
    packet = repo / "artifacts/kv-cache-reuse"
    sys.path[:0] = [str(packet / path) for path in ("key-planes", "centered-regions", "growing-layer0", "generalization", "layer0")]
    sys.path[:0] = [str(repo / path) for path in ("scripts", "artifacts/kv-key-discovery",
                                               "artifacts/kv-bridge", "artifacts/kv-lazy-tree",
                                               "artifacts/kv-summary-sprint")]
    import key_planes as planes
    planes.load_modules(repo)
    spec = importlib.util.spec_from_file_location("sealed_growth_replay", packet / "growing-layer0/replay.py")
    growth = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(growth)
    return planes, growth


def full_rank(words):
    from replay import decode
    pairs = decode(words).reshape(len(words), 2, 64)
    return np.argsort(-np.max(np.linalg.norm(pairs, axis=1), axis=0), kind="stable")


def key_formats(words, planes, rank):
    exact = {name: planes.SplitKeys(words, k, rank, 0) for k, name in enumerate(VARIANTS[1:], 1)}
    packet = planes.packed.Packed(words)
    bill = dict(packed=packet.bill(), **{name: ly.coarse_bytes + len(ly.residual) for name, ly in exact.items()})
    stage = planes.SplitKeys(words, 4, rank, 24)
    return bill, stage


def input_case(repo, path, archives, case, gf):
    source, name = case.split(":", 1)
    root = path / source
    manifest = (repo / "artifacts/kv-cache-reuse/greedy-manifest.json"
                if source == "archive" else root / "native.json")
    pin = next(row for row in json.loads(manifest.read_bytes())["prompts"] if row["id"] == name)
    if source == "archive":
        return gf.archive_job(archives, path / "archived-projections", pin)
    return gf.fresh_job(root, pin)


def namespaces(writer):
    return {field: writer[field] for field in ("read_bytes", "written_bytes")}


def chronological(job, gf, published, slots):
    tokens, pre, post, value, schedule, prefill, queries, hashes = job
    size_name = next(name for name, size in gf.TABLES.items() if size == slots)
    assert hashes == published["input_file_sha256"]
    np.testing.assert_array_equal(gf.rotate(pre, np.arange(len(tokens))), post)
    arm = gf.AuditedStore(slots)
    store = arm.store
    descriptors = []
    bank_versions = {}
    current_seal = 0
    pos = prefill
    for start, end, kind in schedule:
        for i in range(start, end):
            refs = store.append(int(tokens[i]), pre[i], post[i], value[i])
            if refs is None:
                continue
            bump = arm.check_seal(tokens, pre, post, value, refs)
            prior = published["seals"][current_seal]
            assert (i + 1, store.pool) == (prior["visible_rows"], prior["sealed_rows"])
            assert bump.keys() <= prior["dictionary"][size_name].keys()
            assert all(prior["dictionary"][size_name][k] == v for k, v in bump.items())
            assert arm.costs() == {k: prior["dictionary"][size_name][k] for k in arm.costs()}
            bank = np.frombuffer(bytes(store.bank), dtype="<u2").reshape(-1, 2, 2, 128)
            ranked = full_rank(bank[:, 0, 1])
            mask = sorted(ranked[:24].tolist())
            changed = [] if not descriptors else sorted(set(descriptors[-1]["mask"]) ^ set(mask))
            descriptors.append(dict(visible=i + 1, pool=store.pool, classes=store.classes,
                new=bump["new_prototypes"], new_spill=bump["new_spill_rows"], mask=mask,
                changed=changed, mask_changed=bool(changed), phase=kind))
            if kind == "decode":
                ids = np.frombuffer(bytes(store.ids), dtype="<u2")
                bank_versions[i+1] = (bank, ids, ranked)
            current_seal += 1
        store.publish()
        if end == prefill:
            bank = np.frombuffer(bytes(store.bank), dtype="<u2").reshape(-1, 2, 2, 128)
            ids = np.frombuffer(bytes(store.ids), dtype="<u2")
            bank_versions[prefill] = (bank, ids, full_rank(bank[:, 0, 1]))
            assert namespaces(store.writer_bytes()) == published["totals"][size_name]["prefill_writer"]
        if kind == "decode":
            assert end == pos + 1
            assert arm.costs() == published["calls"][end - prefill - 1]["dictionary"][size_name]
            pos = end
    assert current_seal == len(published["seals"])
    assert namespaces(store.writer_bytes()) == published["totals"][size_name]["total_writer"]
    return descriptors, bank_versions


def price_epochs(history, planes, published, slots):
    job, descriptors, versions = history
    prefill = job[5]
    first_rank = versions[prefill][2]
    old_classes = 0
    ledger = []
    for visible, (bank, ids, rank) in versions.items():
        n = len(bank)
        count = next((key for key in versions if key > visible), len(job[0]) + 1) - max(visible, prefill + 1)
        stage = dict(visible=visible, calls=int(count), new=n-old_classes, total=n,
                     spill=int((ids == 65535).sum()), pool=len(ids), rank_changes=sorted(set(first_rank[:24]) ^ set(rank[:24])))
        _exact, stage_complete = key_formats(bank[:, 0, 1], planes, rank)
        stage["global_reprice"] = dict(stage_coarse=stage_complete.coarse_bytes,
            stage_residual=len(stage_complete.residual), complete=_exact,
            group1_source_read=256*n, stage_write=128+stage_complete.coarse_bytes+len(stage_complete.residual))
        if n > old_classes:
            for g in (0, 1):
                prices, layout = key_formats(bank[old_classes:n, 0, g], planes, first_rank)
                stage[f"group{g}"] = dict(exact=prices, cheapest=min(prices, key=prices.get),
                    stage_coarse=layout.coarse_bytes, stage_residual=len(layout.residual), stage_mode=layout.mode)
        ledger.append(stage)
        old_classes = n
    assert sum(item["calls"] for item in ledger) == published["decode_calls"]
    return ledger


def main(args):
    planes, gf = setup(args.repo)
    published_path = args.repo / "artifacts/kv-cache-reuse/growing-layer0/evidence.json.gz"
    all_receipts = json.loads(gzip.decompress(published_path.read_bytes()))
    receipt = all_receipts["results"][args.case]
    job = input_case(args.repo, args.inputs, args.archives, args.case, gf)
    result = dict(case=args.case, source_sha256=job[-1], published_receipt_sha256=gf.hash_path(published_path),
                  exact_kv_best=receipt["best_fixed_exact"],
                  exact_kv_lifetime=receipt["exact_totals"][receipt["best_fixed_exact"]]["lifetime_bytes"],
                  cases={})
    for slots in (16384, 4096):
        descriptors, versions = chronological(job, gf, receipt, slots)
        ledger = price_epochs((job, descriptors, versions), planes, receipt, slots)
        result["cases"][str(slots)] = dict(seals=descriptors, epochs=ledger)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "inputs", "archives", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("case")
    main(parser.parse_args())
