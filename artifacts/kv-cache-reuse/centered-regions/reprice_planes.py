"""Reprice the frozen paid bit planes with the same centered V reader in each arm."""
import argparse
import gzip
import json
from pathlib import Path

import replay_joint as joint
import numpy as np


def run(args):
    rg = joint.configure(args.repo.resolve())
    import certificate
    import packed
    import sparse_values

    joint.rg, joint.cert, joint.sparse = rg, certificate, sparse_values
    source = json.loads(gzip.decompress(args.key_receipt.read_bytes()))
    manifest = json.loads(args.manifest.read_bytes())
    assert source["manifest_sha256"] == rg.sha(args.manifest)
    pins = {row["id"]: row for row in manifest["prompts"]}
    output = dict(
        manifest_sha256=source["manifest_sha256"], key_receipt_sha256=rg.sha(args.key_receipt),
        source_sha256=rg.sha(__file__), certificate_sha256=rg.sha(certificate.__file__),
        chooser_sha256=rg.sha(joint.__file__), method=args.method, group=1, histories=[],
    )
    args.initial_allowance, args.scalar, args.key_weight, args.batch, args.adapt_batch = .08, False, 1., 24, True
    for h in source["histories"]:
        row = pins[h["id"]]
        m, ids, bank, tail, qw, kw, vw, hashes = rg.load_inputs(args.repo, row, args.captures, args.stores)
        assert h["store_sha256"] == hashes and h["pool"] == m
        ids_wire = packed.Packed(ids[:, None])
        pieces = {}
        mass_hashes = []
        for group in (0, 1):
            path = args.masses / f"{h['id']}-g{group}.npz"
            mass_hashes.append(rg.sha(path))
            keywords, valuewords = bank[:, 0, group], bank[:, 1, group]
            norms = rg.ci.norm_bounds(rg.decode(valuewords))
            vp, kp = packed.Packed(valuewords), packed.Packed(keywords)
            with np.load(path, allow_pickle=False) as masses:
                for c in h["calls"]:
                    off, n = c["offset"], c["n"]
                    assert n == row["query_positions"][off] + 1
                    if "methods" in c:
                        key_groups = {mode: c["methods"][mode]["groups"][group]
                                      for mode in ("full", args.method)}
                    else:
                        key_groups = {"full": c["full"]["groups"][group],
                                      args.method: c["staged"]["groups"][group]}
                    q = rg.decode(qw[off, group * 6:(group + 1) * 6])
                    tk = rg.decode(tail[:n - m, 0, group])
                    tv = rg.decode(tail[:n - m, 1, group])
                    shift = rg.ci.scores(q, tk)[1].max(axis=1)
                    target, rms, _ = rg.truth(q, rg.decode(kw[:n, group]), rg.decode(vw[:n, group]))
                    for mode in (("full", args.method) if group == 1 else ("full",)):
                        lo = masses[f"{mode}/{off}/lower"]
                        hi = masses[f"{mode}/{off}/upper"]
                        if mode == "full":
                            exact = joint.exact_classes(q, shift, ids_wire, kp, m)
                            assert all(np.array_equal(a, b) for a, b in zip(exact, (lo, hi)))
                        x, detail = joint.group_read(q, tk, tv, ids, vp, kp, ids_wire, valuewords, norms,
                                                     None, "full", args, paid_masses=(lo, hi))
                        original = key_groups[mode]["components"]
                        # This composition exercises only certification with the first box.
                        # The staged reader's native recovery continues to live in fourth.py.
                        assert not detail["fallback"]
                        costs = {name: charge for name, charge in original.items()
                                 if name not in ("values", "retry_keys", "retry_values")}
                        costs["values"] = detail["components"]["values"]
                        err = np.linalg.norm(x - target, axis=1)
                        relative = np.divide(err, rms, out=np.full_like(err, np.inf), where=rms > 0)
                        relative[(rms == 0) & (err == 0)] = 0
                        assert np.all(relative <= np.asarray(detail["bound"]) + 1e-13)
                        mandatory = sum(costs[name] for name in ("header", "ids", "exact_tail"))
                        mandatory += costs.get("keys", costs.get("coarse_keys", 0))
                        detail.update(components=costs, group_bytes=sum(costs.values()), observed=relative.tolist(),
                                      mandatory_key_bytes=mandatory)
                        pieces[off, group, mode] = detail
        hist = dict(id=h["id"], workload=h["workload"], pool=m, store_sha256=hashes,
                    mass_file_sha256=mass_hashes, calls=[])
        for c in h["calls"]:
            off = c["offset"]
            a = pieces[off, 0, "full"]
            variants = {}
            for name, mode in (("full", "full"), ("staged", args.method)):
                b = pieces[off, 1, mode]
                assert a["components"]["ids"] == b["components"]["ids"]
                shared = 128 + a["components"]["ids"]
                variants[name] = dict(groups=[a, b], shared_bytes=shared,
                                      layer_bytes=a["group_bytes"] + b["group_bytes"] - shared)
            if "methods" in c:
                full = c["methods"]["full"]
                old_staged = (sum(full["groups"][0]["components"].values())
                              + sum(c["methods"][args.method]["groups"][1]["components"].values())
                              - shared)
            else:
                full, old_staged = c["full"], c["staged"]["layer_bytes"]
            hist["calls"].append(dict(offset=off, n=c["n"], methods=variants,
                                      old_full=full["layer_bytes"], old_staged=old_staged))
        output["histories"].append(hist)
        rg.write(args.output, output)
        print(h["id"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "manifest", "captures", "stores", "key_receipt", "masses", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--method", default="drop4-keep24-budget0.005")
    args = parser.parse_args()
    run(args)
