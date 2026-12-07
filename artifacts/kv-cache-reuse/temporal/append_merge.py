#!/usr/bin/env python3
"""Append radius merging versus direct raw-row refit, on the sealed dyadic forest."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from kv_region_tree import parent_balls
from replay_leaf_width import build_index, read_operands, digest
from replay_kv_decoder_headroom import expand_bf16

from temporal_bound import Geometry, Snapshot, geometry, positive_scale
from replay_temporal import use_old, measure, partition, summarize_scores, distribution


WIDTHS = (32, 128, 1024, 16384)
HERE = Path(__file__).resolve().parent


def merged(keys, smallest):
    nodes = {}
    g = geometry(keys[:len(keys)//smallest*smallest].reshape(-1, smallest, 128))
    c, r = g.centers, g.radius
    width = smallest
    while len(c):
        nodes[width] = Geometry(c, r, None)
        pairs = len(c)//2
        if not pairs:
            break
        c, r = parent_balls(c[:2*pairs].reshape(pairs,2,128), r[:2*pairs].reshape(pairs,2))
        width *= 2
    return nodes


def append_work(pool, leaf):
    seal = 128
    node_count = sum(pool//(2**a) for a in range(leaf.bit_length()-1,pool.bit_length()))
    assert pool % seal == 0
    writes, keys_per_radius, shared_prior_rows_read = [], [], []
    for index in range(1,pool//seal + 1):
        depth = (index & -index).bit_length() - 1
        parent_count = depth + 1
        below_seal = 2 * (seal//leaf) - 2
        writes.append(parent_count + below_seal)
        keys_per_radius.append((below_seal.bit_length() - 1) * seal +
                               sum(seal * 2**i for i in range(parent_count))
                               if below_seal else sum(seal * 2**i for i in range(parent_count)))
        shared_prior_rows_read.append(seal * (2**depth - 1))
    assert sum(writes) == node_count
    return dict(
        tree_nodes=node_count,
        geometry_logical_bytes=260 * node_count,
        geometry_plus_four_blocks_logical_bytes=276 * node_count,
        one_dense_snapshot_writes_bytes=72 * node_count + 1544,
        four_dense_snapshot_storage_bytes=4 * (72 * node_count + 1544),
        geometry_records_per_seal=distribution(writes),
        geometry_bytes_written_per_seal=distribution([260*w for w in writes]),
        direct_radius_row_distance_evaluations_per_seal=distribution(keys_per_radius),
        direct_refit_older_key_bytes_per_seal_shared_scan=distribution([
            256*w for w in shared_prior_rows_read
        ]),
        direct_refit_total_older_key_bytes_across_prefix=256 * sum(shared_prior_rows_read),
    )


def audit_group(key, q, pools, offsets, ident):
    needed = set(offsets) | {j - 1 for j in offsets if j}
    m = int(pools.max())
    order, _ = build_index(key[:m])
    for p in np.unique(pools):
        prior, _ = build_index(key[:p])
        assert np.array_equal(order[:p], prior)
    abskey = np.max(np.abs(key[:m]), axis=1)
    scored = {i: summarize_scores(q[i],key[:pools[i]],abskey[:pools[i]]) for i in needed}
    for smallest in (8, 32):
        hierarchy = merged(key[order],smallest)
        for w in WIDTHS:
            nblocks = m//w
            direct = geometry(key[order[:nblocks*w]].reshape(-1,w,128))
            alternatives = {"direct":direct, "merge":hierarchy[w]}
            all_snapshots = {i: partition(scored[i],order[:pools[i]],w,i in offsets)
                             for i in needed}
            snapshots = {i: v[0] if i in offsets else v for i,v in all_snapshots.items()}
            for j in offsets:
                _, mx, lm = all_snapshots[j]
                use = int(pools[j]//w)
                for name, geo in alternatives.items():
                    box = Geometry(geo.centers[:use],geo.radius[:use],None)
                    lo, hi = residual_static(q[j], box)
                    baseline = Snapshot(hi,lo,hi.copy())
                    row = dict(
                        **ident, offset=j, width=w, leaf=smallest, method=name,
                        static=measure(baseline,baseline,mx,lm),
                        radius_ratio_to_direct=distribution(geo.radius[:use]/direct.radius[:use]),
                    )
                    if j:
                        a = j - 1
                        n0 = int(pools[a]//w)
                        scale = positive_scale(q[j],q[a])
                        moved, _ = use_old(snapshots[a],baseline,box,q[j],q[a],n0,scale,False)
                        row["lag1_scaled_ball"] = measure(moved,baseline,mx,lm)
                    yield row


def residual_static(q, box):
    from temporal_bound import residual_interval
    return residual_interval(q,np.zeros_like(q),box)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("captures","manifest","output"):
        ap.add_argument(name,type=Path)
    a = ap.parse_args()
    manifest = json.loads(a.manifest.read_bytes())
    rows, work = [], {}
    for prompt in manifest["prompts"]:
        positions = np.asarray(prompt["query_positions"])
        pools = (positions+1-64)//128*128
        for p in map(int,np.unique(pools)):
            work[str(p)] = {str(leaf): append_work(p,leaf) for leaf in (8,32,128)}
        for name, expected in prompt["layer_file_sha256"].items():
            layer = int(Path(name).stem.split("_")[-1])
            q,k,_ = read_operands(a.captures,prompt,name,expected)
            for g in range(2):
                ident = dict(prompt=prompt["id"], workload=prompt["workload"],layer=layer,group=g)
                rows.extend(audit_group(expand_bf16(k[:,g]),expand_bf16(q[:,6*g:6*(g+1)]),
                                        pools,manifest["primary_offsets"],ident))
                print(prompt["id"],layer,g,flush=True)
    receipt = dict(
        observed=rows, warmup_maintenance=work,
        basis="all old rows needed to refit a node are shared across ancestors created at the same 128-row seal. Merge reads child records instead. The spatial permutation transition itself is excluded.",
        sha256=dict(source=digest(Path(__file__)),manifest=digest(a.manifest),
                    transport=digest(HERE/"temporal_bound.py"),replay=digest(HERE/"replay_temporal.py")),
    )
    with a.output.open("wb") as target:
        with gzip.GzipFile(filename="",mode="wb",fileobj=target,mtime=0) as stream:
            stream.write(json.dumps(receipt,sort_keys=True,separators=(",", ":"),allow_nan=False).encode())


if __name__ == "__main__":
    main()
