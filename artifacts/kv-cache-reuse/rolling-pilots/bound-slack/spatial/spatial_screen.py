#!/usr/bin/env python3
"""Test large-run spatial grouping with directed radii and generous grants."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import sys

import numpy as np


LEAF = 16


def split(points, kind):
    if kind == "axis":
        coordinate = int(points.var(axis=0).argmax())
        directions = points[:, coordinate]
    else:
        first = points[np.einsum("ij,ij->i", points-points[0], points-points[0]).argmax()]
        centered = points - first
        second = points[np.einsum("ij,ij->i", centered, centered).argmax()]
        directions = points @ (second-first)
    return np.argsort(directions, kind="stable")


def tree(keys, roots, kind):
    nodes, mapping = [], np.empty(len(keys), dtype="<u4")

    def build(ids, start):
        i = len(nodes)
        points = keys[ids]
        record = p.wire.record(points[None], 0)[0]
        center = points.mean(axis=0)
        radius = iv.distance_upper(points.reshape(len(ids), 16, 8), center.reshape(16,8)).max(axis=0)
        nodes.append(None)
        if len(ids) == LEAF:
            children = ()
            mapping[start:start+LEAF] = ids
        else:
            order = split(points, kind)
            half = len(order)//2
            children = build(ids[order[:half]], start), build(ids[order[half:]], start+half)
        nodes[i] = (start,len(ids),children,record,center,radius)
        return i

    roots = [build(np.arange(a,a+b),a) for a,b in roots]
    assert np.array_equal(np.sort(mapping), np.arange(len(keys)))
    return nodes,mapping,roots


def caps_for(q, nodes):
    packed = np.asarray([node[3] for node in nodes], dtype=p.wire.RECORD)
    norms = iv.norm_bounds(q.reshape(len(q),16,8))[1]
    paid = p.wire.cap_scores(q,norms,packed)
    center = np.asarray([node[4] for node in nodes])
    radius = np.asarray([node[5] for node in nodes])
    residual = iv.positive_sum_bounds(iv.up(norms[:,None]*radius))[1]
    real = iv.up(iv.scores(q,center)[1] + iv.up(residual*p.prior.inv_sqrt(p.D)[1]))
    return paid, real


def screen(q, keys, shi, marks, grid, layout):
    nodes, row_ids, roots = layout
    pool = len(row_ids)
    logits = np.empty((len(q),pool))
    for index,(start,size,children,_,_,_) in enumerate(nodes):
        if not children:
            logits[:, start:start+size] = shi[:, row_ids[start:start+size]]
    answer = {}
    pivot = iv.scores(q, keys)[0].max(axis=1)
    normalized_marks = marks[row_ids]
    for name, cap in zip(("packed128","binary64_center_grant"),caps_for(q,nodes),strict=True):
        best = cap.copy()
        for i,node in enumerate(nodes):
            for c in node[2]:
                best[:,c] = np.minimum(best[:,c],best[:,i])
        leaf_idx = [i for i,n in enumerate(nodes) if not n[2]]
        leaves = best[:,leaf_idx]
        assert len(leaf_idx)*LEAF == pool
        actual = logits.reshape(len(q),-1,LEAF).max(axis=-1)
        assert np.all(leaves >= actual)
        spread = leaves-actual
        weights = p.wire.upper_weights(best,pivot)
        home = np.repeat(weights[:,leaf_idx],LEAF,axis=1)
        row_tests = (iv.up(home / iv.down(normalized_marks)) >= grid[:,None]).any(axis=0)
        pivot_tests = (best >= pivot[:,None]).any(axis=0)
        leaf_piv = pivot_tests[leaf_idx]
        mark_low = iv.down(normalized_marks)
        reg_mark = np.array([mark_low[start:start+size].min() for start,size,*_ in nodes])
        live = (iv.up(weights/reg_mark) >= grid[:,None]).any(axis=0)
        todo = list(roots)
        fetched = checked = 0
        while todo:
            i = todo.pop()
            checked += 1
            if pivot_tests[i] or live[i]:
                if nodes[i][2]:
                    todo.extend(nodes[i][2])
                else:
                    fetched += LEAF
        actual_word_count = int(row_tests.sum())
        suffix = (len(keys)-pool)*p.ROW
        answer[name] = dict(envelope_extra_logits_median=float(np.median(spread)),
            envelope_extra_logits_p95=float(np.quantile(spread,.95)), paid_candidate_rows_with_free_individual_marks=actual_word_count,
            K_raw_floor_B=actual_word_count*p.ROW+suffix, pivot_live_leaf_count=int(leaf_piv.sum()),
            granted_minimum_tree_cap_B=checked*p.LINE, atomic_leaf_raw_rows=fetched,
            atomic_leaf_K_B=checked*p.LINE+fetched*p.ROW+suffix, root_records=len(roots),
            all_records=len(nodes), optimistic_index_heap_and_read_map_B=(len(nodes)*p.LINE+row_ids.nbytes))
    return answer


def main():
    global p,iv
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("repo","archive","output"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--offset",type=int,choices=(0,383),required=True)
    args = ap.parse_args()
    sys.path.insert(0,str(args.repo/"artifacts/kv-cache-reuse/rolling-pilots/progressive-prefix"))
    import progressive_rows as p
    import kv_cert_intervals as iv
    assert p.prior.digest(args.archive)==p.prior.TEST_SHA
    off = args.offset
    with np.load(args.archive,allow_pickle=False) as z:
        n = int(z["query_positions"][off])+1
        k = p.prior.decode(z["k"][:n,0])
        q = p.prior.decode(z["q"][off,:4])
    m = (n-64)//p.PAGE*p.PAGE
    starts = p.ref.dyadic_roots(m)
    seed = p.ref.seed_for(("smollm3","pg19",65536,17,0,n-1),0)
    marks = p.ref.ClockForest(starts,seed).complete(m)
    levels = ([39,39,31,38] if off==0 else [32,36,32,43])
    grid = p.GRID[levels].copy()
    for h,level in enumerate(levels):
        while Fraction(float(grid[h]))**4 > Fraction(1, 1 << level):
            grid[h] = np.nextafter(grid[h],0.)
    _, hi = iv.scores(q,k[:m])
    data = {}
    for kind in ("axis","farthest_pair"):
        data[kind] = screen(q,k,hi,marks,grid,tree(k[:m],starts,kind))
        print(off,kind,[(n,d["K_raw_floor_B"],d["atomic_leaf_K_B"]) for n,d in data[kind].items()],flush=True)
    with args.output.open("x") as f:
        json.dump(dict(archive_sha256=p.prior.TEST_SHA,offset=off,pool=m,levels=levels,results=data),f,
                  indent=2,sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
