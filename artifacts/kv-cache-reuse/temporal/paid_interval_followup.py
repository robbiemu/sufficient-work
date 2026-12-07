#!/usr/bin/env python3
"""Carry previous paid packed score intervals forward without extra suffix reads."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np

import kv_cert_intervals as cert
from replay_kv_decoder_headroom import expand_bf16
from replay_leaf_width import build_index, read_operands, digest
from replay_paired_mass import PackedIndex
from temporal_bound import Snapshot, geometry, positive_scale, residual_interval
from replay_temporal import partition, summarize_scores, use_old, measure, distribution


HERE = Path(__file__).resolve().parent


def opened_lines(row, arm):
    x = np.frombuffer(bytes.fromhex(row["exact_lines"][arm]),np.uint8)
    return np.unpackbits(x,count=row["pool"]//2,bitorder="little").astype(bool)


def with_weights(lo,hi):
    shift = hi.max(axis=-1)
    wlo,whi = cert.exp_bounds(cert.down(lo-shift[:,None]),cert.up(hi-shift[:,None]))
    return None,lo,hi,wlo,whi,shift


def history_sources(q,index,receipt):
    box_lo,box_hi = cert.box_scores(q,index.low,index.high)
    lo,hi = box_lo[0],box_hi[1]
    arms = {"prefix": with_weights(lo,hi)}
    for name in ("sample","joint"):
        paid = opened_lines(receipt,name)
        assert np.all(index.raw <= paid)
        count = 128 * int((paid & ~index.raw).sum())
        assert index.fixed + count + 256*(receipt["n"]-receipt["pool"]) == receipt["key_reads"][name]
        rows = np.repeat(paid,2)
        l,h = lo.copy(),hi.copy()
        if paid.any():
            el,eh = cert.scores(q,index.read(np.flatnonzero(paid)))
            l[:,rows] = np.maximum(l[:,rows],el)
            h[:,rows] = np.minimum(h[:,rows],eh)
        arms[name] = with_weights(l,h)
    return arms


def group_rows(prompt,layer,g,qq,kb,receipts,primary):
    keys = expand_bf16(kb)
    qs = expand_bf16(qq)
    pools = (np.asarray(prompt["query_positions"])+1-64)//128*128
    max_m = int(pools.max())
    abskey = np.abs(keys[:max_m]).max(axis=1)
    perm, _ = build_index(keys[:max_m])
    for m in set(pools):
        old_perm, _ = build_index(keys[:m])
        assert np.array_equal(perm[:m],old_perm)
    choices = [
        ("chronological_seals", np.arange(max_m), 128),
        ("spatial", perm, 32),
        ("spatial", perm, 1024),
        ("spatial", perm, 16384),
    ]
    geo_all = {
        (label,w):geometry(keys[order[:max_m//w*w]].reshape(-1,w,128))
        for label,order,w in choices
    }
    state, prior, rec = {}, -1, None
    for j in primary:
        q, m = qs[j], int(pools[j])
        if rec is None or rec.reader.n != m:
            rec = PackedIndex(kb[:m])
        receipt = receipts[prompt["id"],layer,g,j]
        assert receipt["pool"] == m and receipt["offset"] == j
        dense = summarize_scores(q,keys[:m],abskey[:m])
        curr_profiles = history_sources(q,rec,receipt)
        for label,order,w in choices:
            nblocks = m//w
            geo = geo_all[label,w]
            geo = type(geo)(geo.centers[:nblocks],geo.radius[:nblocks],geo.block_radii[:nblocks])
            snap, true_max, true_logmean = partition(dense,order[:m],w,True)
            lo,hi = residual_interval(q,np.zeros_like(q),geo)
            static = Snapshot(hi,lo,hi.copy())
            row = dict(
                prompt=prompt["id"], workload=prompt["workload"],layer=layer,group=g,
                layout=label,width=w,offset=j,pool=m,prior=prior,
                static=measure(static,static,true_max,true_logmean),
            )
            if prior >= 0:
                scale = positive_scale(q,qs[prior])
                k = int(pools[prior]//w)
                assert order[:k*w].max() < pools[prior]
                for arm, old in state[label,w].items():
                    moved, _ = use_old(old,static,geo,q,qs[prior],k,scale,False)
                    row[arm] = measure(moved,static,true_max,true_logmean)
                    row[arm]["prior_logmean_interval_width"] = distribution(old.mean_hi-old.mean_lo)
            state[label,w] = {k:partition(o,order[:m],w,False) for k,o in curr_profiles.items()}
            state[label,w]["oracle_prior"] = snap
            yield row
        prior = j


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ("captures","manifest","paid","output"):
        ap.add_argument(k,type=Path)
    a=ap.parse_args()
    meta=json.loads(a.manifest.read_bytes())
    paid=json.load(gzip.open(a.paid,"rt"))
    assert paid["sha256"]["manifest"]==digest(a.manifest)
    lookup={(r["prompt"],r["layer"],r["group"],r["offset"]):r for r in paid["rows"]}
    out=[]
    n_prompts={r[0] for r in lookup}
    for p in meta["prompts"]:
        if p["id"] not in n_prompts:
            continue
        for file,dig in p["layer_file_sha256"].items():
            layer=int(Path(file).stem.split("_")[-1])
            q,k,_=read_operands(a.captures,p,file,dig)
            for g in range(2):
                out.extend(group_rows(p,layer,g,q[:,6*g:6*(g+1)],k[:,g],lookup,meta["primary_offsets"]))
                print(p["id"],layer,g,flush=True)
    result=dict(
        rows=out,
        status="Uses latest previously paid packed prefixes, with optional exactly paid suffix refinement. No extra key payload is needed to build the old profile conditional on those paid linear scans. The exact prior oracle is excluded from that claim.",
        profile_bytes=dict(per_region=72,directions_and_pos_per_version=1544),
        sha256=dict(source=digest(Path(__file__)),manifest=digest(a.manifest),paid=digest(a.paid),
                    temporal=digest(HERE/"replay_temporal.py"),bounds=digest(HERE/"temporal_bound.py")),
    )
    with a.output.open("wb") as f:
        with gzip.GzipFile(filename="",mode="wb",fileobj=f,mtime=0) as writer:
            writer.write(json.dumps(result,sort_keys=True,separators=(",", ":"),allow_nan=False).encode())


if __name__=="__main__":
    main()
