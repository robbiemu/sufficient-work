#!/usr/bin/env python3
"""Price mark-independent high-weight selectors under a true total-mass grant."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np


def agnostic_basis_part(keys, scope, width):
    """Balanced blocks using only coordinates known at publication."""
    def part(ids):
        if len(ids) <= width:
            return [ids]
        sample = keys[ids,:scope]
        # Median splits in the highest-variance native projected coordinate.
        pivot = sample.var(axis=0).argmax()
        ordered = ids[np.argsort(sample[:,pivot],kind="stable")]
        mid = len(ids)//2
        return part(ordered[:mid])+part(ordered[mid:])
    return part(np.arange(len(keys)))


def codes(values, cold, bits):
    levels = 1 << bits
    table, encoded = [],[]
    for col in values.T:
        x = col[:cold]
        mean = np.quantile(x,(np.arange(levels)+.5)/levels)
        for _ in range(15):
            y = np.searchsorted((mean[:-1]+mean[1:])*.5,x)
            cnt = np.bincount(y,minlength=levels)
            mean = np.divide(np.bincount(y,weights=x,minlength=levels),cnt,out=mean.copy(),where=cnt>0)
        # Actual binary16 codebook, including rounding of the means.
        mean = mean.astype("<f2")
        assert np.all(np.diff(mean)>=0)
        midpoints=(mean[:-1].astype("f8")+mean[1:].astype("f8"))*.5
        table.append(mean)
        encoded.append(np.searchsorted(midpoints,col))
    return np.asarray(table),np.asarray(encoded,dtype=np.uint8).T


def packing(row, bits):
    assert row.shape[1]*bits % 8 == 0
    positions = np.arange(bits,dtype=np.uint8)
    b = (row[:,:,None] >> positions)&1
    word = np.packbits(b.reshape(len(row),-1),axis=1,bitorder="little")
    recovered = np.unpackbits(word,axis=1,bitorder="little").reshape(*row.shape,bits)
    assert np.array_equal(row,(recovered << positions).sum(2))
    return word


def ranks(logits):
    shifted = np.exp(logits-logits.max(axis=1,keepdims=True))
    return np.argsort(-(shifted/shifted.sum(axis=1,keepdims=True)).max(axis=0),kind="stable")


def raw_profile(ids, observed, pivot, n, m, cost):
    # All costs include suffix and assume the reader retains raw reveals.
    retained_mask = np.zeros(m,dtype=bool)
    retained_mask[ids] = True
    return dict(rows=len(ids),selector_B=int(cost),paid_K_B=int(cost)+(len(ids)+n-m)*256,
                observed_ordinary_unopened_fraction=(observed[:,:m][:,~retained_mask].sum(axis=1)/observed.sum(axis=1)).tolist(),
                exact_pivot_in_selected=all(row>=m or retained_mask[row] for row in pivot))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("repo","archive","frame","out"):
        ap.add_argument(name,type=Path)
    args=ap.parse_args()
    root=args.repo/"artifacts/kv-cache-reuse/rolling-pilots"
    sys.path[:0]=[str(root/"progressive-prefix"),str(args.repo/"scripts")]
    import progressive_rows as p
    assert p.prior.digest(args.archive)==p.prior.TEST_SHA
    ledger=json.loads((root/"bound-slack/ladder/ladder-pg19-v2.json").read_bytes())
    panel=next(c["rows"] for c in ledger["cases"] if c["nominal"]==65536)
    frame=np.fromfile(args.frame,dtype="<i2").reshape(128,64)
    with np.load(args.archive,allow_pickle=False) as raw:
        q=p.prior.decode(raw["q"][[0,383],:4])
        all_k=p.prior.decode(raw["k"][:,0])
        positions=raw["query_positions"]
    sealed=[z["pool"] for z in panel]
    data=[dict(offset=z["offset"],split_K_B=z["split"]["query_K_B"],panel=[]) for z in panel]
    scores=[query@all_k[:positions[z["offset"]]+1].T/math.sqrt(128) for query,z in zip(q,panel,strict=True)]
    truth=[np.exp(a-a.max(axis=1,keepdims=True)) for a in scores]
    for r in (16,32,48,64):
        a=frame[:,:r].astype("f8")/2**14
        projected=all_k[:sealed[-1]]@a
        dual=(q@a)@np.linalg.inv(a.T@a)/math.sqrt(128)
        for bits in (2,3,4):
            table, levels=codes(projected,sealed[0],bits)
            stored=packing(levels,bits)
            represented=table[np.arange(r),levels].astype("f8")
            for i,m in enumerate(sealed):
                n=scores[i].shape[1]
                order=ranks(dual[i]@represented[:m].T)
                cost=sum(p.ceil_line(b) for b in (128*r*2,table.nbytes,stored[:m].nbytes,128))
                raw_count=(data[i]["split_K_B"]-cost)//p.ROW-(n-m)-1
                if raw_count<1:
                    continue
                z=raw_profile(order[:raw_count],truth[i],scores[i].argmax(axis=1),n,m,cost)
                data[i]["panel"].append(z | dict(kind="flat",rank=r,bits=bits,fixed_rank_first=True))
        for block_size in (128,256,512):
            # Two separately sealed runs. Adding the 384-row second run does
            # not change storage or addresses in the cold run.
            groups=agnostic_basis_part(projected[:sealed[0]],r,block_size)
            groups_end=groups+[g+sealed[0] for g in agnostic_basis_part(projected[sealed[0]:],r,block_size)]
            for i,m in enumerate(sealed):
                groups_i=groups if i==0 else groups_end
                lens=np.asarray([len(g) for g in groups_i])
                starts=np.r_[0,np.cumsum(lens)[:-1]]
                n=scores[i].shape[1]
                score=dual[i]@projected[:m].T
                perm=np.concatenate(groups_i)
                mean=np.asarray([projected[g].mean(0) for g in groups_i]).astype("<f2").astype("f8")
                var=np.asarray([projected[g].var(0) for g in groups_i]).astype("<f2").astype("f8")
                approximate=dual[i]@mean.T+np.log(lens)
                projected_live=score[:,perm]
                pu=projected_live.max(axis=1,keepdims=True)
                true_live=scores[i][:,perm]
                tu=true_live.max(axis=1,keepdims=True)
                # Compare heuristic directory ranking to two grant controls.
                priors=dict(center=approximate,diag_normal=approximate+.5*((dual[i]**2)@var.T),
                            projected_sum=np.log(np.add.reduceat(np.exp(projected_live-pu),starts,axis=1)),
                            true_sum=np.log(np.add.reduceat(np.exp(true_live-tu),starts,axis=1)))
                for recipe,prior in priors.items():
                    cost=p.ceil_line(128*r*2)+(len(groups_i)+1)*p.ceil_line(4*r+16)
                    k_cap=data[i]["split_K_B"]-(n-m)*p.ROW
                    ordered=ranks(prior)
                    running=cost
                    touched=[]
                    for g in ordered:
                        row_bytes=lens[g]*p.ROW
                        pointer_bytes=p.ceil_line(lens[g]*4)
                        if running+row_bytes+pointer_bytes>=k_cap:
                            continue
                        running+=row_bytes+pointer_bytes
                        touched.append(g)
                    ids=np.concatenate([groups_i[g] for g in touched])
                    selector_B=running-len(ids)*p.ROW
                    z=raw_profile(ids,truth[i],scores[i].argmax(axis=1),n,m,selector_B)
                    data[i]["panel"].append(z | dict(kind="groups",rank=r,width_cap=block_size,
                                                      visits=len(touched),regions=len(groups_i),recipe=recipe))
    with args.out.open("x") as stream:
        json.dump(dict(results=data,archive_sha256=p.prior.TEST_SHA,frame_sha256=p.prior.digest(args.frame),
                       basis_band="phase-band 128x64 at scale 2^-14",
                       omitted_mass_state="dense verifier only; publisher of true mass not charged",
                       row_rank_scratch_assumption="flat arm scans all projected codes; grouped arms scan only regional centroids"),
                  stream,indent=2,sort_keys=True,allow_nan=False)
        stream.write("\n")
    for endpoint in data:
        for kind in ("flat","groups"):
            winning=[z for z in endpoint["panel"] if z["kind"]==kind and z["exact_pivot_in_selected"]]
            winning.sort(key=lambda z:max(z["observed_ordinary_unopened_fraction"]))
            print(endpoint["offset"],kind,winning[:3],flush=True)


if __name__=="__main__":
    main()
