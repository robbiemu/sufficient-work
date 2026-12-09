#!/usr/bin/env python3
"""Screen query-independent upper caps from clustered projected cell centers."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from hybrid_parent import assess, T_CHOICES


def member_order(values, size):
    if len(values) == size:
        return np.arange(size)
    split = values.var(axis=0).argmax()
    order = np.argsort(values[:,split],kind="stable")
    mid = len(order)//2
    return np.concatenate((order[:mid][member_order(values[order[:mid]],size)],
                           order[mid:][member_order(values[order[mid:]],size)]))


def centers(values, lo, hi, widths, depth, size, group_dim, partition, phys, iv):
    page,dim=values.shape
    unit=1<<(phys.K_SHIFT+phys.B_SHIFT-phys.RAIL_SHIFT)
    scale=1 << widths
    span=(hi.astype("i8")-lo)*unit
    by_axis=(values-values[0])*(scale/np.maximum(span,1))
    order=member_order(by_axis,size) if partition=="projected" else np.arange(page)
    subsets=values[order].reshape(-1,size,dim)
    mean=subsets.mean(axis=1)
    cells=np.clip(np.floor((mean-lo*float(unit))*scale/np.maximum(span,1)),0,scale-1).astype("i8")
    left,right=phys.interval(cells,lo,hi,widths,depth)
    midpoint=left+right
    offset=phys.K_SHIFT+phys.B_SHIFT-phys.RAIL_SHIFT-depth-1
    assert offset>=0
    diff=subsets-(midpoint<<offset)[:,None,:]
    assert int(np.abs(diff).max())<1<<53
    delta=np.ldexp(diff.astype("f8"),-(phys.K_SHIFT+phys.B_SHIFT))
    norms=iv.norm_bounds(delta.reshape(len(subsets),size,-1,group_dim))[1].max(axis=1)
    radii=phys.prior.outward_half(norms,True)
    assert np.isfinite(radii).all() and np.all(radii>=norms)
    return midpoint,radii.astype("f8")


def screen(phys, side, x, iv, size, group_dim, partition):
    rec=side.records
    cap=np.empty((len(side.coeff),len(x)))
    dual=np.ldexp(side.coeff.astype("f8"),-phys.COEF_SHIFT)
    qnorm=iv.norm_bounds(dual.reshape(len(dual),-1,group_dim))[1]
    for j,(page,rail) in enumerate(zip(x,side.page,strict=True)):
        c,r=centers(page,rail["lo"],rail["hi"],rec.widths,rec.depth,size,group_dim,partition,phys,iv)
        dot=side.coeff@c.T
        assert int(np.abs(dot).max())<1<<53
        score=np.ldexp(dot.astype("f8"),-(phys.COEF_SHIFT+phys.RAIL_SHIFT+rec.depth+1))
        penalty=iv.positive_sum_bounds(iv.up(qnorm[:,None,:]*r[None,:,:]))[1]
        cap[:,j]=phys.score_upper(iv.up(iv.up(score+penalty)+side.tiny[:,None])).max(axis=1)
    region_B=(rec.per_row+2*(128//group_dim))*(phys.wire.PAGE//size)
    return np.minimum(side.pages,cap),region_B


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("raw","row_packet","region_caps","out"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    sys.path.insert(0,str(a.row_packet))
    import physical_rows as phys
    import kv_cert_intervals as iv

    src_path=a.raw/"pg19-65536/layer_17.npz"
    basis,bits=phys.train(a.raw,"external-ends",256)
    pub=phys.Records(basis,bits)
    data=[]
    with np.load(a.region_caps,allow_pickle=False) as grant:
        for writer,q,k,v,src,native,split,directed,seals in phys.prepared(src_path):
            for seal in seals[len(pub.history):]:
                pub.write(k[pub.m:seal["pool"]])
            side=phys.Reader(pub,q)
            m,n,off=src["m"],src["n"],src["offset"]
            decoded=phys.prior.decode(k)
            live=q@decoded.T/math.sqrt(128)
            projected=phys.exact_matmul(phys.grid(decoded[:m],phys.K_SHIFT),basis.T)
            packs=projected.reshape(-1,phys.wire.PAGE,128)
            rows=np.transpose(np.stack([side.block(j)[0] for j in range(m//phys.wire.LEAF)]),(1,0,2)).reshape(4,m)
            pivot,tau,mark=tuple(grant[f"{field}_{off}"] for field in ("pivot","tau","marks"))
            observed=(np.exp(live[:,:m]-live.max(axis=1,keepdims=True))>=tau[:,None]*mark).any(axis=0)
            truth=live[:,:m].reshape(4,-1,phys.wire.PAGE).max(axis=2)
            den=np.exp(live-pivot[:,None]).sum(1)
            panel=[]
            for kind in ("chronological","projected"):
                for size in (8,16,32):
                    for group in (4,8,16,32,128):
                        caps,record=screen(phys,side,packs,iv,size,group,kind)
                        assert (caps>=truth).all()
                        for t in T_CHOICES:
                            trial=assess(caps,rows,live[:,:m],mark,pivot,tau,observed,t,phys.wire.PAGE,n-m,
                                         split["paid_K_B"])
                            region_B=side.page_B+phys.align(record*len(caps[0]))
                            paid=split["paid_K_B"]-trial["headroom_before_all_coarse_B"]+region_B
                            trial["actual_ordinary_unopened_fraction"]=(np.asarray(trial["actual_ordinary_unopened_fraction"])/den).tolist()
                            panel.append(trial | dict(kind=kind,cluster_rows=size,coords_per_radius=group,
                                                      coarse_stream_B=region_B,raw_K_B=paid,
                                                      logit_slack=np.quantile(caps-truth,[.5,.95]).tolist()))
                best=min((z for z in panel if z["kind"]==kind),key=lambda z:z["raw_K_B"])
                print(off,kind,{name:best[name] for name in ("t","coarse_reached","raw_K_B","coarse_stream_B",
                                                             "cluster_rows","coords_per_radius","logit_slack")},flush=True)
            data.append(dict(offset=off,split_K_B=split["paid_K_B"],panel=panel))
    with a.out.open("x") as f:
        json.dump(dict(results=data,capture_sha256=phys.prior.TEST_SHA,
                       cutoff_params_sha256=phys.prior.digest(a.region_caps),
                       scope="directed region center-and-radius model; terminal pivot, marks and stops granted; coarse pages all priced"),
                  f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
