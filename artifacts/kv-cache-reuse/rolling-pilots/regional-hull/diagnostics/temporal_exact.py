#!/usr/bin/env python3
"""Terminal native shared-mark screen of causal rephased residual caps."""

import argparse
import json
import hashlib
import math
from pathlib import Path
import sys

import numpy as np

from temporal_profile import align,raw_bf16,PAGE,ROW,LINE,PILOT_SHA
from phase_reuse import rotate


T_VALUES=(1/64,1/32,1/16,1/8)
WIDTHS=(16,32,64,128,256)


def build_basis(a,frequency,position,local_keys):
    deviations=[]
    for length in (16384,32768,65536):
        path=a.raw/f"ruler-{length}"/"layer_17.npz"
        with np.load(path,allow_pickle=False) as z:
            canonical=rotate(raw_bf16(z["q"][:,:4]),(position-z["query_positions"])[:,None,None],frequency)
        for lag in (2,4,8,16,32):
            deviations.append((canonical[lag:]-canonical[:-lag]).reshape(-1,128))
    sample=np.concatenate(deviations)
    val,axes=np.linalg.eigh(sample.T@sample/len(sample))
    axes=axes[:,::-1].copy()
    decay=np.maximum(val[::-1],1.e-10)
    projected=local_keys@axes
    v=np.maximum(projected.var(0),1.e-10)
    scale=(decay/v)**.25
    return axes*scale,(axes/scale)


def groups(a,b,width,m,n,pivot,tau,u):
    m0=a.shape[-1]
    sizes=np.diff(np.r_[np.arange(0,m0,width),m0])
    starts=np.arange(0,m0,width)
    cap=np.maximum.reduceat(a,starts,axis=1)+b
    score_bound=a+np.repeat(b,sizes,axis=1)
    # Upper-rounded stored per-head anchor scores are included in a.
    exact=(pivot[:,None] + np.log(tau[:,None]) + np.log(u[None,:m0]))
    valid=(score_bound>=exact-1.e-11).any(axis=0)
    piv=(score_bound>=pivot[:,None]-1.e-11).any(axis=0)
    for t in T_VALUES:
        active=(cap>=pivot[:,None]+np.log(tau[:,None]*t)-1.e-11).any(axis=0)
        read_old=np.repeat(active,sizes)
        low=u[:m0]<=t
        bought=read_old & (valid | piv) | (~read_old & low)
        # An inactive region is below the pivot because t*tau<1.
        assert np.all(read_old | ~piv)
        totals=(int(bought.sum())+n-m0)*ROW
        old_lookup=align(8*int(read_old.sum()))
        yield dict(t=t,regions=len(starts),reached_regions=int(active.sum()),old_scores_B=old_lookup,
                   exact_pool_rows=int(bought.sum()),direct_raw_K_B=totals,
                   paid_key_before_parent_records_B=totals+old_lookup)


def region_terms(key,delta,m,width,axes,dual,components):
    # Nominal regional math prior to paying the serialized center or norms.
    # Each group norm is the maximum distance to the same region centroid.
    px=key[:m]@axes
    dq=delta@dual
    groups=128//components
    accum=[]
    for start in range(0,m,width):
        block=px[start:start+width]
        center=block.mean(0)
        distances=np.linalg.norm((block-center).reshape(len(block),groups,components),axis=2).max(0)
        proto=dq@center
        accum.append(proto+np.linalg.norm(dq.reshape(4,groups,components),axis=2)@distances)
    return np.stack(accum,axis=1)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","raw","config","out"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    packet=a.repo/"artifacts/kv-cache-reuse/rolling-pilots"
    sys.path.insert(0,str(packet/"progressive-prefix"))
    import progressive_rows as p

    path=a.raw/"pg19-65536/layer_17.npz"
    cfg=json.loads(a.config.read_bytes())
    sha=hashlib.file_digest(path.open("rb"),"sha256").hexdigest()
    pin=json.loads(path.with_name("manifest.json").read_bytes())
    assert sha==PILOT_SHA and hashlib.sha256(a.config.read_bytes()).hexdigest()==pin["checkpoint_sha256"]["config.json"]
    assert cfg["no_rope_layers"][17] and cfg["rope_scaling"] is None
    frequency=(np.float32(1.)/np.float32(cfg["rope_theta"])**(np.arange(0,128,2,dtype="f4")/128)).astype("f8")
    with np.load(path,allow_pickle=False) as z:
        k=raw_bf16(z["k"][:,0])
        q=raw_bf16(z["q"][:,:4])/np.sqrt(128)
        pos=z["query_positions"].astype(int)
    pool=(pos+1-64)//PAGE*PAGE
    local=k[:pool[0]]
    centered=local-local.mean(axis=0)
    cov=centered.T@centered/len(centered)
    ledger=json.loads((packet/"bound-slack/ladder/ladder-pg19-v2.json").read_bytes())
    ref=next(x for x in ledger["cases"] if x["case"]=="smollm3-pg19-65536")["rows"][-1]
    assert ref["offset"]==383
    off=383
    m,n=ref["pool"],ref["visible"]
    tau=np.exp2(-np.asarray(ref["stops"])/4)
    seed=p.ref.seed_for(("smollm3","pg19",65536,17,0,n-1),0)
    u=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
    live=q[off]@k[:n].T
    pivot=live.max(1)
    assert np.array_equal(np.r_[0,np.arange(m,n)][(live[:,np.r_[0,np.arange(m,n)]]).argmax(1)],
                          live.argmax(1))
    axes,dual=build_basis(a,frequency,pos[off],local)
    eye=np.eye(128)
    arms=[]
    for anchor in (255,319,351,367,375,379,381,382):
        m0=int(pool[anchor])
        for name,base in (("unaligned",q[anchor]),("rephased",rotate(q[anchor],int(pos[off]-pos[anchor]),frequency))):
            alpha=np.clip((base@cov*q[off]).sum(1)/(base@cov*base).sum(1),.25,4.)
            approx=alpha[:,None]*base
            delta=q[off]-approx
            old_score=approx@k[:m0].T
            h=old_score.astype("<f2")
            old_up=np.where(h.astype("f8")<old_score,np.nextafter(h,np.float16(np.inf)),h).astype("f8")
            residual=live[:,:m0]-old_score
            for width in WIDTHS:
                exact=np.maximum.reduceat(residual,np.arange(0,m0,width),axis=1)
                cases=[("true_residual",exact,32)]
                for size in (8,16,32,128):
                    b=region_terms(k,delta,m0,width,axes,dual,size)
                    cases.append((f"residual_frame_{size}",b,32+4*128+2*(128//size)))
                for recipe,b,meta in cases:
                    assert np.all(b >= exact-1.e-9)
                    for z in groups(old_up,b,width,m,n,pivot,tau,u):
                        header=align(meta*z["regions"])+(0 if recipe=="true_residual" else 33792)
                        full=z["paid_key_before_parent_records_B"]+header
                        arms.append(dict(old_offset=anchor,method=name,width=width,recipe=recipe,
                                         region_meta_B=header,K_B=full,**z))
    arms.sort(key=lambda z:z["K_B"])
    for g in ("true_residual","residual_frame_8","residual_frame_16","residual_frame_32","residual_frame_128"):
        print(next(z for z in arms if z["recipe"]==g),flush=True)
    with a.out.open("x") as f:
        json.dump(dict(results=arms,capture=sha,split_K_B=ref["split"]["query_K_B"],
                       note="Completed tape and attained stop levels granted; earlier score manufacture and cold anchor read unpriced. Live residual cap arms use nominal region support math with a physical-size record budget."),
                  f,sort_keys=True,indent=2,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
