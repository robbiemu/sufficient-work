#!/usr/bin/env python3
"""Grant rephased or mixed causal anchor scores and charge the reached keys."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from temporal_profile import CAP_LOG, PAGE, LINE, ROW, PILOT_SHA, align, raw_bf16


EPS=1.e-10


def rotate(x,delta,freq):
    a,b=np.split(x,2,axis=-1)
    c,s=np.cos(delta*freq),np.sin(delta*freq)
    return np.concatenate((c*a-s*b,s*a+c*b),axis=-1)


def representatives(old,live,order,shape,n,m,anchor_fields,extra_ids):
    # The old and residual maxima are deliberately granted. Test just the
    # number of row scores and raw filters that can be afforded with them.
    order=np.asarray(order)
    ar,truth=old[:,order],live[:,order]
    starts=np.arange(0,m,shape)
    dx=truth-ar
    dx_max=np.maximum.reduceat(dx,starts,axis=1)
    prior_max=np.maximum.reduceat(ar,starts,axis=1)
    cap=prior_max+dx_max
    opened=(cap>=CAP_LOG-EPS).any(0)
    lens=np.diff(np.r_[starts,m])
    touched=np.repeat(opened,lens)
    values=(ar+np.repeat(dx_max,lens,axis=1)>=CAP_LOG-EPS).any(0)
    current=(truth>=CAP_LOG).any(0)
    assert np.all(~current | values) and np.all(~values | touched)
    # Per head, two-byte stored score for each selected anchor column.
    metas=align(32*len(starts))
    payload=align(int(touched.sum())*(8*anchor_fields+extra_ids))
    raw_B=(int(values.sum())+n-m)*ROW
    return dict(reached_regions=int(opened.sum()),regions=len(starts),open_rows=int(touched.sum()),
                possible_rows=int(values.sum()),raw_K_B=raw_B,lookup_B=metas+payload,
                selective_raw_and_lookup_K_B=raw_B+metas+payload,
                true_shape_raw_K_B=(int(current.sum())+n-m)*ROW)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("archive","config","out"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    digest=hashlib.file_digest(a.archive.open("rb"),"sha256").hexdigest()
    manifest=json.loads(a.archive.with_name("manifest.json").read_bytes())
    cfg=json.loads(a.config.read_bytes())
    assert digest==PILOT_SHA and hashlib.sha256(a.config.read_bytes()).hexdigest()==manifest["checkpoint_sha256"]["config.json"]
    assert cfg["no_rope_layers"][17] and cfg["rope_scaling"] is None
    frequency=(np.float32(1.)/np.float32(cfg["rope_theta"])**(np.arange(0,128,2,dtype="f4")/128)).astype("f8")
    with np.load(a.archive,allow_pickle=False) as z:
        k=raw_bf16(z["k"][:,0])
        q=raw_bf16(z["q"][:,:4])
        pos=z["query_positions"].astype(int)
    pools=(pos+1-64)//PAGE*PAGE
    q=q/np.sqrt(128)
    # Global K metric uses only K words available at initial publication.
    # Later keys are used by the oracle, never to pick combination weights.
    train=k[:pools[0]]
    kc=train-train.mean(axis=0)
    cov=(kc.T@kc)/len(kc)
    raw_cases=[]
    for off in (32,96,126,127,128,224,254,255,256,320,352,382,383):
        n=int(pos[off])+1
        live=q[off]@k[:n].T
        live=live-live.max(1,keepdims=True)
        target=q[off]
        recipes=[]
        for lag in (1,2,4,8,16,32,64):
            prior=off-lag
            if prior<0:
                continue
            old=q[prior]
            for name,anchor in (("old",old),("phase",rotate(old,int(pos[off]-pos[prior]),frequency))):
                alpha=np.clip((anchor@cov*target).sum(1)/(anchor@cov*anchor).sum(1),.25,4.)
                recipes.append((name,[prior],alpha[:,None]*anchor,1))
        for count in (2,4,8):
            recent=list(range(off-count,off))
            stripe=list(range(off-16*count,off,16))
            for name,anchors in (("recent_mix",recent),("spaced_mix",stripe)):
                if anchors[0]<0:
                    continue
                b=np.swapaxes(q[anchors],0,1)
                coeff=np.asarray([np.linalg.lstsq(x@cov@x.T,x@cov@y,rcond=1.e-12)[0]
                                   for x,y in zip(b,target,strict=True)])
                anchor=np.einsum("hi,hid->hd",coeff,b)
                recipes.append((name,anchors,anchor,count))
        cases=[]
        for name,anchor_offsets,anchor,count in recipes:
            m=int(pools[anchor_offsets[0]])
            a_raw=anchor@k[:m].T
            # Common head-wise scale just centers the requested cut.
            a_raw=a_raw-a_raw.max(1,keepdims=True)
            rmse=np.sqrt(np.mean(((target-anchor)@k[:m].T)**2,axis=1)).tolist()
            for shape in (16,32,64,128,256):
                plain=np.arange(m)
                base=representatives(a_raw,live[:,:m],plain,shape,n,m,count,0)
                # Give independent anchor-ordering within each chronological
                # 128-row physical region. It can improve support but any
                # sidecar which gathers IDs now needs a pointer.
                maskwidth=max(128,shape)
                pieces=[]
                values=a_raw.max(axis=0)
                for start in range(0,m,maskwidth):
                    picks=plain[start:min(start+maskwidth,m)]
                    pieces.append(picks[np.argsort(-values[picks],kind="stable")])
                order=np.concatenate(pieces)
                with_block_order=representatives(a_raw,live[:,:m],order,shape,n,m,count,2)
                cases.append(dict(recipe=name,anchors=anchor_offsets,
                                  width=shape,nominal_dot_rmse=rmse,chrono=base,within_page_rank=with_block_order))
        raw_cases.append(dict(offset=off,cases=cases))
        best=sorted(cases,key=lambda z:z["chrono"]["selective_raw_and_lookup_K_B"])
        print(off, [(z["recipe"],z["anchors"],z["width"],z["chrono"]["selective_raw_and_lookup_K_B"])
                    for z in best[:3]],flush=True)
    with a.out.open("x") as f:
        json.dump(dict(results=raw_cases,archive_sha256=digest,config_sha256=manifest["checkpoint_sha256"]["config.json"],
                       scope="Causal prior query directions; old scores and true target residual support are granted. All fixed-width blocks are considered."),
                  f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
