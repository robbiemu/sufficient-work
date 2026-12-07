"""Transfer the archived half-logit frozen-anchor band screen to the 18 middle endpoints.

The level vector and exact pivot are granted. Expected traffic is for an
independent redraw at that fixed vector. Counts with the primary marks are a
separate feasibility check. The flat packed-list physical layout is favorable
to publication during append, and no adaptive execution time is inferred.
"""
import argparse
import gzip
import math
import json
from pathlib import Path
import sys

import numpy as np

from replay_index import (B,D,GRID,LINE,ROOT,ROW,MODELS,ClockForest,decode,digest_file,
                          dyadic_roots,seed_for,write)
from kv_cert_intervals import _inverse_sqrt_bounds, box_scores, down, exp_bounds, norm_bounds, scores, up
sys.path.insert(0,str(ROOT/"artifacts/kv-lazy-tree/head-specific/native-frontier"))
from bucket_frontier import aligned,cold_boxes,expected_line_reads


def reduce_max(array,inverse,size):
    out = np.full(size,-np.inf)
    np.maximum.at(out,inverse,array)
    return out


def bands(case, raw, out):
    with gzip.open(case,"rt") as f:
        row=json.load(f)["rows"][-1]
    n,m=row["n"],row["m"]
    with np.load(raw,allow_pickle=False) as f:
        k=decode(f["k"][:n,row["group"]])
        h=row["head_count"]
        qs=decode(f["q"][[0,-1],:h])
    levels=row["replicas"][0]["stops"]["entry"]["levels"]
    assert all(j is not None for j in levels)
    q0,q=qs
    score=q @ k.T / math.sqrt(D)
    anchor=q0 @ k[:m].T / math.sqrt(D)
    slo,shi=scores(q,k)
    anchor_hi=scores(q0,k[:m])[1]
    piv=slo.max(1)
    fields=cold_boxes(k[:m],anchor,.5)
    ident=(row["model"],row["workload"],row["nominal"],row["layer"],row["group"],row["position"])
    u=ClockForest(dyadic_roots(m),seed_for(ident,0)).complete(m)
    H=len(levels)
    slot=2*(1<<(H-1).bit_length())
    assert LINE%slot==0
    info={name:dict(props=[],probs=[],member_expected_B=0.,caps_B=0,header_B=0,
                    allocated_lists_B=0,total_buckets=0) for name in ("cold_true","cold_box","live_true")}
    for hh,(codes,inv,counts,lo,hi) in enumerate(fields):
        cap=reduce_max(shi[hh,:m],inv,len(codes))
        old_cap=reduce_max(anchor_hi[hh],inv,len(codes))
        delta=q[hh]-q0[hh]
        derr=np.where(q[hh]==q0[hh],0.,np.maximum(delta-down(delta),up(delta)-delta))
        round_err=norm_bounds(derr[None])[1][0]
        key_norm=norm_bounds(np.maximum(np.abs(lo),np.abs(hi)))[1]
        rad=up(up(round_err*key_norm)*_inverse_sqrt_bounds(D)[1])
        drift=box_scores(delta[None],lo,hi)[1][1][0]
        direct=box_scores(q[hh:hh+1],lo,hi)[1][1][0]
        actual=np.minimum(direct,up(up(old_cap+drift)+rad))
        assert np.all(actual+1e-9 >= cap)
        _,live=np.unique(np.floor(score[hh,:m]/.5).astype(np.int32),return_inverse=True)
        lcount=np.bincount(live)
        lcap=reduce_max(shi[hh,:m],live,len(lcount))
        for tag,idx,c,upper,header in (("cold_true",inv,counts,cap,16),
                                       ("cold_box",inv,counts,actual,528),
                                       ("live_true",live,lcount,lcap,16)):
            rec=info[tag]
            sh=np.minimum(0.,up(upper-piv[hh]))
            cutoff=np.minimum(1.,up(exp_bounds(sh,sh)[1]/GRID[levels[hh]]))
            propensity=np.where(cutoff>=.5,1.,cutoff)[idx]
            rec["props"].append(propensity)
            rec["probs"].append(cutoff[idx])
            rec["member_expected_B"]+=LINE*expected_line_reads(c,cutoff)
            rec["header_B"]+=aligned(len(c)*header)
            rec["caps_B"]+=len(c)*512 if tag=="cold_box" else 0
            rec["allocated_lists_B"]+=int(((4*c+LINE-1)//LINE*LINE).sum())
            rec["total_buckets"]+=len(c)
    for tag,rec in info.items():
        prop=np.array(rec.pop("props"))
        pr=np.array(rec.pop("probs"))
        p=prop.max(0)
        # Each head has its own independent slab proposal stream. Even a
        # discarded proposal needs row identity and an overlap lookup.
        per_line=LINE//slot
        no_event=np.prod(1-prop,axis=0)
        inv_cost=float((1-np.prod(no_event.reshape(-1,per_line),axis=1)).sum()*LINE)
        anchor_B=H*ROW if tag=="cold_box" else 0
        rec.update(inverse_B_per_row=slot,inverse_expected_B=inv_cost,
                   anchor_query_read_B=anchor_B,expected_raw_rows=float(p.sum()),
                   realized_raw_rows=int((u<=p).sum()),realized_smooth_rows=int((u<=pr.max(0)).sum()),
                   heavy_bucket_rows=int((p==1).sum()),
                   realized_raw_plus_tail_B=(int((u<=p).sum())+n-m)*ROW,
                   expected_with_index_B=(p.sum()+n-m)*ROW+anchor_B+rec["header_B"]
                                          +rec["member_expected_B"]+inv_cost,
                   space_B=rec["header_B"]+rec["allocated_lists_B"]+m*slot+anchor_B)
    result=dict(identity=ident,input_sha256=digest_file(raw),source_receipt_sha256=digest_file(case),
                source_sha256=digest_file(Path(__file__)),pool=m,tail=n-m,
                actual_complete_signed_K_B=row["compressed_exact_K"]["signed_lines_B"],
                charged_startup_signed_scan_for_initial_keys_B=None,arms=info)
    # Initial anchor becomes available only after the first query. A retroactive
    # construction of that first pool requires at least a scan of its exact K.
    with gzip.open(case,"rt") as f:
        first=json.load(f)["rows"][0]
    result["charged_startup_signed_scan_for_initial_keys_B"]=first["compressed_exact_K"]["signed_lines_B"]
    write(out,result)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("raw","rows","out"):
        p.add_argument(k,type=Path)
    args=p.parse_args()
    for model,(L,_,_) in MODELS.items():
        layer=(L-1)//2
        for c in sorted((args.rows/model).glob("*/")):
            case=c/f"layer_{layer:02d}.json.gz"
            raw=args.raw/model/c.name/f"layer_{layer:02d}.npz"
            if not case.exists():
                continue
            out=args.out/f"{model}-{c.name}.json.gz"
            if out.exists():
                with gzip.open(out,"rt") as f:
                    prev=json.load(f)
                if prev["source_sha256"]==digest_file(Path(__file__)) and prev["source_receipt_sha256"]==digest_file(case):
                    continue
            bands(case,raw,out)
            print(c.name,model,flush=True)


if __name__=="__main__":
    main()
