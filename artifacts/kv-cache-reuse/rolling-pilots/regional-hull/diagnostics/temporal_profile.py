#!/usr/bin/env python3
"""Upper-bound and high-set reuse controls on a causal 384-call native trajectory."""

import argparse
import hashlib
import json
from functools import lru_cache
from pathlib import Path

import numpy as np


CAP_LOG = np.log(2.**-18)
PAGE=128
ROW=256
LINE=128
TICKS=(0,1,2,3,4,8,16,24,32,48,64,96,126,127,128,144,192,224,
       254,255,256,288,320,352,378,379,380,381,382,383)
LAGS=(1,2,4,8,16,32,64,128)
WIDTH=(128,256,512)
PILOT_SHA="539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495"


def raw_bf16(x):
    return (x.astype("<u4")<<16).view("<f4").astype("f8")


def align(n):
    return -(-int(n)//LINE)*LINE


def grid(x):
    # Exact enlarged dyadic lattice for in-range native BF16 data. No
    # conversion in the phase diagnostic below assumes new q remains BF16.
    e=int(np.frexp(np.abs(x[x!=0.]))[1].min())-8
    a=np.ldexp(x,-e)
    assert (np.abs(a)<2**63).all()
    i=a.astype("i8")
    assert np.array_equal(a,i)
    bits=int(np.bitwise_or.reduce(np.abs(i).ravel()))
    step=(bits&-bits).bit_length()-1
    return i>>step,e+step


def check_scores(q,k,score):
    # Verify the two endpoint dotted arrays against native exact integers.
    qq,qe=grid(q[[0,-1]])
    kk,ke=grid(k)
    assert 128*int(np.abs(qq).max())*int(np.abs(kk).max())<2**63
    actual=np.ldexp((qq@kk.T).astype("f8"),qe+ke)/np.sqrt(128)
    assert np.max(np.abs(actual-score[[0,-1]])) <1.e-10


def test_layout(old,live,positions,scale,order,width,reveal_extra):
    m=old.shape[-1]
    old=old[:,order]
    live=live[:,order]
    starts=np.arange(0,m,width)
    xl=scale[:,None]*old
    drift=live-xl
    top=np.maximum.reduceat(xl,starts,axis=1)
    drift_top=np.maximum.reduceat(drift,starts,axis=1)
    cap=top+drift_top
    length=np.diff(np.r_[starts,m])
    reach=(cap>=CAP_LOG).any(axis=0)
    actual=(live>=CAP_LOG).any(axis=0)
    upper=(xl+np.repeat(drift_top,length,axis=1)>=CAP_LOG).any(axis=0)
    row_any=np.repeat(reach,length)
    assert np.all(~actual | upper) and np.all(~upper | row_any)
    # Grant exact anchor scores and residual upper supports. Price one
    # coalesced four-head 2-byte previous-score field for each reached row,
    # a 2-byte rank-to-native pointer in the shuffled layout, and metadata.
    elems=int(row_any.sum())
    pointers_B=0 if order is positions else align(2*elems)
    logical_B=align(len(starts)*32)+align(8*elems)+pointers_B
    rows_now=int(upper.sum())+reveal_extra
    # The ideal fine-row cap arm still buys original accurate scores for
    # every current qualifying row before audit. Reports raw-K only.
    ideal_K=(int(actual.sum())+reveal_extra)*ROW+align(32*len(starts))
    return dict(width=width,regions=len(starts),reached_regions=int(reach.sum()),
                reached_regions_rows=elems,bought_rows_including_suffix=rows_now,
                pointed_high_list_rows=int(upper.sum()),split_cost_proxy_B=logical_B+rows_now*ROW,
                exact_current_grant_price_B=ideal_K,anchor_score_and_pointer_B=logical_B,
                actual_high_in_anchor_rows=int(actual.sum()),
                residual_max_percentiles=np.quantile(drift_top,[.5,.9,.99]).tolist())


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive",type=Path)
    ap.add_argument("out",type=Path)
    a=ap.parse_args()
    digest=hashlib.file_digest(a.archive.open("rb"),"sha256").hexdigest()
    assert digest==PILOT_SHA and __debug__
    with np.load(a.archive,allow_pickle=False) as z:
        k=raw_bf16(z["k"][:,0]); q=raw_bf16(z["q"][:,:4])
        pos=z["query_positions"].astype(int)
        assert len(q)==384 and np.array_equal(pos,np.arange(pos[0],pos[0]+len(q)))
    # This is the dense, post-hoc research oracle. Quoted byte models
    # price only explicitly described lookup or candidate representations.
    score=q@k.T/np.sqrt(128)
    check_scores(q,k,score)
    pools=((pos+1-64)//PAGE)*PAGE
    pivot=np.asarray([s[:,:i+1].max(1) for s,i in zip(score,pos,strict=True)])
    scale_score=score-pivot[:,:,None]
    winners=[s[:,:i+1].argmax(axis=1) for s,i in zip(score,pos,strict=True)]
    high=(scale_score>=CAP_LOG).any(axis=1)
    @lru_cache(maxsize=16)
    def score_rank(off,m):
        return np.argsort(-scale_score[off,:,:m].max(axis=0),kind="stable")
    ndata=[]
    for off in range(len(q)):
        m=int(pools[off])
        true_high=int(high[off,:m].sum())
        row0=np.r_[0,np.arange(m,pos[off]+1)]
        new=dict(offset=off,pool=m,visible=int(pos[off])+1,
                 true_high_count=true_high,pivots=winners[off].tolist(),
                 row0_suffix_attain_pivot=bool(np.array_equal(score[off][:,row0].max(axis=1),pivot[off])),
                 previous=[],shape=[])
        for lag in LAGS:
            prior=off-lag
            if prior<0:
                continue
            ma=int(pools[prior])
            old=scale_score[prior,:,:ma]
            live=scale_score[off,:,:ma]
            current=high[off,:ma]
            formerly=high[prior,:ma]
            tail=int(pos[off])+1-ma
            union=int(np.count_nonzero(current|formerly))
            missing=current&~formerly
            mass=np.exp(live[:,~formerly]).sum(1)
            soft=np.exp(scale_score[off,:,:pos[off]+1]).sum(1)
            alpha=np.clip((q[off]*q[prior]).sum(axis=1)/(q[prior]*q[prior]).sum(axis=1),.25,4.)
            gx=alpha[:,None]*old
            glob=live-gx
            global_cap=gx+glob.max(axis=1)[:,None]
            new["previous"].append(dict(lag=lag,old_pool=ma,jaccard=float(np.count_nonzero(current&formerly)/union),
                      true_new_in_old_pool=int(missing.sum()),
                      ordinary_outside_copied_high_fraction=(mass/soft).tolist(),
                      maximum_omitted_normalized_logit=float(live[:,~formerly].max()),
                      alpha=alpha.tolist(),residual_rms=np.sqrt((glob**2).mean(axis=1)).tolist(),
                      global_exact_drift_reveal_rows=int((global_cap>=CAP_LOG).any(axis=0).sum())+tail))
            if off not in TICKS:
                continue
            chronological=np.arange(ma)
            order=score_rank(prior,ma)
            for width in WIDTH:
                for name,picked in (("chrono",chronological),("ranked",order)):
                    z=test_layout(old,live,chronological,alpha,picked,width,tail)
                    new["shape"].append(dict(lag=lag,order=name,**z))
        ndata.append(new)
        if off in TICKS:
            print(off, true_high, [(p["lag"], p["true_new_in_old_pool"], round(p["jaccard"],3))
                                   for p in new["previous"][:2]],flush=True)
    with a.out.open("x") as f:
        json.dump(dict(results=ndata,archive_sha256=digest, high_log_threshold=CAP_LOG,
                       provenance="Diagnostic full native score arrays, earlier anchor scores and true residual maxima granted.",
                       score_rank_layout="Shuffled by largest normalized anchor score across four heads.",
                       required_producer="Published earlier-score streams and causal residual maxima with paid acquisition."),
                  f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
