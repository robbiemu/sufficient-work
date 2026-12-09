#!/usr/bin/env python3
"""Residual log-mass upper envelopes from convex interpolation of published anchors."""

import argparse
import json
import os
from pathlib import Path
import sys
import warnings

import numpy as np

from phase_reuse import rotate
from temporal_profile import raw_bf16,align,PILOT_SHA
from importance_profile import calibrated,soft


def logsumexp(x):
    a=x.max(axis=-1,keepdims=True)
    return np.log(np.exp(x-a).sum(axis=-1))+a.squeeze(-1)


def exact_support_fit(a,f,live,lp):
    # The observed rows enter as a separation oracle, not as part of the
    # paid candidate. Minimizes linear interpolation plus *exact* support.
    q=len(a)
    tracked=list(np.argsort(-live,kind="stable")[:16])
    objective=np.r_[f,1.]
    equality=np.r_[np.ones(q),0.][None,:]
    rhs=np.ones(1)
    bounds=[(0,None)]*q+[(None,None)]
    value=np.inf
    for iteration in range(80):
        rows=np.asarray(tracked)
        ineq=np.c_[-a[:,rows].T,-np.ones(len(rows))]
        result=lp(objective,A_ub=ineq,b_ub=-live[rows],A_eq=equality,b_eq=rhs,
                  bounds=bounds,method="highs")
        assert result.success,result.message
        coeff=np.maximum(0.,result.x[:-1])
        coeff/=coeff.sum()
        remainder=live-coeff@a
        top=remainder.max()
        value=min(value,float(coeff@f+top))
        if top<=result.x[-1]+1.e-7:
            return value,float(result.fun),int(np.count_nonzero(coeff>1.e-8)),iteration+1,len(tracked)
        worst=np.argpartition(-remainder,16)[:16]
        visited=set(tracked)
        tracked.extend(int(i) for i in worst if i not in visited)
        assert len(tracked)>len(rows)
    return value,float(result.fun),int(np.count_nonzero(coeff>1.e-8)),80,len(tracked)


def box_fit(queries,f,q,keys,metric,lp):
    # In any orthonormal metric, the signed coordinate rails give a
    # feasible support. The new direction remains exact under this transform.
    za=queries@metric
    query=q@metric
    x=keys@metric
    lo,hi=x.min(0),x.max(0)
    na,d=za.shape
    objective=np.r_[f,hi,-lo]
    equality=np.vstack((np.r_[np.ones(na),np.zeros(2*d)],
                        np.column_stack((za.T,np.eye(d),-np.eye(d)))))
    rhs=np.r_[1.,query]
    result=lp(objective,A_eq=equality,b_eq=rhs,bounds=(0,None),method="highs")
    assert result.success,result.message
    coeff=np.maximum(0.,result.x[:na])
    coeff/=coeff.sum()
    err=query-coeff@za
    checked=float(coeff@f+hi@np.maximum(err,0)-lo@np.maximum(-err,0))
    return checked,int(np.count_nonzero(coeff>1.e-8)),float(np.linalg.norm(err)/np.linalg.norm(query))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("raw","config","out"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    deps=os.environ.get("K_SCIPY_PATH")
    if deps:
        sys.path.append(deps)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        from scipy.optimize import linprog
    path=a.raw/"pg19-65536/layer_17.npz"
    manifest=json.loads(path.with_name("manifest.json").read_bytes())
    cfg=json.loads(a.config.read_bytes())
    import hashlib
    assert hashlib.file_digest(path.open("rb"),"sha256").hexdigest()==PILOT_SHA
    assert hashlib.sha256(a.config.read_bytes()).hexdigest()==manifest["checkpoint_sha256"]["config.json"]
    freq=(np.float32(1.)/np.float32(cfg["rope_theta"])**(np.arange(0,128,2,dtype="f4")/128)).astype("f8")
    with np.load(path,allow_pickle=False) as z:
        k=raw_bf16(z["k"][:,0]); q=raw_bf16(z["q"][[0,383],:4])/np.sqrt(128)
        pos=z["query_positions"][[0,383]].astype(int)
    m0=(pos[0]+1-64)//128*128
    mean=calibrated(a.raw,freq,int(pos[0]))
    order=np.argsort(-soft(mean@k[:m0].T).max(0),kind="stable")
    # Fixed retained subset, chosen solely from independent calibration.
    keep=9500
    mask=np.ones(m0,dtype=bool)
    mask[order[:keep]]=False
    x=k[:m0][mask]
    records=[]
    for i,(off,t) in enumerate(zip((0,383),pos,strict=True)):
        bank=[]
        for length in (16384,32768,65536):
            with np.load(a.raw/f"ruler-{length}"/"layer_17.npz",allow_pickle=False) as f:
                bq=raw_bf16(f["q"][::8,:4])/np.sqrt(128)
                bank.append(rotate(bq,(t-f["query_positions"][::8])[:,None,None],freq))
        external=np.concatenate(bank)
        _,basis=np.linalg.eigh(external.reshape(-1,128).T@external.reshape(-1,128))
        live=q[i]@x.T
        pivot=(q[i]@k[:int(t)+1].T).max(1)
        true_log=logsumexp(live)
        head=[]
        for h in range(4):
            # The positive rescalings are fixed before fitting the live query;
            # signed native directions provide a weak baseline on extrapolation.
            base=external[:,h]
            aa=np.r_[base*.75,base,base*1.25,mean[h:h+1],np.zeros((1,128))]
            dirs=(np.rint(aa*2**16)/2**16)
            score=dirs@x.T
            masses=logsumexp(score)
            exact=exact_support_fit(score,masses,live[h],linprog)
            identity=box_fit(dirs,masses,q[i,h],x,np.eye(128),linprog)
            transformed=box_fit(dirs,masses,q[i,h],x,basis,linprog)
            reported=dict(head=h,anchors=len(dirs),oracle_exact_sup_upper=float(np.exp(exact[0]-pivot[h])),
                          oracle_exact_sup_ratio=float(np.exp(exact[0]-true_log[h])),
                          oracle_cutting_plane_lower_ratio=float(np.exp(exact[1]-true_log[h])),
                          oracle_convergence_iters=exact[3],oracle_cuts=exact[4],oracle_active_anchors=exact[2],
                          actual_mass=float(np.exp(true_log[h]-pivot[h])),
                          axis_upper_ratio=float(np.exp(identity[0]-true_log[h])),
                          projected_axis_upper_ratio=float(np.exp(transformed[0]-true_log[h])),
                          axis_coeffs=identity[1],projected_axis_coeffs=transformed[1],
                          axis_relative_resid=identity[2],projected_axis_relative_resid=transformed[2])
            head.append(reported)
            print(off,h,{k:reported[k] for k in ("oracle_exact_sup_ratio","oracle_cutting_plane_lower_ratio",
                                                 "axis_upper_ratio","projected_axis_upper_ratio","actual_mass","oracle_convergence_iters")},flush=True)
        records.append(dict(offset=off,cases=head))
    a.out.write_text(json.dumps(dict(capture_sha256=PILOT_SHA,fixed_retained_pool_rows=keep,results=records,
                    scope="Nominal evaluation of positive log-partition interpolation. Bounds use either free exact live residual support or all signed residual coordinate rails. Source native queries are from disjoint RULER histories."),
                    indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
