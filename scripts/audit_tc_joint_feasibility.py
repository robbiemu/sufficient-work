#!/usr/bin/env python3
"""Offline dual audit of unavoidable cold fallback from the shared pivot barycenter."""
import argparse
from fractions import Fraction as F
import json
from itertools import combinations
from pathlib import Path
import time

import numpy as np
import torch
from torch.nn.functional import linear

import replay_tc_shared_pivots as s
import replay_tc_staged_pivots as staged


def frontier(x,y):
    # Only Pareto-optimal columns can maximize a nonnegative dual direction.
    idx=np.lexsort((-y,x))
    xx,yy=x[idx],y[idx]
    distinct=np.r_[True,xx[1:]!=xx[:-1]]
    xx,yy=xx[distinct],yy[distinct]
    keep=yy>np.r_[np.maximum.accumulate(yy[:0:-1])[::-1],-np.inf]
    xx,yy=xx[keep],yy[keep]
    # The upper concave hull contains every relevant supporting line.
    hull=[]
    for a,b in zip(xx,yy):
        while len(hull)>=2:
            x0,y0=hull[-2]
            x1,y1=hull[-1]
            if (x1-x0)*(b-y1)<(y1-y0)*(a-x1):
                break
            hull.pop()
        hull.append((a,b))
    return np.asarray(hull,dtype=np.float64).T


def witness():
    # Both validation labels and each direction's largest positive coefficient are
    # in the fixed pool. Every omitted class is above the positive threshold .30.
    probs=[[1,1,35,1,31,31],[1,1,1,35,31,31]]
    u=[[F(x,100)-int(j==i) for j,x in enumerate(row)] for i,row in enumerate(probs)]
    assert all(sum(row)==0 for row in u)
    theta=F(3,10)
    assert all(min(row[4:])>theta and max(row[:4])>theta for row in u)
    support=max((u[0][i]+u[1][i])/2 for i in range(4))
    assert support==F(9,50)<theta
    mass=[1,1,1,1,1000,1000]
    # The two unseen logits coincide, so their Jensen mass lower bound is exact.
    # This smaller admissible pivot-mass cap lets both scores clear, delimiting the dual.
    cap=F(4,sum(mass))
    lower=[cap*sum(r[:4])/4+(1-cap)*min(r[4:]) for r in u]
    assert all(value>theta for value in lower)
    s.emit('exact_witness',P=[0,1,2,3],y=4,validation_labels=[0,1],tau='-1/100',H=[1,1],
           candidate_mass=mass,jensen_pivot_cap=str(cap),jensen_coefficient_lower=list(map(str,lower)),
           validation_mass_percent=probs,marginal_pivot_max=['7/20','7/20'],tail=['31/100','31/100'],
           required_threshold='3/10',joint_balanced_dual_upper=str(support))
    for x,y in [([0,1,2,3],[3,0,2,1]),([0,0],[1,0]),([0,1],[0,0])]:
        h=frontier(np.array(x,dtype=float),np.array(y,dtype=float))
        for a,b in zip(x,y):
            assert b<=np.interp(a,*h)+1.e-14
        for weight in (0,.25,.5,.75,1):
            P=weight*np.array(x)+(1-weight)*np.array(y)
            H=weight*h[0]+(1-weight)*h[1]
            assert np.isclose(P.max(),H.max())


@torch.inference_mode()
def run(a):
    dev=torch.device(a.device)
    if dev.type=='cuda':
        torch.backends.cuda.matmul.allow_tf32=False
    with np.load(a.trace,allow_pickle=False) as f:
        def read(k):
            return torch.as_tensor(f[k],device=dev)
        w=read('W').float()
        b=read('b').float() if 'b' in f else None
        x,y=read('candidate_h').float(),read('candidate_labels').long()
        vs,vyall=read('validation_h').float(),read('validation_labels').long()
        tx,ty=read('tune_h').float(),read('tune_labels').long()
    order=staged.validation_order(len(vs),a.layout,a.positions_per_parent)
    assert max(a.offsets)+max(a.queries)<=len(order) and a.pivots>=max(a.queries) and a.pivots<len(w)
    for off in a.offsets:
        for q in a.queries:
            phys=order[off:off+q]
            v,vy=vs[phys],vyall[phys]
            u=s.residual(v,vy,w,b)
            h=x@v.T+int(b is not None)
            cc=u[:,y].T
            plan=staged.prepare(w,b,u,vy,[a.pivots],a.rank)
            cf=plan[2].double().cpu().numpy()
            pos=u.clamp_min(0)
            scale=pos.topk(a.rank,dim=1).values[:,-1:].clamp_min(torch.finfo(u.dtype).tiny)
            priority=(pos/scale).amax(0)
            priority[vy]=torch.inf
            ids=torch.argsort(priority,descending=True,stable=True)[:a.pivots]
            in_pool=torch.isin(y,ids).cpu().numpy()
            assert torch.equal(plan[2],u[:,ids])
            label_block=u[:,vy].double().cpu().numpy()
            diag=np.diag(label_block)
            off_sum=(label_block-np.diag(diag)).sum(1)
            ordinary=~torch.isin(ids,vy)
            positive_column=bool((plan[2][:,ordinary]>0).all(0).any())
            # With distinct validation labels, strict row diagonal dominance makes
            # -label_block a nonsingular M-matrix. Its inverse maps a positive
            # ordinary column to positive mixing weights, putting zero in the hull.
            has_origin=(len(vy.unique())==len(vy) and bool(np.all(-diag>off_sum)) and positive_column)
            lo,hi=[t.double().cpu().numpy() for t in plan[-1][0]]
            # The expensive dual table is built on CPU, solely for this offline audit.
            begin=time.perf_counter()
            hull={(j,k,sj,sk):frontier(sj*cf[j],sk*cf[k])
                  for j,k in combinations(range(q),2) for sj in (-1,1) for sk in (-1,1)}
            hull_ms=(time.perf_counter()-begin)*1000
            tune=s.scores(linear(tx,w,b).softmax(1),tx@v.T+int(b is not None),u,ty)
            hg=h.double().cpu().numpy()
            cy=cc.double().cpu().numpy()
            # This is an audit of the represented static plans and inputs.
            # Emitted inequalities use double arithmetic with an abstention margin.
            for cut in a.cutoffs:
                tau=tune.new_zeros(q) if cut=='zero' else torch.quantile(tune,float(cut),dim=0)
                (_,pending,count),_,_=staged.staged(w,b,x,y,v,u,tau,[a.pivots],plan)
                actual=pending.any(1).cpu().numpy()
                th=tau.double().cpu().numpy()
                with np.errstate(divide='ignore',invalid='ignore'):
                    threshold=cy+th/hg
                valid=np.isfinite(threshold)
                # Non-strict endpoint equality is an unavoidable abstention for the
                # guarded replay; keep it separate from strict mathematical separation.
                interior=((lo<threshold)&(threshold<hi)&valid).any(1)
                closed=((lo<=threshold)&(threshold<=hi)&valid).any(1)
                sign=np.where(threshold<lo,1,np.where(threshold>hi,-1,0))
                others=np.zeros(len(x),dtype=bool)
                for (j,k,sj,sk),(xx,yy) in hull.items():
                    ids=np.flatnonzero(~closed&~others&(sign[:,j]==sj)&(sign[:,k]==sk))
                    if not len(ids):
                        continue
                    xx0=sj*threshold[ids,j]
                    yy0=sk*threshold[ids,k]
                    # Verify a *strictly* negative separating margin in represented
                    # coefficient units; equality is not counted from numerical hull tests.
                    g=2.e-12*np.maximum.reduce([np.ones(len(ids)),abs(xx0),abs(yy0),
                                                 np.full(len(ids),max(abs(xx).max(),abs(yy).max()))])
                    sep=(xx0>xx[-1]+g)|(yy0>np.interp(xx0,xx,yy)+g)
                    others[ids[sep]]=True
                forced=closed|others
                eligible=~closed&valid.all(1)
                # Each successful primal is a witness against *all* nonnegative duals.
                # Uniform and label mixtures use an abstention margin around a computed tie.
                def strictly_ok(point):
                    signed=sign*(point-threshold)
                    guard=2.e-13*(np.abs(point)+np.abs(threshold)+1.e-30)
                    return eligible&(signed>guard).all(1)
                uniform=strictly_ok(cf.mean(1))
                label=strictly_ok(cy)&in_pool
                origin=strictly_ok(np.zeros(q))&has_origin
                feasible=uniform|label|origin
                assert not (others&feasible).any()
                s.emit('feasibility',trace=Path(a.trace).name,q=q,layout=a.layout,offset=off,cut=cut,
                       pivots=a.pivots,rank=a.rank,actual_fallback_rows=count,
                       strict_tail_crossings=int(interior.sum()),tail_contact=int(closed.sum()),
                       new_pair_dual_rows=int(others.sum()),unexplained=int((actual&~forced).sum()),
                       false_forced=int((forced&~actual).sum()),new_row_ids=np.where(others)[0][:12].tolist(),
                       eligible_for_primal=int(eligible.sum()),uniform_primal=int(uniform.sum()),
                       label_primal=int(label.sum()),origin_in_hull=bool(has_origin),origin_primal=int(origin.sum()),
                       proved_feasible_any_dual=int(feasible.sum()),still_open_any_dual=int((eligible&~feasible&~others).sum()),
                       hull_vertices=sum(len(t[0]) for t in hull.values()),
                       hull_raw_numeric_bytes=sum(t.nbytes for t in hull.values()),cpu_hull_ms=hull_ms)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trace')
    p.add_argument('--device',default='cpu')
    p.add_argument('--layout',choices=['consecutive','parent-strided'],default='parent-strided')
    p.add_argument('--positions-per-parent',type=int,default=12)
    p.add_argument('--queries',type=int,nargs='+',default=[4,8,16])
    p.add_argument('--offsets',type=int,nargs='+',default=[0,48])
    p.add_argument('--cutoffs',nargs='+',default=['zero','.90'])
    p.add_argument('--pivots',type=int,default=8192)
    p.add_argument('--rank',type=int,default=128)
    args=p.parse_args()
    witness()
    if args.trace:
        run(args)
