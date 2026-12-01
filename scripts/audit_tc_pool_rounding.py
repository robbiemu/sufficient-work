#!/usr/bin/env python3
"""Diagnose local-to-pooled FP32 abstentions in the equal-physical-work experiment."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
import torch
from torch.nn.functional import linear
import replay_tc_shared_pivots as s
import audit_tc_shared_pool as pool


def ends(local,logits,p,logz,h,cy,tau):
    if local:
        logits=logits[:,p['indices']]
        prob=(logits-logz[:,None,None]).exp()
        dot=(prob*p['local_coeff']).sum(2)
        absdot=(prob*p['local_coeff'].abs()).sum(2)
        mass=prob.sum(2)
        lo,hi=p['local_lo'],p['local_hi']
    else:
        prob=(logits-logz[:,None]).exp()
        dot=prob@p['coeff'].T
        absdot=prob@p['coeff'].abs().T
        mass=prob.sum(1,keepdim=True)
        lo,hi=p['full_lo'],p['full_hi']
    resid=1-mass
    low,high=dot+resid*lo,dot+resid*hi
    aa,bb=h*(low-cy)-tau,h*(high-cy)-tau
    lower,upper=torch.minimum(aa,bb),torch.maximum(aa,bb)
    extra=absdot+(1+mass)*torch.maximum(lo.abs(),hi.abs())
    scale=h.abs()*(cy.abs()+torch.maximum(low.abs(),high.abs())+extra)+tau.abs()
    guard=64*torch.finfo(scale.dtype).eps*scale+torch.finfo(scale.dtype).tiny
    yes,no=s.flags(lower,upper,scale)
    valid=(resid>=0)&(resid<=1)
    return dict(pending=~((yes|no)&valid),resid=resid.expand_as(h),lower=lower,upper=upper,guard=guard)


def cause(stats,i,j):
    if stats['resid'][i,j]<0:
        return 'negative_residual'
    if stats['resid'][i,j]>1:
        return 'residual_above_one'
    if stats['lower'][i,j]>0 or stats['upper'][i,j]<0:
        return 'guard'
    return 'raw_interval_crossing'


@torch.inference_mode()
def run(a):
    dev=torch.device(a.device)
    if dev.type=='cuda':
        torch.backends.cuda.matmul.allow_tf32=False
    with np.load(a.trace,allow_pickle=False) as trace:
        def get(k):
            return torch.as_tensor(trace[k],device=dev)
        w=get('W').float()
        b=get('b').float() if 'b' in trace else None
        x,y=get('candidate_h').float(),get('candidate_labels').long()
        vs,ys=get('validation_h').float(),get('validation_labels').long()
        tx,ty=get('tune_h').float(),get('tune_labels').long()
    z=linear(x,w,b).logsumexp(1)
    ww=w.double()
    bb=None if b is None else b.double()
    for off in a.offsets:
        for q in a.queries:
            v,vy=vs[off:off+q],ys[off:off+q]
            u=s.residual(v,vy,w,b)
            p=pool.plan(w,b,u,vy,a.local)
            # Reconstruct the class IDs from the unmodified original planning rule.
            weight=u.clone()
            weight[torch.arange(q,device=dev),vy]=torch.inf
            own=weight.topk(a.local,dim=1).indices
            ids=own.unique(sorted=True)
            assert torch.equal(p['coeff'],u[:,ids])
            h=x@v.T+int(b is not None)
            cy=u[:,y].T
            observed=linear(x,p['w'],p['b'])
            tuned=s.scores(linear(tx,w,b).softmax(1),tx@v.T+int(b is not None),u,ty)
            vv=v.double()
            u64=s.residual(vv,vy,ww,bb)
            # Use identical pivot IDs, recomputing probabilities and extrema from
            # the higher-precision validation head, with the same represented cutoff.
            pad=u64.clone()
            pad.scatter_(1,own,torch.inf)
            ll=pad.amin(1)
            pad.scatter_(1,own,-torch.inf)
            lh=pad.amax(1)
            pad[:,ids]=torch.inf
            fl=pad.amin(1)
            pad[:,ids]=-torch.inf
            fh=pad.amax(1)
            p64=dict(indices=p['indices'],local_coeff=u64.gather(1,own),coeff=u64[:,ids].contiguous(),
                     local_lo=ll,local_hi=lh,full_lo=fl,full_hi=fh)
            for cut in a.cutoffs:
                tau=tuned.new_zeros(q) if cut=='zero' else torch.quantile(tuned,float(cut),dim=0)
                loc=ends(True,observed,p,z,h,cy,tau)
                full=ends(False,observed,p,z,h,cy,tau)
                for vis,st in [('local',loc),('full',full)]:
                    _,direct,_=pool.evaluate(vis,'warm',w,b,x,y,v,u,tau,p,z)
                    assert torch.equal(st['pending'],direct)
                lost=~loc['pending']&full['pending']
                lostrows=~loc['pending'].any(1)&full['pending'].any(1)
                reasons={}
                lostids=torch.where(lost.any(1))[0]
                cases=[]
                if len(lostids):
                    xx=x[lostids].double()
                    large=linear(xx,ww,bb)
                    h64=xx@vv.T+int(b is not None)
                    z64=large.logsumexp(1)
                    cy64=u64[:,y[lostids]].T
                    terms=(large[:,ids],p64,z64,h64,cy64,tau.double())
                    loc64,full64=ends(True,*terms),ends(False,*terms)
                    dense64=large.softmax(1)
                    actual=s.scores(dense64,h64,u64,y[lostids])-tau.double()
                    tail=dense64.clone()
                    tail[:,ids]=0
                    remaining_direct64=tail.sum(1)
                    for li,i in enumerate(lostids.tolist()):
                        for j in torch.where(lost[i])[0].tolist():
                            why=cause(full,i,j)
                            reasons[why]=reasons.get(why,0)+1
                            details={}
                            for key,st,ii in [('local32',loc,i),('full32',full,i),('local64',loc64,li),('full64',full64,li)]:
                                details[key]={k:float(st[k][ii,j]) for k in ['lower','upper','resid','guard']}
                            cases.append(dict(candidate=i,query=off+j,lost_row=bool(lostrows[i]),
                                              cause=why,oracle_score_minus_tau=float(actual[li,j]),
                                              full_tail_probability_direct64=float(remaining_direct64[li]),**details))
                s.emit('rounding',trace=Path(a.trace).name,q=q,offset=off,cut=cut,
                       lost_pairs=int(lost.sum()),lost_rows=int(lostrows.sum()),reasons=reasons,cases=cases)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trace',required=True)
    p.add_argument('--device',default='cpu')
    p.add_argument('--offsets',type=int,nargs='+',default=[0,48])
    p.add_argument('--queries',type=int,nargs='+',default=[4,8,16])
    p.add_argument('--local',type=int,default=128)
    p.add_argument('--cutoffs',nargs='+',default=['zero','.90'])
    run(p.parse_args())
