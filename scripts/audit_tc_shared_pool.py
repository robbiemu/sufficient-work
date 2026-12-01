#!/usr/bin/env python3
"""Compare per-direction visibility and full-pool visibility at identical physical probe reads."""
import argparse
import math
import random
import statistics
import time
from pathlib import Path

import numpy as np
import torch
from torch.nn.functional import linear

import replay_tc_shared_pivots as s


def plan(w,b,u,vy,l):
    # Take exactly L distinct classes per direction, including the validation label.
    weight = u.clone()
    weight[torch.arange(len(vy),device=vy.device),vy] = torch.inf
    local = weight.topk(l,dim=1).indices
    ids, indices = torch.unique(local.flatten(),sorted=True,return_inverse=True)
    indices = indices.reshape_as(local)
    if len(ids)==len(w):
        raise ValueError('full pool exhausts the head')
    masked = u.clone()
    masked.scatter_(1,local,torch.inf)
    llo = masked.amin(1)
    masked.scatter_(1,local,-torch.inf)
    lhi = masked.amax(1)
    masked[:,ids] = torch.inf
    flo = masked.amin(1)
    masked[:,ids] = -torch.inf
    fhi = masked.amax(1)
    coeff = u[:,ids].contiguous()
    return dict(w=w[ids],b=None if b is None else b[ids],indices=indices,
                local_coeff=coeff.gather(1,indices),coeff=coeff,
                local_lo=llo,local_hi=lhi,full_lo=flo,full_hi=fhi)


def evaluate(visible,regime,w,b,x,y,v,u,tau,p,z):
    h = x@v.T+int(b is not None)
    logits = linear(x,p['w'],p['b'])
    if visible=='local':
        logits = logits[:,p['indices']]
        coeff = p['local_coeff']
        if regime=='warm':
            a = (logits-z[:,None,None]).exp()
            mass = a.sum(2)
        else:
            a = logits.softmax(2)
        known = (a*coeff).sum(2)
        scale = (a*coeff.abs()).sum(2)
    else:
        coeff = p['coeff']
        if regime=='warm':
            a = (logits-z[:,None]).exp()
            mass = a.sum(1,keepdim=True)
        else:
            a = logits.softmax(1)
        known = a@coeff.T
        scale = a@coeff.abs().T
    lo,hi = p[visible+'_lo'],p[visible+'_hi']
    if regime=='warm':
        remain = 1-mass
        low,high = known+remain*lo,known+remain*hi
        scale = scale + (1+mass)*torch.maximum(lo.abs(),hi.abs())
        valid = (remain>=0)&(remain<=1)
    else:
        low,high = torch.minimum(known,lo),torch.maximum(known,hi)
        scale = scale + torch.maximum(lo.abs(),hi.abs())
        valid = torch.isfinite(known)
    yes,no = s.classify(h,u[:,y].T,tau,low,high,scale)
    yes,no = yes&valid,no&valid
    return s.finish(yes,~(yes|no),w,b,x,y,h,u,tau)


@torch.inference_mode()
def main(a):
    dev = torch.device(a.device)
    if dev.type=='cuda':
        torch.backends.cuda.matmul.allow_tf32=False
    def sync():
        if dev.type=='cuda':
            torch.cuda.synchronize(dev)
    def sample(f):
        sync()
        t=time.perf_counter()
        out=f()
        sync()
        return out,(time.perf_counter()-t)*1000
    def bench(f):
        f()
        trials=[sample(f) for _ in range(a.repeats)]
        return trials[-1][0],statistics.median(t for _,t in trials)
    with np.load(a.trace,allow_pickle=False) as d:
        def get(k):
            return torch.as_tensor(d[k],device=dev)
        w=get('W').float()
        b=get('b').float() if 'b' in d else None
        x,y=get('candidate_h')[:a.rows].float(),get('candidate_labels')[:a.rows].long()
        vs,vyall=get('validation_h').float(),get('validation_labels').long()
        tx,ty=get('tune_h').float(),get('tune_labels').long()
    c=len(w)
    if max(a.offsets)+max(a.queries)>len(vs) or max(a.local)>=c:
        raise ValueError('invalid query slice or local probe count')
    directions=sorted({j for start in a.offsets for j in range(start,start+max(a.queries))})
    audit=s.audit_scores(w,b,x,y,vs[directions],vyall[directions])
    z,zms=bench(lambda:linear(x,w,b).logsumexp(1))
    s.emit('setup',trace=Path(a.trace).name,n=len(x),c=c,d=w.shape[1],logz_ms=zms,
           repeats=a.repeats,dtype='float32',tf32=False,device=str(dev),torch=torch.__version__)
    for off in a.offsets:
        for q in a.queries:
            v,vy=vs[off:off+q],vyall[off:off+q]
            gold=audit[:,[directions.index(j) for j in range(off,off+q)]]
            u,ums=bench(lambda:s.residual(v,vy,w,b))
            def tune():
                scores=s.scores(linear(tx,w,b).softmax(1),tx@v.T+int(b is not None),u,ty)
                return [scores.new_zeros(q) if c=='zero' else torch.quantile(scores,float(c),dim=0) for c in a.cutoffs]
            taus,tms=bench(tune)
            for l in a.local:
                p,pms=bench(lambda:plan(w,b,u,vy,l))
                actual=len(p['w'])
                s.emit('plan',offset=off,q=q,local=l,union_classes=actual,query_ms=ums,tune_ms=tms,
                       plan_ms=pms,plan_bytes=s.nbytes(*p.values()),shared_head_evals=actual*len(x))
                for cut,tau in zip(a.cutoffs,taus):
                    gold_dec=gold>tau.double()
                    funcs={'dense':lambda:s.scores(linear(x,w,b).softmax(1),x@v.T+int(b is not None),u,y)>tau}
                    for reg in ['cold','warm']:
                        for vis in ['local','full']:
                            funcs[reg+vis]=lambda vis=vis,reg=reg:evaluate(vis,reg,w,b,x,y,v,u,tau,p,z)
                    for f in funcs.values():
                        f()
                    times={k:[] for k in funcs}
                    outs={}
                    rng=random.Random(43+off+q)
                    for _ in range(a.repeats):
                        order=list(funcs)
                        rng.shuffle(order)
                        for key in order:
                            outs[key],t=sample(funcs[key])
                            times[key].append(t)
                    ref=outs['dense']
                    for reg in ['cold','warm']:
                        loc,lp,lc=outs[reg+'local']
                        shared,sp,sc=outs[reg+'full']
                        s.emit('comparison',offset=off,q=q,local=l,union_classes=actual,cut=cut,regime=reg,
                               accepted=ref.sum(0).tolist(),thresholds=tau.tolist(),probe_classes_each=len(x)*actual,
                               local_fallback_candidates=lc,full_fallback_candidates=sc,
                               local_fallback_pairs=int(lp.sum()),full_fallback_pairs=int(sp.sum()),
                               rescued_candidates=int((lp.any(1)&~sp.any(1)).sum()),
                               lost_candidates=int((sp.any(1)&~lp.any(1)).sum()),
                               rescued_pairs=int((lp&~sp).sum()),lost_pairs=int((sp&~lp).sum()),
                               local_dense_disagreements=int((loc!=ref).sum()),
                               full_dense_disagreements=int((shared!=ref).sum()),
                               local_fp64_disagreements=int((loc!=gold_dec).sum()),
                               full_fp64_disagreements=int((shared!=gold_dec).sum()),
                               local_early_fp64_disagreements=int(((loc!=gold_dec)&~lp).sum()),
                               full_early_fp64_disagreements=int(((shared!=gold_dec)&~sp).sum()),
                               dense_fp64_disagreements=int((ref!=gold_dec).sum()),
                               median_ms={k:statistics.median(ts) for k,ts in times.items()},
                               times_ms=times)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trace',required=True)
    p.add_argument('--device',default='cpu')
    p.add_argument('--rows',type=int,default=None)
    p.add_argument('--offsets',nargs='+',type=int,default=[0,48])
    p.add_argument('--queries',nargs='+',type=int,default=[4,8,16])
    p.add_argument('--local',nargs='+',type=int,default=[128])
    p.add_argument('--cutoffs',nargs='+',default=['zero','.90'])
    p.add_argument('--repeats',type=int,default=5)
    a=p.parse_args()
    if (min(a.queries+a.local+[a.repeats])<1 or min(a.offsets)<0 or
        a.rows is not None and a.rows<1 or any(c!='zero' and not 0<float(c)<1 for c in a.cutoffs)):
        p.error('invalid count, slice, or quantile')
    main(a)
