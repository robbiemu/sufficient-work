#!/usr/bin/env python3
"""Bypass the entire cold staged screen when its mandatory head work meets dense."""
import argparse
import random
import statistics
import time
from pathlib import Path

import numpy as np
import torch
from torch.nn.functional import linear

import replay_tc_shared_pivots as base
import replay_tc_staged_pivots as staged


def terminal_metadata(u,labels,k,rank):
    pos=u.clamp_min(0)
    scale=pos.topk(rank,dim=1).values[:,-1:].clamp_min(torch.finfo(u.dtype).tiny)
    priority=(pos/scale).amax(0)
    priority[labels]=torch.inf
    order=torch.argsort(priority,descending=True,stable=True)
    terminal=torch.aminmax(u[:,order[k:]],dim=1)
    return order,terminal


def materialize(w,b,u,stops,order,terminal):
    ids=order[:stops[-1]]
    coeff=u[:,ids].contiguous()
    ends=[torch.aminmax(u[:,order[k:]],dim=1) for k in stops[:-1]]+[terminal]
    return w[ids],None if b is None else b[ids],coeff,coeff.abs(),ends


def preflight(w,b,x,y,v,u,vy,tau,stops,rank):
    order,terminal=terminal_metadata(u,vy,stops[-1],rank)
    h=x@v.T+int(b is not None)
    cy=u[:,y].T
    a=h*(terminal[0]-cy)-tau
    z=h*(terminal[1]-cy)-tau
    forced=((torch.minimum(a,z)<0)&(torch.maximum(a,z)>0)).any(1)
    m=int(forced.sum())
    # Forced rows necessarily run all stage probes and the full exact fallback.
    # Every other row necessarily runs K1 probes. The ordinary staged policy's
    # actual head work therefore attains or exceeds this integer lower bound.
    n,c=len(x),len(w)
    bound=m*(c+stops[-1])+(n-m)*stops[0]
    return order,terminal,h,m,bound


def policy(w,b,x,y,v,u,vy,tau,stops,rank):
    order,ends,h,m,bound=preflight(w,b,x,y,v,u,vy,tau,stops,rank)
    n,c=len(x),len(w)
    if bound>=n*c:
        ans=base.scores(linear(x,w,b).softmax(1),h,u,y)>tau
        return ans,n,[],m,bound,'dense'
    plan=materialize(w,b,u,stops,order,ends)
    (ans,_,union),counts,_=staged.staged(w,b,x,y,v,u,tau,stops,plan)
    return ans,union,counts,m,bound,'staged'


def always_staged(w,b,x,y,v,u,vy,tau,stops,rank):
    plan=staged.prepare(w,b,u,vy,stops,rank)
    (ans,_,union),counts,_=staged.staged(w,b,x,y,v,u,tau,stops,plan)
    return ans,union,counts,None,None,'staged'


@torch.inference_mode()
def run(a):
    dev=torch.device(a.device)
    if dev.type=='cuda':
        torch.backends.cuda.matmul.allow_tf32=False
    def sample(f):
        if dev.type=='cuda':
            torch.cuda.synchronize(dev)
        start=time.perf_counter()
        out=f()
        if dev.type=='cuda':
            torch.cuda.synchronize(dev)
        return out,(time.perf_counter()-start)*1000
    def bench(f):
        f()
        samples=[sample(f) for _ in range(a.repeats)]
        return samples[-1][0],statistics.median(t for _,t in samples)
    with np.load(a.trace,allow_pickle=False) as t:
        def get(k):
            return torch.as_tensor(t[k],device=dev)
        w=get('W').float()
        b=get('b').float() if 'b' in t else None
        x,y=get('candidate_h')[:a.rows].float(),get('candidate_labels')[:a.rows].long()
        vs,ys=get('validation_h').float(),get('validation_labels').long()
        tx,ty=get('tune_h').float(),get('tune_labels').long()
    n,c,d=len(x),*w.shape
    layout=staged.validation_order(len(vs),a.layout,a.positions_per_parent)
    if max(a.offsets)+max(a.queries)>len(layout) or max(a.queries)>min(a.stages) or max(a.stages)>=c or a.rank>c:
        raise ValueError('invalid physical query slice, stage or rank')
    dirs=sorted({j for off in a.offsets for j in layout[off:off+max(a.queries)]})
    oracle=base.audit_scores(w,b,x,y,vs[dirs],ys[dirs])
    threshold_n=n*(c-a.stages[0])
    threshold_d=c+a.stages[-1]-a.stages[0]
    required=(threshold_n+threshold_d-1)//threshold_d
    base.emit('setup',trace=Path(a.trace).name,n=n,c=c,d=d,stops=a.stages,rank=a.rank,
              offsets=a.offsets,physical_query_ids=dirs,layout=a.layout,positions_per_parent=a.positions_per_parent,
              minimum_forced_for_bypass=required,minimum_forced_fraction=(c-a.stages[0])/threshold_d,
              standard='logical head reads at least dense (no empirical threshold)',
              repeats=a.repeats,device=str(dev),torch=torch.__version__,dtype='float32',tf32=False)
    for off in a.offsets:
        for q in a.queries:
            phys=layout[off:off+q]
            v,vy=vs[phys],ys[phys]
            u,ums=bench(lambda:base.residual(v,vy,w,b))
            def tune():
                ts=base.scores(linear(tx,w,b).softmax(1),tx@v.T+int(b is not None),u,ty)
                return [ts.new_zeros(q) if cut=='zero' else torch.quantile(ts,float(cut),dim=0) for cut in a.cutoffs]
            taus,tms=bench(tune)
            gold=oracle[:,[dirs.index(i) for i in phys]]
            # Verify that the gate's lazily completed plan is identical to the
            # published staged plan before timing, independent of candidate outcomes.
            order,ends=terminal_metadata(u,vy,a.stages[-1],a.rank)
            p=materialize(w,b,u,a.stages,order,ends)
            prior=staged.prepare(w,b,u,vy,a.stages,a.rank)
            for v1,v2 in zip(p[:4],prior[:4]):
                assert v1 is None and v2 is None or torch.equal(v1,v2)
            for ea,eb in zip(p[-1],prior[-1]):
                assert all(torch.equal(ia,ib) for ia,ib in zip(ea,eb))
            del p,prior
            for cut,tau in zip(a.cutoffs,taus):
                _,gate_ms=bench(lambda:preflight(w,b,x,y,v,u,vy,tau,a.stages,a.rank))
                funcs={
                    'dense':lambda:(base.scores(linear(x,w,b).softmax(1),x@v.T+int(b is not None),u,y)>tau,
                                   n,[],None,None,'dense'),
                    'staged':lambda:always_staged(w,b,x,y,v,u,vy,tau,a.stages,a.rank),
                    'bypass_policy':lambda:policy(w,b,x,y,v,u,vy,tau,a.stages,a.rank)}
                for f in funcs.values():
                    f()
                times={k:[] for k in funcs}
                outs={}
                rng=random.Random(9025+off+q)
                for _ in range(a.repeats):
                    keys=list(funcs)
                    rng.shuffle(keys)
                    for k in keys:
                        outs[k],ms=sample(funcs[k])
                        times[k].append(ms)
                ref=outs['dense'][0]
                for k,(decision,union,counts,m,bound,branch) in outs.items():
                    reads=sum(nrows*(end-begin) for nrows,begin,end in zip(counts,[0]+a.stages,a.stages))
                    fp64diff=decision!=(gold>tau.double())
                    base.emit('result',q=q,offset=off,query_ids=phys,cut=cut,method=k,branch=branch,
                              thresholds=tau.tolist(),accepted=decision.sum(0).tolist(),validation_ms=ums,tuning_ms=tms,
                              setup_inclusive_ms=statistics.median(times[k]),samples_ms=times[k],preflight_only_ms=gate_ms,
                              preflight_packed_head_bytes=0,mandatory=m,staged_head_work_lower=bound,
                              dense_head_work=n*c,stage_rows=counts,probe_class_evals=reads,
                              full_candidate_rows=union,actual_head_work=reads+union*c,
                              fp64_disagreements=int(fp64diff.sum()),dense_disagreements=int((decision!=ref).sum()),
                              fp64_examples=[dict(candidate=i,validation=phys[j],score64=float(gold[i,j]),
                                                  cutoff=float(tau[j])) for i,j in torch.nonzero(fp64diff)[:12].tolist()])
                m,bound=outs['bypass_policy'][3:5]
                orig_union,orig_counts=outs['staged'][1:3]
                orig_reads=sum(num*(end-begin) for num,begin,end in zip(orig_counts,[0]+a.stages,a.stages))
                assert bound<=orig_reads+orig_union*c and m<=orig_union
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--trace',required=True)
    ap.add_argument('--device',default='cpu')
    ap.add_argument('--rows',type=int)
    ap.add_argument('--layout',choices=['consecutive','parent-strided'],default='parent-strided')
    ap.add_argument('--positions-per-parent',type=int,default=12)
    ap.add_argument('--offsets',type=int,nargs='+',default=[24,72])
    ap.add_argument('--queries',type=int,nargs='+',default=[1,4,8,16])
    ap.add_argument('--stages',type=int,nargs='+',default=[256,2048,8192])
    ap.add_argument('--rank',type=int,default=128)
    ap.add_argument('--cutoffs',nargs='+',default=['zero','.90'])
    ap.add_argument('--repeats',type=int,default=5)
    a=ap.parse_args()
    if (min(a.stages+a.queries+[a.repeats,a.rank,a.positions_per_parent])<1 or
        a.stages!=sorted(set(a.stages)) or min(a.offsets)<0 or a.rows is not None and a.rows<1 or
        any(c!='zero' and not 0<float(c)<1 for c in a.cutoffs)):
        ap.error('invalid counts, stages, offsets, or quantile')
    run(a)
