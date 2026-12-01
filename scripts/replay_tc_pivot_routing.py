#!/usr/bin/env python3
"""Route provably unavoidable cold fallback rows before touching their candidate head."""
import argparse
import random
import statistics
import time
from pathlib import Path

import numpy as np
import torch
from torch.nn.functional import linear

import replay_tc_shared_pivots as base
import replay_tc_staged_pivots as flat


def crosses(h,cy,tau,ends):
    lo,hi=ends
    a,b=h*(lo-cy)-tau,h*(hi-cy)-tau
    # A strict interior crossing makes a finite closed interval uninformative
    # regardless of the pivot barycenter. A zero width H/tie may be left to fallback.
    return ((torch.minimum(a,b)<0)&(torch.maximum(a,b)>0)).any(1)


def routed(mode,w,b,x,y,v,u,tau,stops,plan):
    wp,bp,coeff,abscoef,extrema=plan
    h=x@v.T+int(b is not None)
    cy=u[:,y].T
    # Pre-routing gives every omitted row to exactly one final dense batch.
    forced=crosses(h,cy,tau,extrema[-1])
    terminal_ids=torch.where(~forced)[0]
    n=len(x)
    if len(terminal_ids)==0:
        p=linear(x,w,b).softmax(1)
        ans=base.scores(p,h,u,y)>tau
        return (ans,torch.ones_like(ans),n),[],[],n,0
    if mode=='first_possible':
        # These nested straddles depend only on query metadata, never on candidate head probes.
        waiting=[crosses(h,cy,tau,e) for e in extrema[:-1]]+[forced]
    else:
        waiting=[forced]*len(stops)
    survivor=None
    old_logits=None
    out=torch.zeros_like(h,dtype=torch.bool)
    pending=torch.ones_like(out)
    entrants,carry=[],[]
    copied=0
    for j,k in enumerate(stops):
        previous=stops[j-1] if j else 0
        if j==0:
            ids=torch.where(~waiting[j])[0] if mode=='first_possible' else terminal_ids
        elif mode=='first_possible':
            ids=torch.where(waiting[j-1]&~waiting[j])[0]
        else:
            ids=terminal_ids[:0]
        entrants.append(len(ids))
        carry.append(0 if survivor is None else len(survivor))
        fresh=linear(x[ids],wp[:k],None if bp is None else bp[:k]) if len(ids) else None
        held=None
        if survivor is not None and len(survivor):
            more=linear(x[survivor],wp[previous:k],None if bp is None else bp[previous:k])
            held=torch.cat((old_logits,more),dim=1)
        if held is not None and fresh is not None:
            active=torch.cat((ids,survivor))
            known=torch.cat((fresh,held))
        elif held is not None:
            active,known=survivor,held
        elif fresh is not None:
            active,known=ids,fresh
        else:
            continue
        a=known.softmax(1)
        bary=a@coeff[:,:k].T
        lo,hi=extrema[j]
        yes,no=base.classify(h[active],cy[active],tau,torch.minimum(bary,lo),
                             torch.maximum(bary,hi),a@abscoef[:,:k].T+torch.maximum(lo.abs(),hi.abs()))
        old=pending[active]
        out[active]|=old&yes
        new=old&~(yes|no)
        pending[active]=new
        if j+1<len(stops):
            keep=torch.where(new.any(1))[0]
            survivor=active[keep]
            old_logits=known[keep]
            copied+=len(keep)*k
    return base.finish(out,pending,w,b,x,y,h,u,tau),entrants,carry,n-len(terminal_ids),copied


@torch.inference_mode()
def run(a):
    dev=torch.device(a.device)
    if dev.type=='cuda':
        torch.backends.cuda.matmul.allow_tf32=False
    def sample(f):
        if dev.type=='cuda':
            torch.cuda.synchronize(dev)
        t=time.perf_counter()
        out=f()
        if dev.type=='cuda':
            torch.cuda.synchronize(dev)
        return out,(time.perf_counter()-t)*1000
    def bench(f):
        f()
        samples=[sample(f) for _ in range(a.repeats)]
        return samples[-1][0],statistics.median(t for _,t in samples)
    with np.load(a.trace,allow_pickle=False) as trace:
        def get(key):
            return torch.as_tensor(trace[key],device=dev)
        w=get('W').float()
        b=get('b').float() if 'b' in trace else None
        x,y=get('candidate_h')[:a.rows].float(),get('candidate_labels')[:a.rows].long()
        vs,ys=get('validation_h').float(),get('validation_labels').long()
        tx,ty=get('tune_h').float(),get('tune_labels').long()
    order=flat.validation_order(len(vs),a.layout,a.positions_per_parent)
    if max(a.offsets)+max(a.queries)>len(vs) or min(a.stages)<max(a.queries) or max(a.stages)>=len(w) or a.rank>len(w):
        raise ValueError('invalid validation slice, pivot count, or rank')
    dirs=sorted({j for off in a.offsets for j in order[off:off+max(a.queries)]})
    oracle=base.audit_scores(w,b,x,y,vs[dirs],ys[dirs])
    base.emit('setup',trace=Path(a.trace).name,n=len(x),d=w.shape[1],c=len(w),torch=torch.__version__,
              dtype='float32',tf32=False,device=str(dev),layout=a.layout,rank=a.rank,stops=a.stages,
              repeats=a.repeats,positions_per_parent=a.positions_per_parent,validation=len(vs),tune=len(tx))
    for off in a.offsets:
        for q in a.queries:
            phys=order[off:off+q]
            gold=oracle[:,[dirs.index(j) for j in phys]]
            v,vy=vs[phys],ys[phys]
            u,ums=bench(lambda:base.residual(v,vy,w,b))
            def tune():
                d=base.scores(linear(tx,w,b).softmax(1),tx@v.T+int(b is not None),u,ty)
                return [d.new_zeros(q) if cut=='zero' else torch.quantile(d,float(cut),dim=0) for cut in a.cutoffs]
            taus,tms=bench(tune)
            plan,pms=bench(lambda:flat.prepare(w,b,u,vy,a.stages,a.rank))
            base.emit('plan',q=q,offset=off,query_ids=phys,validation_ms=ums,tuning_ms=tms,plan_ms=pms,
                      bytes=flat.plan_bytes(plan))
            for cut,tau in zip(a.cutoffs,taus):
                funcs={'dense':lambda:base.scores(linear(x,w,b).softmax(1),x@v.T+int(b is not None),u,y)>tau,
                       'unrouted':lambda:flat.staged(w,b,x,y,v,u,tau,a.stages,plan)}
                for mode in ['terminal','first_possible']:
                    funcs[mode]=lambda m=mode:routed(m,w,b,x,y,v,u,tau,a.stages,plan)
                for f in funcs.values():
                    f()
                times={name:[] for name in funcs}
                outs={}
                rng=random.Random(642+off+q)
                for rep in range(a.repeats):
                    keys=list(funcs)
                    rng.shuffle(keys)
                    for name in keys:
                        outs[name],ms=sample(funcs[name])
                        times[name].append(ms)
                ref=outs['dense']
                reference_pending=outs['unrouted'][0][1].any(1)
                for name,value in outs.items():
                    if name=='dense':
                        dec,pending,union,enters,carry,force,copied=ref,None,len(x),[],[],None,0
                    elif name=='unrouted':
                        (dec,pending,union),counts,copied=value
                        enters=[counts[0]]+[0]*(len(counts)-1)
                        carry=[0]+counts[1:]
                        force=None
                    else:
                        (dec,pending,union),enters,carry,force,copied=value
                    reads=sum(e*k+s*(k-prev) for e,s,prev,k in zip(enters,carry,[0]+a.stages,a.stages))
                    dif=dec!=(gold>tau.double())
                    examples=[dict(candidate=i,validation=phys[j],fp64_score=float(gold[i,j]),
                                   cutoff=float(tau[j]),fallback=(pending is None or bool(pending[i,j])))
                              for i,j in torch.nonzero(dif)[:12].tolist()]
                    base.emit('result',q=q,offset=off,query_ids=phys,cut=cut,method=name,accepted=dec.sum(0).tolist(),
                              thresholds=tau.tolist(),median_ms=statistics.median(times[name]),samples_ms=times[name],
                              mandatory_rows=force,entered_at_stage=enters,carried_to_stage=carry,probe_class_evals=reads,
                              full_candidate_rows=union,full_class_evals=union*len(w),compacted_old_logit_elements=copied,
                              fallback_pairs=None if pending is None else int(pending.sum()),
                              differing_fallback_rows=None if pending is None else int((pending.any(1)!=reference_pending).sum()),
                              fp64_disagreements=int(dif.sum()),dense_disagreements=int((dec!=ref).sum()),
                              early_fp64_disagreements=None if pending is None else int((dif&~pending).sum()),
                              mismatch_examples=examples)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trace',required=True)
    p.add_argument('--device',default='cpu')
    p.add_argument('--rows',type=int)
    p.add_argument('--layout',choices=['consecutive','parent-strided'],default='parent-strided')
    p.add_argument('--positions-per-parent',type=int,default=12)
    p.add_argument('--offsets',nargs='+',type=int,default=[0,48])
    p.add_argument('--queries',nargs='+',type=int,default=[4,8,16])
    p.add_argument('--stages',nargs='+',type=int,default=[256,2048,8192])
    p.add_argument('--rank',type=int,default=128)
    p.add_argument('--cutoffs',nargs='+',default=['zero','.90'])
    p.add_argument('--repeats',type=int,default=5)
    args=p.parse_args()
    if (min(args.stages+args.queries+[args.repeats,args.rank,args.positions_per_parent])<1 or
        args.stages!=sorted(set(args.stages)) or min(args.offsets)<0 or
        args.rows is not None and args.rows<1 or any(c!='zero' and not 0<float(c)<1 for c in args.cutoffs)):
        p.error('invalid counts, stages, offsets or quantiles')
    run(args)
