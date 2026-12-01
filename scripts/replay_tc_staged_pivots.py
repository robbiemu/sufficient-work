#!/usr/bin/env python3
"""Compact unresolved bundles between nested, non-overlapping cold logit probes."""
import argparse
import json
import random
import statistics
import time
from pathlib import Path

import numpy as np
import torch
from torch.nn.functional import linear
import replay_tc_shared_pivots as s


def validation_order(count, layout, positions):
    if layout == 'consecutive':
        return list(range(count))
    if count % positions:
        raise ValueError('parent-strided needs complete, equal-length parent blocks')
    parents = count // positions
    return [p*positions+t for t in range(positions) for p in range(parents)]


def prepare(w,b,u,vy,stops,rank):
    # Fix the rank scale for all policies. Stable class-ID tie-breaking guarantees nesting.
    pos = u.clamp_min(0)
    scale = pos.topk(rank,dim=1).values[:,-1:].clamp_min(torch.finfo(u.dtype).tiny)
    priority = (pos/scale).amax(0)
    priority[vy] = torch.inf
    order = torch.argsort(priority,descending=True,stable=True)
    ids = order[:stops[-1]]
    coeff = u[:,ids].contiguous()
    extrema = []
    for stop in stops:
        tail = u[:,order[stop:]]
        extrema.append(torch.aminmax(tail,dim=1))
    return (w[ids], None if b is None else b[ids],coeff,coeff.abs(),extrema)


def staged(w,b,x,y,v,u,tau,stops,plan):
    wp,bp,coeff,abscoeff,extrema = plan
    h = x@v.T+int(b is not None)
    cy = u[:,y].T
    out = torch.zeros_like(h,dtype=torch.bool)
    pending = torch.ones_like(out)
    ids = None
    xx = x
    previous, known = 0, None
    counts, undecided, copied = [], [], 0
    for j,k in enumerate(stops):
        counts.append(len(xx))
        more = linear(xx,wp[previous:k],None if bp is None else bp[previous:k])
        # Compact survivors' older logits, then normalize all seen logits jointly.
        # Each candidate/head-row dot is calculated at most once before exact fallback.
        known = more if previous == 0 else torch.cat((known,more),dim=1)
        a = known.softmax(1)
        bary = a@coeff[:,:k].T
        absdot = a@abscoeff[:,:k].T
        lo,hi = extrema[j]
        low,high = torch.minimum(bary,lo),torch.maximum(bary,hi)
        if ids is None:
            yes,no = s.classify(h,cy,tau,low,high,absdot+torch.maximum(lo.abs(),hi.abs()))
            out, pending = yes, ~(yes|no)
            undecided.append(pending)
        else:
            yes,no = s.classify(h[ids],cy[ids],tau,low,high,absdot+torch.maximum(lo.abs(),hi.abs()))
            old = pending[ids]
            out[ids] |= old&yes
            new = old&~(yes|no)
            pending[ids] = new
            undecided.append(new)
        if j+1==len(stops):
            break
        keep = torch.where(undecided[-1].any(1))[0]
        if not len(keep):
            break
        ids = keep if ids is None else ids[keep]
        xx = x[ids]
        known = known[keep]
        copied += len(keep)*k
        previous = k
    result = s.finish(out,pending,w,b,x,y,h,u,tau)
    return result, counts, copied


def plan_bytes(plan):
    wp,bp,coeff,abscoeff,extrema = plan
    return s.nbytes(wp,bp,coeff,abscoeff,*(tensor for ends in extrema for tensor in ends))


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
        start=time.perf_counter()
        out=f()
        sync()
        return out,(time.perf_counter()-start)*1000
    def bench(f):
        f()
        trials=[sample(f) for _ in range(a.repeats)]
        return trials[-1][0],statistics.median(t for _,t in trials)
    with np.load(a.trace,allow_pickle=False) as trace:
        def get(key):
            return torch.as_tensor(trace[key],device=dev)
        w=get('W').float()
        b=get('b').float() if 'b' in trace else None
        x,y=get('candidate_h')[:a.rows].float(),get('candidate_labels')[:a.rows].long()
        vs,ys=get('validation_h').float(),get('validation_labels').long()
        tx,ty=get('tune_h').float(),get('tune_labels').long()
    n,c,d=len(x),*w.shape
    if max(a.offsets)+max(a.queries)>len(vs) or min(a.stages)<max(a.queries) or max(a.stages)>=c or a.rank>c:
        raise ValueError('invalid validation slice, pivot count, or rank')
    policies=[(s,) for s in a.stages]+([tuple(a.stages)] if len(a.stages)>1 else [])
    orders={layout:validation_order(len(vs),layout,a.positions_per_parent) for layout in a.layouts}
    dirs=sorted({j for order in orders.values() for off in a.offsets for j in order[off:off+max(a.queries)]})
    audit=s.audit_scores(w,b,x,y,vs[dirs],ys[dirs])
    s.emit('setup',trace=Path(a.trace).name,n=n,c=c,d=d,validation=len(vs),tuning=len(tx),
           layout=a.layouts,offsets=a.offsets,positions_per_parent=a.positions_per_parent,
           presets=policies,scale_rank=a.rank,repeats=a.repeats,one_shot=a.one_shot,
           audited_physical_queries=dirs,tf32=False,dtype='float32',device=str(dev),
           hardware=torch.cuda.get_device_name(dev) if dev.type=='cuda' else 'CPU',torch=torch.__version__)
    for layout,order in orders.items():
        for off in a.offsets:
            for q in a.queries:
                phys=order[off:off+q]
                v,vy=vs[phys],ys[phys]
                gold=audit[:,[dirs.index(j) for j in phys]]
                u,ums=bench(lambda:s.residual(v,vy,w,b))
                def tune():
                    ss=s.scores(linear(tx,w,b).softmax(1),tx@v.T+int(b is not None),u,ty)
                    return [ss.new_zeros(q) if cut=='zero' else torch.quantile(ss,float(cut),dim=0)
                            for cut in a.cutoffs]
                taus,tms=bench(tune)
                plans={}
                for stops in policies:
                    pl,ms=bench(lambda:prepare(w,b,u,vy,stops,a.rank))
                    plans[stops]=(pl,ms)
                    s.emit('plan',layout=layout,offset=off,q=q,query_ids=phys,stops=stops,
                           validation_ms=ums,tuning_ms=tms,plan_ms=ms,plan_bytes=plan_bytes(pl))
                for cut,tau in zip(a.cutoffs,taus):
                    gold_dec=gold>tau.double()
                    funcs={'dense': lambda:s.scores(linear(x,w,b).softmax(1),x@v.T+int(b is not None),u,y)>tau}
                    for stops,(pl,_) in plans.items():
                        name='-'.join(map(str,stops))
                        funcs[name]=lambda st=stops,pl=pl:staged(w,b,x,y,v,u,tau,st,pl)
                        if a.one_shot:
                            funcs['build_'+name]=lambda st=stops:staged(w,b,x,y,v,u,tau,st,prepare(w,b,u,vy,st,a.rank))
                    for f in funcs.values():
                        f()
                    times={key:[] for key in funcs}
                    outs={}
                    rng=random.Random(4711+q+off)
                    for rep in range(a.repeats):
                        order_keys=list(funcs)
                        rng.shuffle(order_keys)
                        for k in order_keys:
                            outs[k],t=sample(funcs[k])
                            times[k].append(t)
                    ref=outs['dense']
                    for key,val in outs.items():
                        if key=='dense':
                            dec,pending,union,counts,copied,stops,prep=val,None,n,[],0,(),0
                        else:
                            (dec,pending,union),counts,copied=val
                            stops=tuple(map(int,key.removeprefix('build_').split('-')))
                            prep=plans[stops][1]
                        bad=dec!=gold_dec
                        examples=[]
                        for i,j in torch.nonzero(bad)[:20].tolist():
                            examples.append(dict(candidate=i,validation=phys[j],score64=float(gold[i,j]),
                                                 cutoff=float(tau[j]),fallback=(pending is None or bool(pending[i,j]))))
                        reads=sum(ns*(end-start) for ns,start,end in zip(counts,(0,)+stops,stops))
                        s.emit('result',layout=layout,offset=off,q=q,query_ids=phys,cut=cut,method=key,
                               stops=stops,thresholds=tau.tolist(),accepted=dec.sum(0).tolist(),
                               accepted64=gold_dec.sum(0).tolist(),ms=statistics.median(times[key]),ms_samples=times[key],
                               includes_plan=key.startswith('build_'),plan_ms=prep,probe_rows_by_stage=counts,
                               probe_class_evals=reads,compacted_prior_logit_elements=copied,
                               compacted_hidden_elements=sum(counts[1:])*d,
                               full_candidate_rows=union,full_class_evals=union*c,
                               fallback_per_query=None if pending is None else pending.sum(0).tolist(),
                               fallback_pairs=None if pending is None else int(pending.sum()),
                               dense_disagreements=int((dec!=ref).sum()),fp64_disagreements=int(bad.sum()),
                               early_fp64_disagreements=None if pending is None else int((bad&~pending).sum()),
                               mismatch_examples=examples)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trace',required=True)
    p.add_argument('--device',default='cpu')
    p.add_argument('--layouts',choices=['consecutive','parent-strided'],nargs='+',default=['parent-strided'])
    p.add_argument('--positions-per-parent',type=int,default=12)
    p.add_argument('--offsets',nargs='+',type=int,default=[0,48])
    p.add_argument('--queries',nargs='+',type=int,default=[1,4,8,16])
    p.add_argument('--stages',nargs='+',type=int,default=[256,2048,8192])
    p.add_argument('--rank',type=int,default=128)
    p.add_argument('--cutoffs',nargs='+',default=['zero','.90'])
    p.add_argument('--rows',type=int,default=None)
    p.add_argument('--one-shot',action='store_true',help='interleave additional timings including full per-bundle plan construction')
    p.add_argument('--repeats',type=int,default=5)
    args=p.parse_args()
    if (min(args.stages+args.queries+[args.repeats,args.rank,args.positions_per_parent])<1 or
        sorted(set(args.stages))!=args.stages or min(args.offsets)<0 or
        args.rows is not None and args.rows<1 or any(c!='zero' and not 0<float(c)<1 for c in args.cutoffs)):
        p.error('invalid count, sorted stage sizes, offset, or quantile')
    main(args)
