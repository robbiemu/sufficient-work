#!/usr/bin/env python3
"""Replay one cutoff on alignment with the arithmetic mean validation gradient."""
import argparse
from pathlib import Path
import random
import statistics
import sys
import time

import numpy as np
import torch
from torch.nn.functional import linear

sys.path.append(str(Path(__file__).resolve().parent.parent / 'joint'))
import replay_tc_shared_pivots as s
from replay_tc_staged_pivots import validation_order


def plan_base(w, b, u, labels, k, rank):
    positive = u.clamp_min(0)
    norm = positive.topk(rank, dim=1).values[:, -1:].clamp_min(torch.finfo(u.dtype).tiny)
    priority = (positive / norm).amax(0)
    priority[labels] = torch.inf
    ids = torch.argsort(priority, descending=True, stable=True)[:k].contiguous()
    mask = torch.ones(w.shape[0], device=w.device, dtype=torch.bool)
    mask[ids] = False
    tail = torch.where(mask)[0]
    p = u[:, ids].contiguous()
    low, high = torch.aminmax(u[:, tail], dim=1)
    return (ids, tail, w[ids], None if b is None else b[ids], p, p.abs(), low, high)


def plan_groups(coeff):
    # The tail contains no negative label residuals once every label is forced.
    owner = coeff.argmax(0)
    # Extrema are grouped by the largest raw validation probability; drop empty groups.
    bins = owner[None, :].expand_as(coeff)
    shape = (len(coeff), len(coeff))
    lows = coeff.new_full(shape, torch.inf).scatter_reduce_(1, bins, coeff, reduce='amin')
    highs = coeff.new_full(shape, -torch.inf).scatter_reduce_(1, bins, coeff, reduce='amax')
    keep = torch.isfinite(lows[0])
    return lows[:, keep].contiguous(), highs[:, keep].contiguous()


def features(x, v, bias):
    return (x @ v.T + int(bias)) / len(v)


def interval(method, h, cy, cond, p, ap, low, high, groups):
    pivot = cond @ p.T
    # h already contains 1/Q; cy is the full residual for the candidate label.
    shift = (h * cy).sum(1)
    if method == 'independent':
        a = h * torch.minimum(pivot, low)
        z = h * torch.maximum(pivot, high)
        lo, hi = torch.minimum(a, z).sum(1), torch.maximum(a, z).sum(1)
    else:
        observed = (h * pivot).sum(1)
        if method == 'combined':
            a, z = h * low, h * high
            tail_lo, tail_hi = torch.minimum(a, z).sum(1), torch.maximum(a, z).sum(1)
        else:
            gl, gu = groups
            hp, hn = h.clamp_min(0), h.clamp_max(0)
            tail_lo = (hp @ gl + hn @ gu).amin(1)
            tail_hi = (hp @ gu + hn @ gl).amax(1)
        lo, hi = torch.minimum(observed, tail_lo), torch.maximum(observed, tail_hi)
    scale = (h.abs() * (cy.abs() + (cond @ ap.T) + torch.maximum(low.abs(), high.abs()))).sum(1)
    return lo - shift, hi - shift, scale


def dense(x, y, w, b, v, u):
    h = features(x, v, b is not None)
    return (h * (linear(x, w, b).softmax(1) @ u.T - u[:, y].T)).sum(1)


def screen(method, x, y, w, b, v, u, cutoff, plan, groups):
    _, _, wp, bp, p, ap, low, high = plan
    h = features(x, v, b is not None)
    cy = u[:, y].T
    cond = linear(x, wp, bp).softmax(1)
    lo, hi, scale = interval(method, h, cy, cond, p, ap, low, high, groups)
    yes, no = s.flags(lo-cutoff, hi-cutoff, scale+abs(cutoff))
    pending = ~(yes | no)
    idx = torch.where(pending)[0]
    if len(idx):
        prob = linear(x[idx], w, b).softmax(1)
        yes[idx] = (h[idx] * (prob @ u.T - cy[idx])).sum(1) > cutoff
    return yes, pending


def diagnostic(w, b, x, y, v, vy, ids, tail, cuts):
    ww = w.double()
    bb = None if b is None else b.double()
    vv = v.double()
    uu = s.residual(vv, vy, ww, bb)
    p = uu[:,ids].contiguous()
    t = uu[:,tail].contiguous()
    low, high = torch.aminmax(t, dim=1)
    groups = plan_groups(t)
    wp, bp = ww[ids], None if b is None else bb[ids]
    names = ['independent','combined','grouped','exact_support']
    scores = []
    intervals = {m:[] for m in names}
    for xx, yy in zip(x.split(32), y.split(32)):
        xx = xx.double()
        h = features(xx, vv, b is not None)
        cy = uu[:, yy].T
        cond = linear(xx, wp, bp).softmax(1)
        for m in names[:-1]:
            lo, hi, _ = interval(m,h,cy,cond,p,p.abs(),low,high,groups)
            intervals[m].append((lo,hi))
        observed = (h * (cond @ p.T)).sum(1)
        mins, maxs = torch.aminmax(h @ t, dim=1)
        shift = (h * cy).sum(1)
        intervals['exact_support'].append((torch.minimum(observed,mins)-shift,torch.maximum(observed,maxs)-shift))
        scores.append(s.scores(linear(xx,ww,bb).softmax(1),xx@vv.T+int(bb is not None),uu,yy).mean(1))
    scores = torch.cat(scores)
    records = []
    previous = None
    for m in names:
        lo, hi = (torch.cat(z) for z in zip(*intervals[m]))
        containment = torch.maximum(lo-scores,scores-hi).clamp_min(0).amax()
        excess = None if previous is None else float(torch.maximum(previous[0]-lo,hi-previous[1]).clamp_min(0).amax())
        pending = {}
        for name, cutoff in cuts.items():
            # Finite logits give a strict interior score for nonconstant exact support.
            below = lo < cutoff if m == 'exact_support' else lo <= cutoff
            pending[name] = int((below & (hi > cutoff)).sum())
        records.append(dict(method=m,mean_width=float((hi-lo).mean()),median_width=float((hi-lo).median()),
                            containment_excess=float(containment),nesting_excess=excess,
                            ideal_pending=pending))
        previous = lo,hi
    return scores,records


@torch.inference_mode()
def run(a):
    dev = torch.device(a.device)
    if dev.type == 'cuda':
        torch.backends.cuda.matmul.allow_tf32 = False
    def timed(f):
        if dev.type=='cuda': torch.cuda.synchronize(dev)
        start=time.perf_counter()
        value=f()
        if dev.type=='cuda': torch.cuda.synchronize(dev)
        return value,(time.perf_counter()-start)*1000
    def bench(f):
        f()
        samples=[timed(f) for _ in range(a.repeats)]
        return samples[-1][0],statistics.median(t for _,t in samples)
    with np.load(a.trace,allow_pickle=False) as trace:
        def get(k):
            return torch.from_numpy(trace[k]).to(dev)
        w=get('W').float()
        b=get('b').float() if 'b' in trace else None
        x,y=get('candidate_h')[:a.rows].float(),get('candidate_labels')[:a.rows].long()
        vs,ys=get('validation_h').float(),get('validation_labels').long()
        tx,ty=get('tune_h').float(),get('tune_labels').long()
    n,c,d=len(x),*w.shape
    order=validation_order(len(vs),'parent-strided',a.positions_per_parent)
    if min(a.queries+a.pivots+[a.rank,a.repeats])<=0 or min(a.offsets)<0 or max(a.offsets)+max(a.queries)>len(vs) or min(a.pivots)<max(a.queries) or max(a.pivots)>=c or a.rank>c:
        raise ValueError('invalid queries, offsets, pivots, rank or repeats')
    s.emit('setup',trace=Path(a.trace).name,n=n,c=c,d=d,tuning=len(tx),validation=len(vs),
           device=str(dev),hardware=torch.cuda.get_device_name(dev) if dev.type=='cuda' else 'CPU',
           torch=torch.__version__,rank=a.rank,repeats=a.repeats,positions_per_parent=a.positions_per_parent,
           tf32=False,score='alignment with arithmetic mean of fixed validation gradients')
    for off in a.offsets:
        for q in a.queries:
            phys=order[off:off+q]
            v,vy=vs[phys],ys[phys]
            u,ums=bench(lambda:s.residual(v,vy,w,b))
            tau,tms=bench(lambda:torch.quantile(dense(tx,ty,w,b,v,u),0.90))
            cuts={'zero':0.0,'.90':float(tau)}
            s.emit('bundle',offset=off,q=q,query_ids=phys,labels=vy.tolist(),cutoffs=cuts,
                   validation_ms=ums,tuning_ms=tms,validation_bytes=s.nbytes(u))
            for k in a.pivots:
                plan,plan_ms=bench(lambda:plan_base(w,b,u,vy,k,a.rank))
                ids,tail,*_=plan
                assert bool(torch.isin(vy,ids).all())
                gr,gr_ms=bench(lambda:plan_groups(u[:,tail]))
                # tail/ids are retained to audit the fixed plan; screening uses only the remaining tensors.
                s.emit('plan',offset=off,q=q,k=k,plan_ms=plan_ms,group_extra_ms=gr_ms,group_count=gr[0].shape[1],
                       screen_bytes=s.nbytes(*plan[2:]),group_extra_bytes=s.nbytes(*gr),index_bytes=s.nbytes(ids,tail))
                gold,details=diagnostic(w,b,x,y,v,vy,ids,tail,cuts)
                s.emit('fp64_geometry',offset=off,q=q,k=k,methods=details,
                       exact_support_scalar_products=n*(c-k)*q,oracle_untimed=True)
                for cut,t in cuts.items():
                    ref=gold>t
                    funcs={'dense':lambda:(dense(x,y,w,b,v,u)>t,None)}
                    for method in ('independent','combined','grouped'):
                        funcs[method]=lambda m=method:screen(m,x,y,w,b,v,u,t,plan,gr)
                    for f in funcs.values(): f()
                    out,times={},{m:[] for m in funcs}
                    rng=random.Random(741+q+k+off)
                    for _ in range(a.repeats):
                        methods=list(funcs)
                        rng.shuffle(methods)
                        for m in methods:
                            out[m],ms=timed(funcs[m])
                            times[m].append(ms)
                    for m,(decision,pending) in out.items():
                        fallback=n if pending is None else int(pending.sum())
                        charge=0 if pending is None else plan_ms+(gr_ms if m=='grouped' else 0)
                        bad=decision!=ref
                        s.emit('result',offset=off,q=q,k=k,cut=cut,cutoff=t,method=m,accepted=int(decision.sum()),
                               fp64_accepted=int(ref.sum()),fallback=fallback,plan_ms=charge,
                               probe_class_evals=0 if pending is None else n*k,
                               full_class_evals=fallback*c,ms=statistics.median(times[m]),ms_samples=times[m],
                               fp64_disagreements=int(bad.sum()),early_fp64_disagreements=0 if pending is None else int((bad&~pending).sum()),
                               dense_disagreements=int((decision!=out['dense'][0]).sum()))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--trace',required=True)
    ap.add_argument('--device',default='cpu')
    ap.add_argument('--queries',type=int,nargs='+',default=[4,16])
    ap.add_argument('--offsets',type=int,nargs='+',default=[0])
    ap.add_argument('--pivots',type=int,nargs='+',default=[256,2048])
    ap.add_argument('--rank',type=int,default=128)
    ap.add_argument('--repeats',type=int,default=5)
    ap.add_argument('--positions-per-parent',type=int,default=12)
    ap.add_argument('--rows',type=int,default=None)
    run(ap.parse_args())
