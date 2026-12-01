#!/usr/bin/env python3
"""A common pivot head for frozen bundles of pairwise gradient-alignment decisions."""
import argparse
import json
import math
import random
import statistics
import time
from pathlib import Path

import numpy as np
import torch
from torch.nn.functional import linear


def emit(kind, **fields):
    print(json.dumps(dict(kind=kind, **fields), allow_nan=False), flush=True)


def nbytes(*arrays):
    return sum(a.numel() * a.element_size() for a in arrays if a is not None)


def residual(v, labels, w, b):
    u = linear(v, w, b).softmax(1)
    u[torch.arange(len(v), device=v.device), labels] -= 1
    return u


def scores(p, h, u, y):
    return h * (p @ u.T - u[:, y].T)


def flags(lo, hi, scale):
    # A working-precision abstention guard. All decisions are independently replayed.
    margin = 64 * torch.finfo(scale.dtype).eps * scale + torch.finfo(scale.dtype).tiny
    finite = torch.isfinite(lo) & torch.isfinite(hi) & torch.isfinite(margin) & (lo <= hi)
    return (lo > margin) & finite, (hi < -margin) & finite


def classify(h, cy, tau, lo, hi, extra=0):
    a, b = h * (lo - cy) - tau, h * (hi - cy) - tau
    scale = h.abs() * (cy.abs() + torch.maximum(lo.abs(), hi.abs()) + extra) + tau.abs()
    return flags(torch.minimum(a, b), torch.maximum(a, b), scale)


def bundle_plan(w, b, u, labels, k):
    # Equalize each direction by its K/Q-th largest positive coefficient.
    # Every label is forced in. After collecting them the remaining pivots
    # minimize the maximum scaled omitted coefficient for this fixed budget.
    c = w.shape[0]
    positive = u.clamp_min(0)
    norm = positive.topk(max(1, k // len(u)), dim=1).values[:, -1:]
    priority = (positive / norm.clamp_min(torch.finfo(u.dtype).tiny)).amax(0)
    priority[labels] = torch.inf
    ids = priority.topk(k).indices.sort().values
    masked = u.clone()
    masked[:, ids] = torch.inf
    lo = masked.amin(1)
    masked[:, ids] = -torch.inf
    hi = masked.amax(1)
    return dict(w=w[ids], b=None if b is None else b[ids], u=u[:, ids].contiguous(),
                lo=lo, hi=hi, tail=c-k)


def tail_center(plan, head_sum, bias_sum):
    # A one-time head-only reduction is charged separately.
    k = plan['tail']
    center = (head_sum - plan['w'].sum(0, keepdim=True)) / k
    bias = None if bias_sum is None else (bias_sum - plan['b'].sum()).reshape(1) / k
    return center, bias


def shared(mode, w, b, x, y, v, u, tau, p, center, z):
    h = x @ v.T + int(b is not None)
    cy = u[:, y].T
    observed = linear(x, p['w'], p['b'])
    lo, hi = p['lo'], p['hi']
    if mode == 'warm':
        known = (observed - z[:, None]).exp()
        weighted = known @ p['u'].T
        mass = known.sum(1, keepdim=True)
        remain = 1 - mass
        low, high = weighted + remain * lo, weighted + remain * hi
        # Track cancellation in both weighted dot and 1 - mass.
        absdot = known @ p['u'].abs().T
        error_scale = absdot + (1 + mass) * torch.maximum(lo.abs(), hi.abs())
        valid = (remain >= 0) & (remain <= 1)
    else:
        cond = observed.softmax(1)
        weighted = cond @ p['u'].T
        absdot = cond @ p['u'].abs().T
        if mode == 'jensen':
            log_tail_lower = linear(x, *center) + math.log(p['tail'])
            cap = torch.sigmoid(observed.logsumexp(1, keepdim=True) - log_tail_lower)
            low = torch.minimum(lo, cap * weighted + (1 - cap) * lo)
            high = torch.maximum(hi, cap * weighted + (1 - cap) * hi)
        else:
            low, high = torch.minimum(lo, weighted), torch.maximum(hi, weighted)
        valid = torch.isfinite(weighted)
        error_scale = absdot + torch.maximum(lo.abs(), hi.abs())
    yes, no = classify(h, cy, tau, low, high, error_scale)
    yes, no = yes & valid, no & valid
    return finish(yes, ~(yes | no), w, b, x, y, h, u, tau), len(x)*len(p['w'])


def individual_plan(u, labels, k):
    plans = []
    for coeff, label in zip(u, labels.tolist()):
        start = label // k * k
        end = min(start + k, len(coeff))
        tail = torch.cat([coeff[:start], coeff[end:]])
        plans.append((start, end, coeff.amin(), coeff.amax(), tail.amin(), tail.amax()))
    return plans


def individual(mode, w, b, x, y, v, u, tau, plans, z):
    h = x @ v.T + int(b is not None)
    result = torch.zeros_like(h, dtype=torch.bool)
    pending = torch.zeros_like(result)
    reads = 0
    for j, (start, end, vmin, vmax, lo, hi) in enumerate(plans):
        hh, cy = h[:, j], u[j, y]
        yes, no = classify(hh, cy, tau[j], vmin, vmax)
        result[:, j] = yes
        ids = torch.where(~(yes | no))[0]
        if not len(ids):
            continue
        observed = linear(x[ids], w[start:end], None if b is None else b[start:end])
        coeff, hh, cy = u[j, start:end], hh[ids], cy[ids]
        reads += len(ids) * (end-start)
        if mode == 'block_warm':
            known = (observed - z[ids, None]).exp()
            dot = known @ coeff
            mass = known.sum(1)
            remain = 1 - mass
            a, zed = dot + remain*lo, dot + remain*hi
            yes, no = classify(hh, cy, tau[j], a, zed, known @ coeff.abs() +
                               (1 + mass)*torch.maximum(lo.abs(), hi.abs()))
            yes, no = yes & (remain >= 0), no & (remain >= 0)
        else:
            masses = (observed-observed.amax(1, keepdim=True)).exp()
            shift = hh*cy + tau[j]
            partial = (masses * (hh[:, None]*coeff - shift[:, None])).sum(1)
            scale = (masses * (hh.abs()[:, None]*coeff.abs() + shift.abs()[:, None])).sum(1)
            py, pn = flags(partial, partial, scale)
            a, zed = hh*lo-shift, hh*hi-shift
            guard = 64*torch.finfo(h.dtype).eps*(shift.abs() + hh.abs()*torch.maximum(lo.abs(),hi.abs()))
            yes, no = py & (torch.minimum(a,zed)>guard), pn & (torch.maximum(a,zed)<-guard)
        result[ids, j] = yes
        pending[ids, j] = ~(yes | no)
    return finish(result, pending, w, b, x, y, h, u, tau), reads


def finish(yes, pending, w, b, x, y, h, u, tau):
    ids = torch.where(pending.any(1))[0]
    if len(ids):
        p = linear(x[ids], w, b).softmax(1)
        yes[ids] = torch.where(pending[ids], scores(p, h[ids], u, y[ids]) > tau, yes[ids])
    return yes, pending, len(ids)


def audit_scores(w,b,x,y,v,vy):
    # Split the candidate batch only, share its logits across every queried direction.
    ww, bb, vv = w.double(), None if b is None else b.double(), v.double()
    uu = residual(vv, vy, ww, bb)
    rows = []
    for start in range(0,len(x),32):
        xx = x[start:start+32].double()
        rows.append(scores(linear(xx,ww,bb).softmax(1), xx@vv.T+int(b is not None),
                           uu, y[start:start+len(xx)]))
    return torch.cat(rows)


@torch.inference_mode()
def run(a):
    dev = torch.device(a.device)
    if dev.type == 'cuda':
        torch.backends.cuda.matmul.allow_tf32 = False
    def sync():
        if dev.type == 'cuda':
            torch.cuda.synchronize(dev)
    def sample(fn):
        sync()
        t = time.perf_counter()
        out = fn()
        sync()
        return out, (time.perf_counter()-t)*1000
    def bench(fn):
        fn()
        times = []
        for _ in range(a.repeats):
            out, t = sample(fn)
            times.append(t)
        return out, statistics.median(times)
    with np.load(a.trace, allow_pickle=False) as trace:
        def get(key):
            return torch.as_tensor(trace[key],device=dev)
        w = get('W').float()
        b = get('b').float() if 'b' in trace else None
        x, y = get('candidate_h')[:a.rows].float(), get('candidate_labels')[:a.rows].long()
        vs, vys = get('validation_h').float(), get('validation_labels').long()
        tx, ty = get('tune_h').float(), get('tune_labels').long()
    n, c, d = len(x), *w.shape
    if max(a.offsets)+max(a.queries)>len(vs) or min(a.pivots)<max(a.queries) or max(a.pivots)>=c or not 0<a.block<c:
        raise ValueError('need valid validation slices and Q <= pivots < C, block < C')
    dirs = sorted({i for start in a.offsets for i in range(start,start+max(a.queries))})
    audit = audit_scores(w,b,x,y,vs[dirs],vys[dirs])
    has_warm = bool({'warm','block_warm'} & set(a.modes))
    z, z_ms = bench(lambda:linear(x,w,b).logsumexp(1)) if has_warm else (None,0)
    sums, sum_ms = bench(lambda:(w.sum(0,keepdim=True), None if b is None else b.sum())) if 'jensen' in a.modes else ((None,None),0)
    emit('setup',trace=Path(a.trace).name, n=n, c=c, d=d, validation=len(vs), tuning=len(tx),
         bias=b is not None, audited_fp64_candidates=n, audit_directions=dirs, repeats=a.repeats,
         device=str(dev),hardware=torch.cuda.get_device_name(dev) if dev.type=='cuda' else 'CPU',
         torch=torch.__version__, dtype='float32', tf32=False, logz_ms=z_ms, logz_bytes=nbytes(z),
         head_sum_ms=sum_ms, head_sum_bytes=nbytes(*sums))
    for offset in a.offsets:
        for q in a.queries:
            v, vy = vs[offset:offset+q], vys[offset:offset+q]
            gold = audit[:,[dirs.index(j) for j in range(offset,offset+q)]]
            u, u_ms = bench(lambda:residual(v,vy,w,b))
            def tune():
                s = scores(linear(tx,w,b).softmax(1),tx@v.T+int(b is not None),u,ty)
                return [s.new_zeros(q) if cut=='zero' else torch.quantile(s,float(cut),dim=0) for cut in a.cutoffs]
            taus, tau_ms = bench(tune)
            orig, orig_ms = bench(lambda:individual_plan(u,vy,a.block)) if any(m.startswith('block') for m in a.modes) else ([],0)
            emit('bundle',offset=offset,q=q, validation_labels=vy.tolist(),query_ms=u_ms, tune_ms=tau_ms,
                 query_bytes=nbytes(u), block_plan_ms=orig_ms,block_plan_bytes=nbytes(*(t for p in orig for t in p[2:])))
            packed = {}
            for k in a.pivots:
                p, plan_ms = bench(lambda:bundle_plan(w,b,u,vy,k))
                center, center_ms = bench(lambda:tail_center(p,*sums)) if 'jensen' in a.modes else ((None,None),0)
                packed[k] = p,center,plan_ms,center_ms
                emit('plan',offset=offset,q=q,k=k,pack_ms=plan_ms,tail_center_ms=center_ms,
                     packed_bytes=nbytes(*(v for v in p.values() if isinstance(v,torch.Tensor))),
                     tail_center_bytes=nbytes(*center))
            for cut, tau in zip(a.cutoffs,taus):
                ref64 = gold > tau.double()
                def cold_dense():
                    return scores(linear(x,w,b).softmax(1),x@v.T+int(b is not None),u,y)>tau
                funcs = {'dense':cold_dense}
                if has_warm:
                    funcs['dense_z'] = lambda:scores((linear(x,w,b)-z[:,None]).exp(),x@v.T+int(b is not None),u,y)>tau
                for mode in a.modes:
                    if mode.startswith('block'):
                        funcs[mode] = lambda m=mode:individual(m,w,b,x,y,v,u,tau,orig,z)
                    else:
                        for k in a.pivots:
                            p,center,_,_ = packed[k]
                            funcs[f'{mode}_{k}'] = lambda m=mode, plan=p, cent=center:shared(m,w,b,x,y,v,u,tau,plan,cent,z)
                # Keep probability-table lifetime disjoint from the timed cold screen.
                if a.probability:
                    prob, prob_ms = bench(lambda:linear(x,w,b).softmax(1))
                    _, contract_ms = bench(lambda:scores(prob,x@v.T+int(b is not None),u,y)>tau)
                    emit('resident_probability',q=q,offset=offset,cut=cut,table_build_ms=prob_ms,
                         table_bytes=nbytes(prob),contract_ms=contract_ms)
                    del prob
                timings = {key:[] for key in funcs}
                outputs = {}
                rng = random.Random(1247+offset+q)
                for fn in funcs.values():
                    fn()
                for rep in range(a.repeats):
                    order = list(funcs)
                    rng.shuffle(order)
                    for key in order:
                        outputs[key], t = sample(funcs[key])
                        timings[key].append(t)
                ref = outputs['dense']
                for key,out in outputs.items():
                    if key.startswith('dense'):
                        dec,pending,union,reads = out,None,n,0
                    else:
                        (dec,pending,union),reads = out
                    bad = dec != ref64
                    examples = []
                    for i,j in torch.nonzero(bad)[:12].tolist():
                        examples.append(dict(candidate=i,validation=offset+j,fp64_score=gold[i,j].item(),
                                             cutoff=tau[j].item(),fallback=(pending is None or bool(pending[i,j]))))
                    setup = 0
                    if key.startswith('block'):
                        setup = orig_ms
                    elif not key.startswith('dense'):
                        k = int(key.rsplit('_',1)[1])
                        setup = packed[k][2] + (sum_ms+packed[k][3] if key.startswith('jensen') else 0)
                    warm = key.startswith('warm') or key in ('block_warm','dense_z')
                    emit('result',offset=offset,q=q,cut=cut,method=key,thresholds=tau.tolist(),
                         accepted=dec.sum(0).tolist(),accepted_fp64=ref64.sum(0).tolist(),
                         elapsed_ms=statistics.median(timings[key]),ms_samples=timings[key],
                         plan_ms=setup,cache_build_ms=z_ms if warm else 0,
                         cache_build_class_evals=n*c if warm else 0,probe_class_evals=reads,
                         center_row_evals=n if key.startswith('jensen') else 0,
                         full_candidate_rows=union,full_class_evals=union*c,
                         fallback_pairs=None if pending is None else int(pending.sum()),
                         fallback_per_query=None if pending is None else pending.sum(0).tolist(),
                         dense_disagreements=int((dec!=ref).sum()),fp64_disagreements=int(bad.sum()),
                         early_fp64_disagreements=None if pending is None else int((bad&~pending).sum()),
                         mismatch_examples=examples)
if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--trace',required=True)
    ap.add_argument('--device',default='cpu')
    ap.add_argument('--rows',type=int,default=None)
    ap.add_argument('--queries',type=int,nargs='+',default=[1,4,8,16])
    ap.add_argument('--offsets',type=int,nargs='+',default=[0,48])
    ap.add_argument('--pivots',type=int,nargs='+',default=[1024])
    ap.add_argument('--block',type=int,default=128)
    ap.add_argument('--repeats',type=int,default=5)
    ap.add_argument('--cutoffs',nargs='+',default=['zero','.90'])
    ap.add_argument('--modes',nargs='+',choices=['cold','jensen','warm','block_sign','block_warm'],
                    default=['cold','jensen','warm','block_sign','block_warm'])
    ap.add_argument('--probability',action='store_true')
    args=ap.parse_args()
    if (min(args.queries+args.pivots+[args.repeats])<1 or min(args.offsets)<0 or
        (args.rows is not None and args.rows<1) or any(c!='zero' and not 0<float(c)<1 for c in args.cutoffs)):
        ap.error('invalid count, offset, or cutoff')
    run(args)
