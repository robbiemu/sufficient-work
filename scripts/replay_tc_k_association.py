#!/usr/bin/env python3
"""K first mixed moment transferred to contiguous T2 head blocks. Run beside replay_tc_t2.py."""
import argparse
import math
from fractions import Fraction as F

import torch
import replay_tc_t2 as t2


def exact():
    # Orthogonal unit x,v, trainable zero bias gives H=1. Columns of the head
    # are the logs of candidate and validation masses, respectively.
    u = [F(-6, 7), F(2, 7), F(1, 7), F(3, 7)]
    tau = -u[1]
    observed = u[0] + u[1] / 2
    aligned = observed + u[2] / 4 + 4*u[3]
    reversed_pair = observed + 4*u[2] + u[3]/4
    # Mean candidate tail logit is 0. In both completions the Euclidean head
    # radius is sqrt((2 log 2)^2 + (log(3)/2)^2), between 2 and 3 base-two units.
    # Geometry lower endpoint uses Jensen exactly. Its upper is at least this:
    geometry_lo = observed + 2*u[2]
    geometry_hi_lb = observed + (F(4) + F(1,4))*u[3]
    # Aligned weighted logit mean is log 2. The weighted Jensen bound is rational.
    mixed_lo = observed + 2*(u[2]+u[3])
    assert geometry_lo < 0 < geometry_hi_lb
    assert observed < 0 < min(u[2:]) and min(u) < 0 < max(u)
    assert reversed_pair < 0 < mixed_lo <= aligned
    t2.emit("exact_witness", threshold=str(tau), known_signed=str(observed),
            ordinary_lower=str(geometry_lo), ordinary_upper_at_least=str(geometry_hi_lb),
            aligned_weighted_jensen_lower=str(mixed_lo), aligned_numerator=str(aligned),
            swapped_numerator=str(reversed_pair), signs=[True,False])


def add_query_metadata(plan, coeff, w, b, k, mode):
    """Build sums and normalized mixed first moments without replicating the head."""
    sums, centers, offsets = [], [], []
    def append(c, weights, bias):
        mass = c.sum(dim=1)
        sums.append(mass)
        if mode == "association":
            normalized = c / torch.where(mass > 0, mass, 1)[:, None]
            centers.append(torch.bmm(normalized.unsqueeze(1), weights).squeeze(1))
            if bias is not None:
                offsets.append((normalized*bias).sum(dim=1))
    full = len(w)//k*k
    positive = coeff.clamp_min(0)
    if full:
        append(positive[:full].reshape(-1,k), w[:full].reshape(-1,k,w.shape[1]),
               None if b is None else b[:full].reshape(-1,k))
    if full < len(w):
        append(positive[full:].unsqueeze(0), w[full:].unsqueeze(0),
               None if b is None else b[full:].unsqueeze(0))
    plan['totals'] = torch.cat(sums)
    plan['totals'][plan['group']] = 0
    if centers:
        plan['weighted_w'] = torch.cat(centers)
    if offsets:
        plan['weighted_b'] = torch.cat(offsets)


def refinement(mode, x, h, shift, w, b, coeff, plan, geom, known):
    means, radii, bias, spread = geom
    g = plan['group']
    center = t2.logits(x, means, bias)
    r = x.norm(dim=1)[:, None] * radii
    if spread is not None:
        r = r + spread
    top = center + torch.logaddexp(r, -r) - math.log(2)
    top[:,g] = -torch.inf
    offset = torch.maximum(known.amax(dim=1), top.amax(dim=1))[:,None]
    probs = (known-offset).exp()
    opened = coeff[plan['start']:plan['end']]
    observed = (probs*(h[:,None]*opened-shift[:,None])).sum(dim=1)
    scale = (probs*(h.abs()[:,None]*opened.abs()+shift.abs()[:,None])).sum(dim=1)
    center[:,g] = -torch.inf
    mlo = (center-offset).exp() * plan['sizes']
    mhi = (top-offset).exp() * plan['sizes']
    low, high = t2.endpoints(h[:,None],plan['mins'],plan['maxs'],shift[:,None])
    lb = low * torch.where(low >= 0, mlo, mhi)
    ub = high * torch.where(high <= 0, mlo, mhi)
    if mode in ('totals', 'association'):
        minus = (center-r-offset).exp()
        plus = (center+r-offset).exp()
        a = plan['totals']
        if mode == 'association':
            weighted = t2.logits(x,plan['weighted_w'],plan.get('weighted_b'))
            weighted[:,g] = -torch.inf
            lam = (0.5 + (weighted-center)/(2*torch.where(r>0,r,1))).clamp(0,1)
            lam[:,g] = 0.5
            ulo = a*(weighted-offset).exp()
            uhi = a*((1-lam)*minus+lam*plus)
        else:
            ulo, uhi = a*minus, a*plus
        hh, ss = h[:,None], shift[:,None]
        mix_lo = hh*torch.where(hh>=0,ulo,uhi) - ss*torch.where(ss>=0,mhi,mlo)
        mix_hi = hh*torch.where(hh>=0,uhi,ulo) - ss*torch.where(ss>=0,mlo,mhi)
        lb, ub = torch.maximum(lb,mix_lo), torch.minimum(ub,mix_hi)
    # The coefficient-extrema mass cap dominates the magnitude of each true term.
    scale += (mhi*(h.abs()[:,None]*torch.maximum(plan['mins'].abs(),plan['maxs'].abs())
                    +shift.abs()[:,None])).sum(dim=1)
    lo, hi = observed+lb.sum(dim=1), observed+ub.sum(dim=1)
    yes, no = t2.flags(lo, hi, scale)
    return yes & (lo<=hi), no & (lo<=hi)


def screen(mode,w,b,x,y,v,u,tau,plans,geom):
    hd = x@v.T + int(b is not None)
    out = torch.zeros_like(hd,dtype=torch.bool)
    pending = torch.zeros_like(out)
    reads = refined = 0
    for j,p in enumerate(plans):
        h, cy, coeff = hd[:,j], u[j,y], u[j]
        shift = h*cy+tau[j]
        low, high = t2.endpoints(h,p['umin'],p['umax'],shift)
        yes,no = t2.flags(low,high,h.abs()*(torch.maximum(p['umin'].abs(),p['umax'].abs())+
                                      cy.abs())+tau[j].abs())
        out[:,j] = yes
        ids = torch.where(~(yes|no))[0]
        if not len(ids):
            continue
        a,z = p['start'],p['end']
        xx,hh,ss = x[ids],h[ids],shift[ids]
        known = t2.logits(xx,w[a:z],None if b is None else b[a:z])
        reads += len(ids)*(z-a)
        mass = (known-known.amax(dim=1,keepdim=True)).exp()
        partial = (mass*(hh[:,None]*coeff[a:z]-ss[:,None])).sum(dim=1)
        scale = (mass*(hh.abs()[:,None]*coeff[a:z].abs()+ss.abs()[:,None])).sum(dim=1)
        sy,sn = t2.flags(partial,partial,scale)
        tlo,thi = t2.endpoints(hh,p['tmin'],p['tmax'],ss)
        guard = 64*torch.finfo(x.dtype).eps*(ss.abs()+hh.abs()*
                                              torch.maximum(p['tmin'].abs(),p['tmax'].abs()))
        sy, sn = sy & (tlo>guard), sn & (thi < -guard)
        out[ids,j] = sy
        left = torch.where(~(sy|sn))[0]
        remaining = ids[left]
        if mode != 'sign' and len(left):
            refined += len(left)
            yes,no = refinement(mode,xx[left],hh[left],ss[left],w,b,coeff,p,geom,known[left])
            out[remaining,j] = yes
            pending[remaining,j] = ~(yes|no)
        else:
            pending[remaining,j] = True
    union = torch.where(pending.any(dim=1))[0]
    if len(union):
        p = t2.logits(x[union],w,b).softmax(dim=1)
        result = t2.scores(p,hd[union],u,y[union])>tau
        out[union] = torch.where(pending[union],result,out[union])
    return out,pending,reads,refined,len(union)


@torch.inference_mode()
def run(args):
    device = torch.device(args.device)
    if device.type=='cuda':
        torch.backends.cuda.matmul.allow_tf32=False
    timed = lambda fn:t2.benchmark(fn,device,args.repeats)
    w,b,x,y,v,vy,tune = t2.inputs(args,device)
    n,c,d,q = len(x),len(w),w.shape[1],len(v)
    k = min(args.block,c-1)
    g = math.ceil(c/k)
    u,vm = timed(lambda:t2.query(v,vy,w,b))
    tau = x.new_full((q,),args.tau)
    tuning = 0
    if tune is not None:
        tx,ty = tune
        def tune_cut():
            p = t2.logits(tx,w,b).softmax(dim=1)
            return torch.quantile(t2.scores(p,tx@v.T+int(b is not None),u,ty),1-args.keep_frac,dim=0)
        tau,tuning=timed(tune_cut)
    def dense():
        return t2.scores(t2.logits(x,w,b).softmax(dim=1),x@v.T+int(b is not None),u,y)>tau
    ref,dm=timed(dense)
    geom,gm=timed(lambda:t2.geometry(w,b,k))
    wb,bb=w.double(),None if b is None else b.double()
    ud=t2.query(v.double(),vy,wb,bb)
    audit=[]
    count=min(args.audit_candidates,n)
    for start in range(0,count,16):
        xx=x[start:min(start+16,count)].double()
        audit.append(t2.scores(t2.logits(xx,wb,bb).softmax(dim=1),xx@v.double().T+
                     int(b is not None),ud,y[start:start+len(xx)])>tau.double())
    audit=torch.cat(audit)
    del wb,bb,ud
    def size(arr):
        return sum(t.numel()*t.element_size() for t in arr if isinstance(t,torch.Tensor))
    t2.emit("setup",trace=args.trace,device=str(device),hardware=torch.cuda.get_device_name(device)
            if device.type=='cuda' else 'CPU',torch=torch.__version__,dtype=str(x.dtype),tf32=False,
            repeats=args.repeats,n=n,c=c,d=d,q=q,k=k,g=g,bias=b is not None,
            validation_ms=vm,tuning_ms=tuning,thresholds=tau.tolist(),dense_shared_ms=dm,
            dense_head_rows=n*c,dense_fp64_disagreements=(audit!=ref[:count]).sum().item(),
            audit_pairs=count*q)
    for mode in ('sign','geometry','totals','association'):
        def prep():
            plans=t2.make_plans(u,vy.tolist(),k,'sign' if mode=='sign' else 'geometry')
            for p,coeff in zip(plans,u):
                p['group']=p['start']//k
                if mode in ('totals','association'):
                    add_query_metadata(p,coeff,w,b,k,mode)
            return plans
        plans,pm=timed(prep)
        (dec,pending,reads,refined,union),ms=timed(lambda:screen(
                mode,w,b,x,y,v,u,tau,plans,geom))
        t2.emit("screen",mode=mode,query_plan_ms=pm,head_build_ms=gm if mode!='sign' else 0,
                query_plan_bytes=sum(size(p.values()) for p in plans),
                head_metadata_bytes=size(geom) if mode!='sign' else 0,
                query_build_mixed_head_scalar_products=q*c*(d+int(b is not None))
                if mode=='association' else 0,query_build_extra_coefficient_sum_terms=q*c
                if mode in ('association','totals') else 0,screen_fallback_ms=ms,
                with_setup_ms=round(ms+pm+(gm if mode!='sign' else 0),4),
                fallback_pairs=pending.sum().item(),fallback_per_query=pending.sum(dim=0).tolist(),
                union_candidates=union,partial_head_rows=reads,fallback_head_rows=union*c,
                refined_pairs=refined,ordinary_center_dots=refined*g,
                mixed_center_dots=refined*g if mode=='association' else 0,
                dense_disagreements=(ref!=dec).sum().item(),
                fp64_audit_disagreements=(audit!=dec[:count]).sum().item(),
                certified_fp64_disagreements=((audit!=dec[:count])&~pending[:count]).sum().item())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--trace')
    p.add_argument('--device',default='cpu')
    p.add_argument('--exact-oracle',action='store_true')
    for name,default in [('classes',2048),('dim',64),('candidates',256),('queries',4),('tune',128),
                         ('block',128),('repeats',5),('audit-candidates',256)]:
        p.add_argument('--'+name,type=int,default=default)
    cuts=p.add_mutually_exclusive_group()
    cuts.add_argument('--tau',type=float,default=0.)
    cuts.add_argument('--keep-frac',type=float)
    args=p.parse_args()
    if min(args.classes-1,args.dim,args.candidates,args.queries,args.tune,args.block,args.repeats,
           args.audit_candidates)<1 or (args.keep_frac is not None and not 0<args.keep_frac<1):
        p.error('invalid count or keep fraction')
    if args.exact_oracle:
        exact()
    else:
        run(args)
