#!/usr/bin/env python3
"""Cascaded frozen-head T1 screens with reused projection blocks and exact validation-factor fallback.
Uses the published T1 accounting/FP guard code in replay_tc_t1.py beside this file or --baseline-dir.
"""
import argparse
import json
import math
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import torch


def synthetic(args, base, cast):
    c, d, m = args.classes, args.width, args.validation
    if not (args.fine < m <= min(c,d)):
        raise ValueError('synthetic validation count must be above fine rank and at most min(classes,width)')
    generator = torch.Generator().manual_seed(args.seed)
    def normal(*shape):
        return cast(torch.randn(shape, generator=generator, dtype=torch.float64))
    def rows(count):
        h = normal(count,d)
        y = torch.randint(c,(count,),generator=generator).to(h.device)
        # Zero head weights, real cross-entropy representation.
        delta = h.new_full((count,c),1/c)
        delta[torch.arange(count,device=h.device),y] -= 1
        return base.Rows(h,delta)
    candidate,tune = rows(args.rows),rows(args.tune)
    # Each validation label represented once on orthonormal scaled features.
    directions = torch.linalg.qr(normal(d,m)).Q.T
    delta = directions.new_full((m,c),1/c)
    ix = torch.arange(m,device=delta.device)
    delta[ix,ix] -= 1
    for name in ('rank-four','two-scale','decaying','flat'):
        spectrum = directions.new_ones(m)
        if name=='rank-four':
            spectrum[4:]=0
        elif name=='two-scale':
            spectrum[4:8]=0.025
            spectrum[8:]=0.0001
        elif name=='decaying':
            spectrum=(1+ix).to(directions.dtype).reciprocal()
        yield name,candidate,tune,base.Rows(spectrum[:,None]*directions,delta)


def trace(args,base,cast):
    with np.load(args.trace,allow_pickle=False) as f:
        w,b=cast(f['W']),cast(f['b']) if 'b' in f else None
        def rows(prefix,limit=None):
            h=cast(f[prefix+'_h'][:limit])
            y=torch.tensor(f[prefix+'_labels'][:limit],device=w.device,dtype=torch.long)
            return base.make_rows(w,b,h,y,args.residual_batch)
        return args.trace.name, rows('candidate',args.rows), rows('tune'), rows('validation')


def tail_from_projection(values,norm_upper,rule,unit64):
    proj_sq=values.square().sum(1).double()
    base=(1+rule.norm_error+32*unit64)*norm_upper.square()*(1+8*unit64)
    credit=(1-rule.defect)*(1-16*unit64)*proj_sq
    return rule.op*((base-credit).clamp_min_(0).add_(rule.floor).sqrt_()+rule.defect*norm_upper)


def decide(rule,p,q,dnorm,hnorm,dtail,htail,cutoff,unit64):
    center=(p*q*rule.singular).sum(1).double()
    radius=(rule.next_singular*dtail*htail+rule.reconstruction_and_center_error*dnorm*hnorm)*(1+128*unit64)+rule.left.floor
    margin=center-cutoff
    chosen=margin>radius
    unresolved=~(chosen|(margin < -radius))
    return chosen, unresolved, center, radius


def pick(rows,ix,base):
    return base.Rows(rows.features.index_select(0,ix),rows.residual.index_select(0,ix))


def screen(rows,validation,cutoff,k,coarse,fine,method,base,audit=False):
    first=coarse if method!='fine' else fine
    p,dnorm,dtail=base.projected(rows.residual,first.left)
    q,hnorm,htail=base.projected(rows.features,first.right)
    chosen,mask,center,radius=decide(first,p,q,dnorm,hnorm,dtail,htail,cutoff,base.U64)
    ix=mask.nonzero().flatten()
    initial=len(ix)
    checks=[(None,center,radius)] if audit else []
    if method=='cascade' and len(ix):
        sub=rows if len(ix)==len(chosen) else pick(rows,ix,base)
        # Each feature dimension contributes the same dot to the same stored
        # column whether requested alone or in a block. T1's projection guard
        # depends on dot length and rank, and covers both partitions.
        p=torch.cat((p.index_select(0,ix),sub.residual @ fine.left.basis[:,k:]),1)
        q=torch.cat((q.index_select(0,ix),sub.features @ fine.right.basis[:,k:]),1)
        dn,hn=dnorm.index_select(0,ix),hnorm.index_select(0,ix)
        dt=tail_from_projection(p,dn,fine.left,base.U64)
        ht=tail_from_projection(q,hn,fine.right,base.U64)
        ok,remain,center,radius=decide(fine,p,q,dn,hn,dt,ht,cutoff,base.U64)
        chosen.index_copy_(0,ix,ok)
        if audit:
            checks.append((ix,center,radius))
        ix=ix.index_select(0,remain.nonzero().flatten())
    if len(ix):
        sub=rows if len(ix)==len(chosen) else pick(rows,ix,base)
        answer=base.validation_scores(sub,validation)>cutoff
        chosen.index_copy_(0,ix,answer)
    return chosen,initial,len(ix),checks


def experiment(name,rows,tune,val,args,base):
    device=rows.features.device
    c,d,m=rows.residual.size(1),rows.features.size(1),len(val.features)
    dtype=rows.features.dtype
    # Match T1 baseline: dense reference is needed by the setup audit,
    # while the exact validation-product query needs no dense direction.
    dense,form_ms=base.synchronized(device,lambda:(val.residual.double().T @ val.features.double()) / m)
    factors,audit_ms=base.synchronized(device,lambda:base.audited_factors(
        dense,dtype,lambda:base.trace_decomposition(val),4096,val))
    if args.fine>=len(factors.singular):
        raise ValueError('fine rank must be less than the full decomposition length')
    def pack():
        fine=base.build_screen(factors,args.fine)
        fine=replace(fine,singular=fine.singular.clone())
        coarse=base.build_screen(factors,args.coarse)
        # Discard duplicate storage for the nested prefix; hold only the fine
        # bases and the scalar certificates for each represented rank.
        coarse=replace(coarse,left=replace(coarse.left,basis=fine.left.basis[:,:args.coarse]),
                       right=replace(coarse.right,basis=fine.right.basis[:,:args.coarse]),
                       singular=fine.singular[:args.coarse])
        return coarse,fine
    (coarse,fine),pack_ms=base.synchronized(device,pack)
    oracle=base.dense_oracle(rows,dense,args.oracle_batch)
    dn=torch.cat([b.double().norm(dim=1) for b in rows.residual.split(args.oracle_batch)])
    hn=rows.features.double().norm(dim=1)
    oracle_scale=base.gamma(2*(c+d)+8,base.U64)*factors.dense_norm+factors.reference_roundoff
    oracle_err=oracle_scale*dn*hn*(1+1e-8)+1e-140
    tune_scores=base.dense_oracle(tune,dense,args.oracle_batch)
    del factors,dense
    thresholds=[('zero',0.),('tune_q95',float(torch.quantile(tune_scores,.95).to(dtype)))]
    exact_bytes=m*(c+d)*rows.features.element_size()
    out=dict(source=name,device=str(device),dtype=str(dtype),torch=torch.__version__,threads=torch.get_num_threads(),
             classes=c,width=d,validation_rows=m,query_rows=len(oracle),batch=args.batch,
             rank_levels=[args.coarse,args.fine],setup_ms=dict(dense_reference=form_ms,factor_audit=audit_ms,pack=pack_ms),
             exact_validation_state_bytes=exact_bytes,
             retained_factor_tensor_bytes=args.fine*(c+d+1)*rows.features.element_size(),
             scalar_rule_float64_slots_per_level=14,
             summary_cap_bytes_including_two_packed_scalar_rules=exact_bytes+args.fine*(c+d+1)*rows.features.element_size()+224,
             results=[])
    for cutoff_name,cutoff in thresholds:
        truth=oracle>cutoff
        if torch.any(((oracle-cutoff).abs()<=oracle_err)&(dn!=0)&(hn!=0)):
            raise ArithmeticError('unresolved FP64 oracle boundary; revise fixture precision')
        batches=rows.batches(args.batch)
        funcs=[lambda:[base.validation_scores(b,val)>cutoff for b in batches]]
        modes=['coarse','fine','cascade']
        for method in modes:
            funcs.append(lambda method=method:[screen(b,val,cutoff,args.coarse,coarse,fine,method,base)[0] for b in batches])
        times=base.interleaved_times(device,funcs,1,args.repeats)
        if not torch.equal(torch.cat(funcs[0]()),truth):
            raise AssertionError('validation factor differs from FP64 reference')
        result=dict(cutoff=cutoff_name,threshold=cutoff,selected_rows=int(truth.sum()),exact_validation_ms=times[0],methods={})
        for j,method in enumerate(modes):
            results=[screen(b,val,cutoff,args.coarse,coarse,fine,method,base,True) for b in batches]
            if not torch.equal(torch.cat([v[0] for v in results]),truth):
                raise AssertionError(f'{name}/{method} disagrees with oracle')
            offset=0
            for chosen,_,__,bounds in results:
                segment=oracle[offset:offset+len(chosen)]
                error=oracle_err[offset:offset+len(chosen)]
                for ix,center,radius in bounds:
                    target=segment if ix is None else segment[ix]
                    guard=error if ix is None else error[ix]
                    if torch.any((target-center).abs()>radius+guard):
                        raise AssertionError(f'{name}/{method}: pointwise bound failure')
                offset+=len(chosen)
            initial=sum(v[1] for v in results)
            fallback=sum(v[2] for v in results)
            first=args.fine if method=='fine' else args.coarse
            columns=first*len(oracle)+(args.fine-args.coarse)*initial*(method=='cascade')
            query_work=(columns+m*fallback)/(m*len(oracle))
            required_rank=args.coarse if method=='coarse' else args.fine
            rule_bytes=224 if method=='cascade' else 112
            result['methods'][method]=dict(retained_bytes_including_validation_and_packed_rules=exact_bytes+required_rank*(c+d+1)*rows.features.element_size()+rule_bytes,pass_ms=times[j+1],unresolved_after_first=initial,exact_fallback_rows=fallback,
                query_dot_work_fraction_vs_exact=query_work,verified_final_rows=len(oracle))
        out['results'].append(result)
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline-dir',type=Path,default=Path(__file__).parent)
    p.add_argument('--trace',type=Path)
    p.add_argument('--dtype',choices=['float32','float64'],default='float64')
    p.add_argument('--device',choices=['cpu','cuda'],default='cpu')
    for key,n in dict(classes=64,width=128,validation=32,rows=512,tune=256,coarse=4,fine=8,
                      batch=128,oracle_batch=32,residual_batch=32,repeats=3,threads=1,seed=918).items():
        p.add_argument('--'+key.replace('_','-'),type=int,default=n)
    args=p.parse_args()
    if not 0<args.coarse<args.fine:
        p.error('require 0 < coarse < fine')
    sys.path.insert(0,str(args.baseline_dir))
    import replay_tc_t1 as base
    torch.set_num_threads(args.threads)
    torch.set_float32_matmul_precision('highest')
    torch.backends.cuda.matmul.allow_tf32=False
    def cast(x):
        return torch.as_tensor(x,device=args.device,dtype=getattr(torch,args.dtype))
    with torch.inference_mode():
        cases=[trace(args,base,cast)] if args.trace else synthetic(args,base,cast)
        for case in cases:
            print(json.dumps(experiment(*case,args,base),allow_nan=False),flush=True)


if __name__=='__main__':
    main()
