#!/usr/bin/env python3
"""C1 sample-side pilot projection, explicitly represented residual bound and exact fallback.
Needs replay_tc_cross_c.py and replay_tc_c1.py adjacent or available on --baseline-dir.
"""
import argparse
import json
import math
import statistics
import sys
from pathlib import Path

import torch
import replay_tc_cross_c as cross

U64=2.0**-53


def gamma(n,u):
    x=n*u
    if x>=.25:
        raise ValueError('dimension outside error-envelope range')
    return x/(1-x)


def upper_norm(x):
    return x.double().norm().item()*(1+gamma(2*x.numel()+8,U64))+1e-140


def pack(A,pilot,ranks,chunk):
    device=A.device
    n,d=A.shape
    unit=torch.finfo(A.dtype).eps / 2
    opts={'driver':'gesvd'} if A.is_cuda else {}
    _,pilot_s,vt=torch.linalg.svd(pilot,full_matrices=False,**opts)
    pilot_cutoff=max(pilot.shape)*torch.finfo(pilot.dtype).eps*pilot_s[0]
    prank=min(max(ranks),int((pilot_s>pilot_cutoff).sum()))
    proposal=vt[:prank].T.contiguous()
    C=A @ proposal
    # Numerical rank selection affects efficiency only. Certify the resulting
    # represented Q and B against A even if all singular values are discarded.
    if prank:
        left,s,_=torch.linalg.svd(C,full_matrices=False,**opts)
        thresh=max(C.shape)*torch.finfo(C.dtype).eps*s[0]
        qrank=int((s>thresh).sum())
        Q=left[:,:qrank].contiguous()
    else:
        qrank=0
        Q=C
    B=(Q.T @ A).contiguous()
    anorm=upper_norm(A)
    rules=[]
    for target in ranks:
        k=min(target,qrank)
        q,b=Q[:,:k],B[:k]
        qnorm,bnorm=upper_norm(q),upper_norm(b)
        if k:
            eye=torch.eye(k,device=device,dtype=torch.float64)
            defect=(upper_norm(q.double().T @ q.double()-eye)+gamma(2*n+8,U64)*qnorm*qnorm)*(1+32*U64)
        else:
            defect=0.
        sums=A.new_zeros((),dtype=torch.float64)
        for start in range(0,n,chunk):
            stop=start+chunk
            diff=A[start:stop]-q[start:stop] @ b
            sums+=diff.double().square().sum()
        measured=math.sqrt(float(sums))*(1+gamma(2*A.numel()+2*n+8,U64))
        # Bound the working-precision product/subtraction used by the audit.
        product_error=gamma(2*k+8,unit)*qnorm*bnorm
        residual=(measured+product_error+2*unit*(anorm+qnorm*bnorm+product_error)+1e-140)*(1+64*U64)
        # eta bounds ||Q.T(A-QB)||. B is one full n-term product.
        eta=min(math.sqrt(1+defect)*residual,
                gamma(2*n+8,unit)*qnorm*anorm+defect*bnorm)*(1+64*U64)+1e-140
        rules.append((k,residual*residual*(1+32*U64),defect,eta,bnorm))
    return B,rules,qrank,prank


def select(bank,B,rule,exact=None):
    k,beta,defect,eta,bnorm=rule
    d=bank.shape[-1]
    unit=torch.finfo(bank.dtype).eps/2
    # Dot products in working precision. All certificate reductions use FP64.
    p=(bank @ B[:k].T).double()
    score=p.square().sum(-1)
    enorm=bank.double().norm(dim=-1)*(1+gamma(2*d+8,U64))+1e-140
    dot_error=gamma(2*d+8,unit)*bnorm*enorm+1e-140
    pnorm=p.norm(dim=-1)*(1+gamma(2*k+8,U64))+1e-140
    true_pnorm=pnorm+dot_error
    score_err=(2*pnorm+dot_error)*dot_error+gamma(2*k+8,U64)*pnorm.square()
    perturb=(defect*true_pnorm.square()+2*eta*true_pnorm*enorm+score_err)*(1+128*U64)+1e-140
    chosen=score.argmin(-1)
    idx=torch.arange(len(bank),device=bank.device)
    b=bank[idx,chosen].double()[:,None]
    e=bank.double()
    diff,add=b-e,b+e
    # Upper-rounding pad for the FP64 difference, sum, dot, norms and lambda.
    size=enorm+enorm[idx,chosen][:,None]
    lam=((diff*add).sum(-1)+diff.norm(dim=-1)*add.norm(dim=-1))*.5
    lam=(lam+8*gamma(2*d+16,U64)*size.square()+1e-140).clamp_min_(0)
    sc=score[idx,chosen][:,None]
    upper=sc-score+beta*lam+perturb[idx,chosen][:,None]+perturb
    upper+=128*U64*(sc+score+beta*lam+perturb[idx,chosen][:,None]+perturb)+1e-140
    keep=upper>=0
    keep.scatter_(1,chosen[:,None],True)
    if exact is not None:
        gap=exact[idx,chosen][:,None]-exact
        return keep,float((gap-upper).clamp_min_(0).max())
    return keep


def fixture(A,W,source,args,base):
    dev=A.device
    pilot,A=A[:args.pilot],A[args.pilot:]
    n,d=A.shape
    o=len(W)
    byte=A.element_size()
    cap=byte*(2*d*args.fine+args.fine**2+2)
    # Each rank rule holds 4 doubles and a rank integer (40 packed bytes).
    fit=min((cap-80)//(byte*d),len(pilot),d)
    if args.fine>fit or args.coarse>=args.fine:
        raise ValueError('invalid matched retained budget/ranks')
    bank,bank_ms=cross.measure(dev,lambda:base.candidate_bank(W,min(d,args.group_size),'full',3,base.PILOT_SCALES)[0].contiguous())
    exact=base.direct_scores(A.double()[None],bank.flatten(0,1).double()[None],args.chunk,args.tile)[0].view(o,-1)
    truth=exact.argmin(-1)
    methods=['gram','direct','direct_batched','fd_fitted','pilot_fine','sample_equal_rank','sample_fitted','sample_cascade']
    times={m:[] for m in methods}
    meta={}
    fd_rows=(cap-byte)//(d*byte)
    def ending(r):
        return n if n<2*r else r-1+((n-2*r)%(r+1))
    fd_rank=max(r for r in range(1,min(d,n//2,fd_rows+1)+1) if ending(r)<=fd_rows)
    for rep in range(1+args.repeats):
        for name in methods[rep%len(methods):]+methods[:rep%len(methods)]:
            def run():
                data={}
                if name in ('gram','direct','direct_batched'):
                    if name=='gram':
                        G,setup=cross.measure(dev,lambda:A.T @ A)
                        scores=base.gram_scores(G[None],bank.flatten(0,1)[None])
                    else:
                        setup=0.
                        chunk,tile=(n,bank.numel()//d) if name=='direct_batched' else (args.chunk,args.tile)
                        scores=base.direct_scores(A[None],bank.flatten(0,1)[None],chunk,tile)
                    return scores.view(o,-1).argmin(-1),setup,dict(summary_bytes=d*d*byte if name=='gram' else 0)
                if name=='fd_fitted':
                    (B,delta,work),setup=cross.measure(dev,lambda:base.frequent_directions(A[None],fd_rank,'eigh'))
                    score,chosen=base.sketch_scores(B,bank[None])
                    keep=base.bounds(score,chosen,delta,bank[None],64)['keep'][0]
                    data.update(fd_rank=fd_rank,factorizations=work['factorizations'],summary_bytes=(B.numel()+1)*byte)
                elif name=='pilot_fine':
                    state,setup=cross.measure(dev,lambda:cross.summary(A,pilot,args.fine,[args.fine],args.chunk))
                    keep=cross.probe(bank,state,args.fine,0)
                    data.update(summary_bytes=sum(a.numel()*a.element_size() for a in state))
                else:
                    ranks={'sample_equal_rank':[args.fine],'sample_fitted':[fit],'sample_cascade':[args.coarse,fit]}[name]
                    (B,rules,qrank,prank),setup=cross.measure(dev,lambda:pack(A,pilot,ranks,args.chunk))
                    keep=select(bank,B,rules[0])
                    if len(ranks)>1:
                        ix=(keep.sum(-1)>1).nonzero().flatten()
                        if len(ix):
                            keep.index_copy_(0,ix,select(bank.index_select(0,ix),B,rules[1]) & keep.index_select(0,ix))
                        data.update(refinement_rows=len(ix))
                    data.update(proposal_ranks=ranks,effective_rank=qrank,summary_bytes=B.numel()*byte+len(ranks)*40,
                                beta=[v[1] for v in rules],orthogonality_defect=[v[2] for v in rules],
                                residual_cross_norm=[v[3] for v in rules],pilot_svd_shape=list(pilot.shape),
                                sample_svd_shape=[n,prank],proposal_basis_transient_bytes=d*prank*byte)
                final,keep,slots,fb=cross.finish(A,bank,keep,base,args)
                data.update(keep=keep,fallback_slots=slots,fallback=fb)
                return final,setup,data
            (answer,setup,data),ms=cross.measure(dev,run)
            mask=data.pop('keep',None)
            if not torch.equal(answer,truth) or (mask is not None and not mask.gather(1,truth[:,None]).all()):
                raise AssertionError(f'{source}/{name}: mismatch with FP64 direct')
            if name not in ('gram','direct','direct_batched') and data['summary_bytes']>cap:
                raise AssertionError('retained cap exceeded')
            if rep:
                times[name].append((setup,ms))
            meta[name]=data
    for name in methods:
        meta[name].update(build_ms=statistics.median(x for x,y in times[name]),total_ms=statistics.median(y for x,y in times[name]))
    # Check all candidate gaps at every retained level outside timing.
    for name in ['sample_equal_rank','sample_fitted','sample_cascade']:
        B,rules,_,_=pack(A,pilot,meta[name]['proposal_ranks'],args.chunk)
        excess=[select(bank,B,rule,exact)[1] for rule in rules]
        meta[name]['max_positive_gap_excess_vs_fp64_direct']=excess
        if max(excess)>0:
            raise AssertionError(f'{name} gap excess {excess}')
    print(json.dumps(dict(source=source,device=str(dev),dtype=str(A.dtype),torch=torch.__version__,seed=args.seed,
          threads=args.threads,repeats=args.repeats,evaluation_rows=n,pilot_rows=len(pilot),width=d,outputs=o,
          group_size=min(d,args.group_size),candidate_scales=bank.size(1),common_bank_bytes=bank.numel()*byte,
          common_bank_ms=bank_ms,matched_retained_cap_bytes=cap,method=meta),allow_nan=False),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline-dir',type=Path,default=Path(__file__).parent)
    p.add_argument('--trace',type=Path)
    p.add_argument('--device',choices=['cpu','cuda'],default='cpu')
    p.add_argument('--dtype',choices=['float32','float64'],default='float64')
    p.add_argument('--regimes',nargs='+',choices=['zero','zero-pilot','rank-four','rank-twelve','two-scale','decaying','isotropic'],
                   default=['zero','zero-pilot','rank-four','two-scale','decaying','isotropic'])
    for key,n in dict(rows=512,width=256,outputs=64,pilot=32,coarse=4,fine=8,group_size=128,chunk=256,tile=128,
                      repeats=3,threads=1,seed=918).items():
        p.add_argument('--'+key.replace('_','-'),type=int,default=n)
    args=p.parse_args()
    sys.path.insert(0,str(args.baseline_dir))
    import replay_tc_c1 as base
    if args.rows<2 or args.fine>args.pilot or args.fine>args.width:
        p.error('need at least two eval rows and fine <= min(pilot,width)')
    torch.set_num_threads(args.threads)
    torch.set_float32_matmul_precision('highest')
    torch.backends.cuda.matmul.allow_tf32=False
    cast=lambda a:a.to(args.device,getattr(torch,args.dtype))
    with torch.inference_mode():
        if args.trace:
            A,W,_=base.load_trace(args.trace,args.rows+args.pilot,args.outputs)
            fixture(cast(A),cast(W),args.trace.name,args,base)
        else:
            spec=argparse.Namespace(rows=args.rows+args.pilot,width=args.width,outputs=args.outputs,rank=args.fine)
            for name in args.regimes:
                A,W,_=base.synthetic(spec,'rank-four' if name in ('zero','zero-pilot') else name,args.seed)
                if name=='zero':
                    A.zero_()
                elif name=='zero-pilot':
                    A[:args.pilot].zero_()
                elif name in ('rank-twelve','two-scale'):
                    rng=torch.Generator().manual_seed(args.seed)
                    W=torch.randn((spec.outputs,spec.width),generator=rng)
                    coeff=torch.randn((spec.rows,spec.width),generator=rng)
                    if name=='rank-twelve':
                        coeff[:,12:]=0
                    else:
                        coeff[:,4:8]*=.025
                        coeff[:,8:]*=.0002
                    A=base.dct_rotate(coeff,rng)/math.sqrt(spec.rows)
                fixture(cast(A),cast(W),name,args,base)


if __name__=='__main__':
    main()
