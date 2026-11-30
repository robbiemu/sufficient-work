#!/usr/bin/env python3
"""One-pass post-pilot TSQR summary identity audit in FP64, including deficient and short blocks."""
import argparse
import json
from statistics import median
from time import perf_counter

import torch


def svd(x):
    opts={'driver':'gesvd'} if x.is_cuda else {}
    return torch.linalg.svd(x,full_matrices=False,**opts)


def fitted(U,s,M,previous_tail,n):
    tol=max(n,len(s))*torch.finfo(M.dtype).eps*s[0]
    q=U[:,s>tol]
    b=q.T@M
    return b,previous_tail+(M-q@b).square().sum()


def bulk(a,u):
    q,s,_=svd(a@u)
    return fitted(q,s,a,0.,len(a))


def parts(a,u,chunk):
    total=a.new_zeros(())
    R=B=None
    factors=0
    for block in a.split(chunk):
        q,r=torch.linalg.qr(block@u,mode='reduced')
        b=q.T@block
        total=total+(block-q@b).square().sum()
        factors+=1
        if R is not None:
            q,r=torch.linalg.qr(torch.cat((R,r)),mode='reduced')
            merged=torch.cat((B,b))
            b=q.T@merged
            total=total+(merged-q@b).square().sum()
            factors+=1
        R,B=r,b
    left,s,_=svd(R)
    return (*fitted(left,s,B,total,len(a)),factors)


def run(a,proposal,name,args):
    e=torch.randn((40,a.size(1)),device=a.device,dtype=a.dtype)
    def timed(f):
        if a.is_cuda:
            torch.cuda.synchronize()
        start=perf_counter()
        result=f()
        if a.is_cuda:
            torch.cuda.synchronize()
        return result,(perf_counter()-start)*1000
    measurements={}
    ref,ms=timed(lambda:bulk(a,proposal))
    for chunk in [3,31,64]:
        observations=[]
        for _ in range(args.repeats):
            (b,beta,factors),ms=timed(lambda:parts(a,proposal,chunk))
            observations.append(ms)
        gram=ref[0].T@ref[0]
        gram_diff=float((b.T@b-gram).norm())
        trace_diff=abs(float(beta-ref[1]))
        exact=(e@a.T).square().sum(1)
        centers=(e@b.T).square().sum(1)
        if len(b)!=len(ref[0]) or max(gram_diff,trace_diff)>1e-10*(1+float(a.square().sum())):
            raise AssertionError((name,chunk,gram_diff,trace_diff))
        # Pointwise individual-loss envelope with rounding tolerance in this audit.
        err=torch.maximum(centers-exact,exact-centers-beta*e.square().sum(1)).clamp_min_(0)
        if float(err.max())>1e-10*(1+float(exact.abs().max())):
            raise AssertionError('pointwise envelope failure')
        measurements[chunk]=dict(rank=len(b),qr_factorizations=factors,merge_and_build_ms=median(observations),
            gram_difference_F=gram_diff,trace_difference=trace_diff,max_loss_interval_excess=float(err.max()))
    print(json.dumps(dict(source=name,device=str(a.device),dtype=str(a.dtype),shape=list(a.shape),
                          rank_cap=proposal.size(1),results=measurements)),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--device',default='cpu',choices=['cpu','cuda'])
    p.add_argument('--repeats',default=3,type=int)
    args=p.parse_args()
    torch.manual_seed(918)
    torch.set_num_threads(1)
    cast=lambda x:x.to(args.device,torch.float64)
    n,d,r=133,64,12
    # Integer low-rank fixtures are exactly representable before projection.
    noise=cast(torch.randn(n,d))
    proposal=torch.linalg.qr(cast(torch.randn(d,r))).Q
    low=cast(torch.randint(-4,5,(n,4)))@cast(torch.randint(-4,5,(4,d)))
    block=low.clone()
    block[:48]=low[:1]
    with torch.inference_mode():
        for name,a in [('zero',low*0),('rank-four',low),('locally-rank-one',block),('full',noise)]:
            run(a,proposal,name,args)


if __name__=='__main__':
    main()
