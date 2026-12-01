#!/usr/bin/env python3
"""A larger warm probability subset can trigger the negative-residual FP32 guard."""
from decimal import Decimal as D, localcontext
import json

import torch


def main():
    # Query 0 opens its label 0 and coefficient peak 2. Query 1 opens 1 and 3.
    z=torch.tensor([4,0,-50,-50,-50,-50],dtype=torch.float32)
    u=torch.tensor([[1,1,4,1,1,1],[1,1,1,4,1,1]],dtype=torch.float32)/9
    u[0,0]-=1
    u[1,1]-=1
    lz=z.logsumexp(0)
    p=(z-lz).exp()
    y,tau=4,-1
    residuals=[]
    for j,ids in enumerate(([0,2],[1,3])):
        r=1-p[ids].sum()
        tail=[i for i in range(len(z)) if i not in ids]
        lb=(p[ids]*u[j,ids]).sum()+r*u[j,tail].min()-u[j,y]
        assert r>=0 and lb>tau+.001
        residuals.append(float(r))
    pool=[0,1,2,3]
    resid=float(1-p[pool].sum())
    assert resid<0
    with localcontext() as ctx:
        ctx.prec=55
        e=[D(int(t)).exp() for t in z.tolist()]
        direct=sum(e[i] for i in [4,5])/sum(e)
    print(json.dumps(dict(logits=z.tolist(),validation_masses=[[1,1,4,1,1,1],[1,1,1,4,1,1]],
                          labels=[0,1],y=y,H=1,cutoff=tau,fp32_logZ=float(lz),
                          local_r=residuals,pool_fp32_r=resid,pool_tail_decimal=str(direct),
                          local_passes=[True,True],full_guard_abstains=True)))
if __name__=='__main__':
    main()
