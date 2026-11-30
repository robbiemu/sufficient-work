"""Construct opposite first-boundary decisions consistent with both spectral enclosures, trace and row budget."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
import torch
import replay_tc_transfer_c as replay


def witness(trace, coarse=16, fine=48, row=0):
    with np.load(trace,allow_pickle=False) as data:
        x=torch.tensor(data["activations"],dtype=torch.float64)
        w=torch.tensor(data["weight"][row],dtype=torch.float64)
    w=3*w/w.abs().max()
    n,d=x.shape
    summary=replay.build(x,fine)
    coarse_summary=replay.coarse_view(summary,coarse,x.shape)
    b,delta,_,energy,_=summary
    c,delta_c,_,_,_=coarse_summary
    ridge=.02*energy/d
    f=(replay.code(w[:1]).double()-w[:1])
    T=b[:,1:]
    h=T.T@(b[:,:1]@f)
    eye=torch.eye(d-1,dtype=x.dtype)
    e=eye[:,0]
    tail=T.T@T
    low,high=ridge,ridge+delta
    eta=(high-low)/2
    M=tail+(low+eta)*eye
    def P(v):
        return torch.linalg.solve(tail+low*eye,torch.linalg.solve(tail+high*eye,v))
    z0=-.5*(torch.linalg.solve(tail+low*eye,h)+torch.linalg.solve(tail+high*eye,h))
    Pe=P(e)
    radius=eta*torch.sqrt(Pe[0]*(f.square().sum()+h@P(h)))
    residual_trace=energy-b.square().sum().item()
    rest_trace=residual_trace-delta
    k=math.ceil(rest_trace/delta)
    if not (0<=rest_trace and k+len(b)+2<=n and k<=d-2):
        raise AssertionError("rank/trace-compatible completion did not fit")
    results=[]
    for sign in (-1,1):
        z=z0+sign*.90*radius*Pe/Pe[0]
        v=torch.cat((f,z))
        target=torch.cat((torch.zeros_like(f),-M@z-h))
        q1=v/v.norm()
        y=target/v.norm()
        a=q1@y
        rem=y-a*q1
        beta=rem.norm()
        q2=rem/beta
        Q=torch.stack((q1,q2),dim=1)
        D=torch.stack((torch.stack((a,beta)),torch.stack((beta,-a))))
        J=.5*delta*torch.eye(2,dtype=x.dtype)+D
        assert torch.linalg.eigvalsh(J).amin()>0 and torch.linalg.eigvalsh(J).amax()<delta
        # Build an orthonormal k-dimensional complement. Appended columns of I
        # may have a component in Q, which full QR projects away.
        K=torch.linalg.qr(torch.cat((Q,torch.eye(d,dtype=x.dtype)[:,:k]),dim=1)).Q[:,2:]
        E=Q@J@Q.T+(rest_trace/k)*(K@K.T) if k else Q@J@Q.T
        # Exhibit an activation matrix with at most n rows directly.
        shell=torch.linalg.cholesky(J).T@Q.T
        factors=torch.cat((b,shell,math.sqrt(rest_trace/k)*K.T)) if k else torch.cat((b,shell))
        gram=factors.T@factors
        H=gram+ridge*torch.eye(d,dtype=x.dtype)
        solved=torch.linalg.solve(H[1:,1:],-H[1:,:1]@f)
        actual=w[1]+solved[0]
        checks=[]
        for base,budget in ((b,delta),(c,delta_c)):
            spectrum=torch.linalg.eigvalsh(gram-base.T@base)
            checks.append([spectrum[0].item(),spectrum[-1].item(),budget])
        assert abs(gram.trace().item()-energy)<1e-8*energy
        assert len(factors)<=n
        assert torch.linalg.norm(E@v-.5*delta*v-target)<1e-8*(1+target.norm())
        assert (solved-z).norm()<1e-7*(1+z.norm())
        assert all(lo>=-1e-8*max(1,budget) and hi<=budget+1e-8*max(1,budget) for lo,hi,budget in checks)
        results.append(dict(predicted=(w[1]+z[0]).item(),actual=actual.item(),code=replay.code(actual).item(),
                            activation_rows=len(factors),trace=gram.trace().item(),spectra_fine_then_coarse=checks))
    assert results[0]['code']!=results[1]['code']
    return dict(file=trace.name,row=row,column=1,coarse=coarse,fine=fine,shape=[n,d],
                ridge=ridge,common_first_code=replay.code(w[0]).item(),activation_energy=energy,
                center=(w[1]+z0[0]).item(),radius=radius.item(),complement_rank=k,completion=results)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("traces",nargs="+",type=Path)
    p.add_argument("--coarse",type=int,default=16)
    p.add_argument("--fine",type=int,default=48)
    p.add_argument("--row",type=int,default=0)
    a=p.parse_args()
    torch.set_num_threads(1)
    for path in a.traces:
        print(json.dumps(witness(path,a.coarse,a.fine,a.row),allow_nan=False),flush=True)
