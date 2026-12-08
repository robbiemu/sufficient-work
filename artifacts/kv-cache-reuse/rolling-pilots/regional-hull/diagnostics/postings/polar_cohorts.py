#!/usr/bin/env python3
"""Favorable continuum-lift caps after fixed grouping in trained residual directions."""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from continuum import CONFIG, ROOT, RAW, decode, digest, load, rotate
from threshold_floor import LEVELS,COMPARATORS,APPROX_ROOM

def balanced_groups(x,scale,d):
    group=np.arange(len(x),dtype='i8')[None]
    axes=[]
    for _ in range(d):
        block=x[group]
        importance=np.var(block,axis=1)*scale[None]
        axis=importance.argmax(1)
        score=np.take_along_axis(block,axis[:,None,None],axis=-1)[:,:,0]
        order=np.argsort(score,axis=1,kind='stable')
        group=np.take_along_axis(group,order,axis=1).reshape(-1,group.shape[1]//2)
        axes.append(axis)
    return group,axes

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    args=ap.parse_args()
    source,freq,canon=load()
    with np.load(source,allow_pickle=False) as f:
        keys=decode(f['k'][:,0])
        qs=decode(f['q'][[0,383],:4])
        pos=f['query_positions'][[0,383]]
    # Native keys may shape the index. No actual query enters the metric,
    # grouping, anchor data, or radius choices.
    mu=keys[:65024].mean(0)
    centered=keys[:65024]-mu
    cov=centered.T@centered/len(centered)
    vals,axes=np.linalg.eigh(cov)
    vals/=vals.mean()
    vals=np.maximum(vals,.0025)
    out=dict(archive_sha256=digest(source),config_sha256=digest(CONFIG),results=[])
    for j,off in enumerate((0,383)):
        n=int(pos[j])+1
        m=(n-64)//128*128
        q=qs[j]/math.sqrt(128)
        score=q@keys[:n].T
        pivot=score.max(1)
        limits=np.stack([pivot-18*np.log(2),pivot-(5+np.array(LEVELS[off])/4)*np.log(2),pivot-(4+np.array(LEVELS[off])/4)*np.log(2),pivot])
        actual=(score[None,:,:m]>limits[:,:,None]).any(1).sum(1)
        ref=list()
        for exp in (.25,.5,.75,1.):
            w=vals**(exp/2)
            x=((keys[:m]-mu)@axes)/w
            for want in (0,5,7,9):
                caps=np.empty((H:=4,3,m),dtype='f8')
                near_all=[]
                for h in range(H):
                    a=rotate(canon[:,h],pos[j],freq)/math.sqrt(128)
                    am=(a@axes)*w
                    mean=am.mean(0)
                    mean/=np.linalg.norm(mean)
                    loss=am-(am@mean)[:,None]*mean
                    v,b=np.linalg.eigh(loss.T@loss/len(loss))
                    orient=b[:,-24:]
                    emb=x@orient
                    # Use equal fixed-size cohorts with a short terminal cohort
                    # for the screen. Its members are among l2-norm outliers if
                    # cut short at a non-multiple; this is only a favorable
                    # static cap test, not a legal append-rebuild charge.
                    nfit=(m//(1<<want))*(1<<want)
                    group,_=balanced_groups(emb[:nfit],v[-24:],want)
                    centers=x[group].mean(1)
                    xc=x.copy()
                    center_for=np.zeros_like(x)
                    center_for[group]=centers[:,None]
                    if nfit<m:
                        center_for[nfit:]=x[nfit:].mean(0)
                    xc-=center_for
                    rad=np.linalg.norm(xc,axis=1)
                    qm=(q[h]@axes)*w
                    norms=np.linalg.norm(am,axis=1)
                    best=np.argsort(-(am@qm)/norms)[:32]
                    coeff=np.maximum(0.,am[best]@qm/norms[best]**2)
                    err=qm-coeff[:,None]*am[best]
                    errn=np.linalg.norm(err,axis=1)
                    values=am[best]@x.T
                    c=(coeff[:,None]*values)+err@center_for.T +errn[:,None]*rad + (q[h]@mu)
                    assert (c>=score[h,:m]-1.e-10).all()
                    for k,N in enumerate((1,2,32)):
                        caps[h,k]=c[:N].min(0)
                sets=(caps[None]>=limits[:,:,None,None]).any(1).sum(2)
                ref.append(dict(metric_power=exp,cohort_count=(1<<want)+(nfit<m),actual=actual.tolist(),candidates=sets.tolist()))
                print(off,exp,want,sets.tolist(),flush=True)
        out['results'].append(dict(offset=off,arms=ref))
    with args.out.open('x') as f:
        json.dump(out,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')

if __name__=='__main__':
    main()

