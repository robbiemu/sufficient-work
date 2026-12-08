#!/usr/bin/env python3
"""Favorable continuum radii for sorted one-sided polar caps; before physical costs."""
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import numpy as np

ROOT = Path.cwd()
RAW = Path(os.environ["K_SMOLLM3_RAW"])
CONFIG = Path(os.environ["K_SMOLLM3_CONFIG"])
SHELL=ROOT/'artifacts/kv-cache-reuse/rolling-pilots/projected-bounds/fine'
sys.path.insert(0,str(SHELL))
from rank_screen import CALIBRATION, decode, digest
from rotary_screen import rotate

def load():
    source=RAW/'pg19-65536'/'layer_17.npz'
    assert digest(source)=='539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495'
    assert digest(CONFIG)==json.loads(source.with_name('manifest.json').read_bytes())['checkpoint_sha256']['config.json']
    cfg=json.loads(CONFIG.read_bytes())
    freq=(np.float32(1.)/np.float32(cfg['rope_theta'])**(np.arange(0,128,2,dtype='f4')/128)).astype('f8')
    samples=[]
    for name in CALIBRATION+('ruler-65536',):
        with np.load(RAW/name/'layer_17.npz',allow_pickle=False) as z:
            samples.append(rotate(decode(z['q'][:,:4]),-z['query_positions'][:,None],freq))
    return source,freq,np.concatenate(samples)

def r64(x):
    return x/(128**.5)

def main():
    source,freq,canon=load()
    with np.load(source,allow_pickle=False) as z:
        k=decode(z['k'][:,0])
        q0=decode(z['q'][[0,383],:4])
        pos=z['query_positions'][[0,383]].astype(int)
    n0=65024
    median=k[:n0].mean(0)
    cov=(k[:n0]-median).T@(k[:n0]-median)/n0
    for off,phase in zip((0,383),pos,strict=True):
        q=r64(q0[off>0 and 1 or 0])
        n=phase+1
        m=(n-64)//128*128
        score=q @ k[:n].T
        pivot=score.max(1)
        assert np.array_equal(pivot,score[:,np.r_[0,np.arange(m,n)]].max(1))
        levels=np.asarray(([39,39,31,38] if off==0 else [32,36,32,43]))
        limits=np.vstack([pivot-18*np.log(2), pivot-(5+levels/4)*np.log(2),pivot-(4+levels/4)*np.log(2),pivot])
        truth=(score[None,:,:m]>=limits[:,:,None]).any(1).sum(1)
        print('truth',off,truth.tolist(),'qnorm',np.linalg.norm(q,axis=1).round(3).tolist(),
              'keynorm',np.quantile(np.linalg.norm(k[:m],axis=1),[0,.5,.9,1]).round(3).tolist(),
              'scores',np.quantile(score[:,:m],[0,.5,.9,.98,1],axis=1).round(3).tolist(),flush=True)
        cand=r64(rotate(canon,phase,freq))
        a=cand.reshape(-1,128)
        qcov=(a.T@a)/len(a)
        sm=0
        for metric, mat in [('Q',qcov),('K',cov),('I',np.eye(128))]:
            v,b=np.linalg.eigh(mat)
            v/=np.mean(v)
            for exp in ([0] if metric=='I' else [.25,.5,.75,1.,1.5,2.]):
                scale=np.maximum(.0025,v)**(-exp/2 if metric=='Q' else exp/2)
                am=(a@b)*scale
                qm=(q@b)*scale
                anorm=np.linalg.norm(am,axis=1)
                order=np.argsort(-(qm@am.T)/anorm[None],axis=1)[:,:32]
                for cname,center in [('zero',np.zeros(128)),('mean',median)]:
                    keys=k[:m]-center
                    ken=np.linalg.norm((keys@b)/scale,axis=1)
                    best=[]
                    near=[]
                    for h,o in enumerate(order):
                        an=am[o]
                        coeff=np.maximum(0.,an@qm[h]) / anorm[o]**2
                        err=np.linalg.norm(qm[h]-coeff[:,None]*an,axis=1)
                        caps=coeff[:,None]*(a[o]@keys.T)+err[:,None]*ken[None]+q[h]@center
                        assert np.all(caps>=score[h,:m]-1e-10)
                        counts=(caps[None]>=limits[:,h,None,None]).sum(2)
                        mins=counts.min(1)
                        near.append(dict(mins=mins.tolist(),nearest_residual=float(err[0]/np.linalg.norm(qm[h])),
                                         near_delta=np.median(caps[0]-score[h,:m]).round(3).item()))
                        best.append(caps[counts[1].argmin()])
                    unions=(np.array(best)[None,:,:]>=limits[:,:,None]).any(1).sum(1)
                    print('polar',off,metric,exp,cname,unions.tolist(),near,flush=True)

if __name__=='__main__':
    main()

