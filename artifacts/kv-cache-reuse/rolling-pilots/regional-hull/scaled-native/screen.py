"""Dense observer for a scaled-grid, deterministic-anchor estimator at native endpoints."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np


def native(x):
    return (x.astype('<u4')<<16).view('<f4').astype('f8')


def rotate(x,delta,freq):
    a,b=np.split(x,2,axis=-1)
    c,s=np.cos(delta*freq),np.sin(delta*freq)
    return np.concatenate((c*a-s*b,s*a+c*b),axis=-1)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for field in ('repo','raw','cfg','out'):
        ap.add_argument(field,type=Path)
    args=ap.parse_args()
    ledger=json.loads((args.repo/'artifacts/kv-cache-reuse/rolling-pilots/bound-slack/ladder/ladder-pg19-v2.json').read_text())
    cfg=json.loads(args.cfg.read_text())
    freq=(np.float32(1.)/np.float32(cfg['rope_theta'])**(np.arange(0,128,2,dtype='f4')/128)).astype('f8')
    train=[]
    for t in (16384,32768,65536):
        path=args.raw/f'ruler-{t}'/'layer_17.npz'
        with np.load(path,allow_pickle=False) as f:
            train.append((native(f['q'][:,:4]),f['query_positions']))
    rows=[]
    for case in ledger['cases']:
        n0=case['nominal']
        path=args.raw/f'pg19-{n0}'/'layer_17.npz'
        assert sha(path)==case['archive_sha256']
        with np.load(path,allow_pickle=False) as f:
            k=native(f['k'][:,0]);v=native(f['v'][:,0]);q=native(f['q'][[0,383],:4]);pos=f['query_positions'][[0,383]]
        for i,r in enumerate(case['rows']):
            off,m,n=r['offset'],r['pool'],r['visible']
            assert n==int(pos[i])+1
            anchor=np.concatenate([rotate(a,(pos[i]-p)[:,None,None],freq) for a,p in train]).mean(0)/math.sqrt(128)
            aq=anchor@k[:m].T
            pp=np.exp(aq-aq.max(1,keepdims=True));pp/=pp.sum(1,keepdims=True)
            order=np.argsort(-pp.max(0),kind='stable')
            score=q[i]@k[:n].T/math.sqrt(128)
            w=np.exp(score-score.max(1,keepdims=True))
            den=w.sum(1)
            mean=w@v[:n]/den[:,None]
            rms=np.sqrt(w@np.square(v[:n]).sum(1)/den)
            tau0=2**((m.bit_length()-1)//2)
            az=(w[:,:m]*np.log(1) if False else w[:,:m]).sum(1)
            for count in (0,1,4,16,64,256,1024,4096):
                ids=order[:count]
                mask=np.ones(m,dtype=bool);mask[ids]=False
                omitted=np.flatnonzero(mask);ret=np.r_[ids,np.arange(m,n)]
                dr=w[:,ret].sum(1);nr=w[:,ret]@v[ret]
                # Direct attention on retained set, not a claimed guarantee.
                y=(nr/dr[:,None]).astype('<f4')
                err=np.linalg.norm(y-mean,axis=1)/rms
                base=dict(nominal=n0,offset=off,retained_pool=count,visible=n,pool=m,score_pivots=score.argmax(1).tolist(),
                          anchor_first4=order[:4].tolist(),tau0=tau0,empty_word_error=err.tolist(),
                          den=den.tolist(),RMS=rms.tolist(),retained_mass=(dr/den).tolist(),rho_tail_max=(w[:,omitted].max(1)/den).tolist(),
                          scale_grid=[])
                for tau in (tau0,tau0/8,tau0/64,tau0/512,tau0/4096,tau0/32768):
                    rr=w[:,omitted];pi=np.minimum(1.,rr/tau)
                    # Per-head probabilities of no stochastic contributions, the head shares rowwise U with others.
                    with np.errstate(divide='ignore'):
                        pon=np.exp(np.log1p(-pi).sum(1))
                    # Exact variance of centered HT numerator residual at true mean, conditional deterministic retained.
                    nom=rr*np.maximum(0.,tau-rr)
                    var=np.asarray([nom[h]@np.square(v[omitted]-mean[h]).sum(1) for h in range(4)])
                    mse=np.sqrt(var)/den/rms
                    base['scale_grid'].append(dict(tau=tau,mu=pi.sum(1).tolist(),prob_empty=pon.tolist(),centered_HT_sd_over_ZR=mse.tolist()))
                rows.append(base)
                if count in (0,1,64,1024):
                    print(n0,off,count,'Z',np.round(den,2),'E0',np.round(err,4),'P0',np.round(base['scale_grid'][0]['prob_empty'],3),flush=True)
    args.out.write_text(json.dumps(dict(kind='Dense observer for fixed RULER-mean retained IDs. No paid acquisition or certificate in this file.',rows=rows),allow_nan=False,indent=2)+'\n')


if __name__=='__main__':
    main()
