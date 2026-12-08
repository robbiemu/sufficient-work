#!/usr/bin/env python3
"""Diagnose portability of frozen calibration query directions in rotary phase."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from rank_screen import CALIBRATION, decode, digest, quantiles, symmetric_root
from local_screen import stats


LAY = 17


def rotate(x, positions, freq):
    half = x.shape[-1]//2
    c,s = np.cos(positions[...,None]*freq),np.sin(positions[...,None]*freq)
    a,b=x[...,:half],x[...,half:]
    return np.concatenate((c*a-s*b,s*a+c*b),axis=-1)


def orthonormal(axis, count):
    _, vectors = np.linalg.eigh(axis.T @ axis)
    return vectors[:, -count:][:,::-1]


def score_aware_error(proj, original, q, rank, inverse):
    approx = (q @ inverse[:,:rank]) @ proj[:,:rank].T
    approx += original - (q @ inverse) @ proj.T
    rdot = original-approx
    return dict(rmse=np.sqrt((rdot**2).mean(axis=1)).tolist(), dot_abs_error=quantiles(np.abs(rdot),axis=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ('repo','raw','config','out'):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    pilot=a.repo/'artifacts/kv-cache-reuse/rolling-pilots'
    ledger=json.loads((pilot/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())
    entry=next(x for x in ledger['cases'] if x['case']=='smollm3-pg19-65536')
    sys.path.insert(0,str(pilot/'progressive-prefix'))
    import progressive_rows as p

    config=json.loads(a.config.read_bytes())
    assert config['no_rope_layers'][LAY] and config['rope_scaling'] is None
    theta=config['rope_theta']
    freq=(np.float32(1.0) / np.float32(theta)**(np.arange(0,128,2,dtype=np.float32)/128)).astype(np.float64)
    train_q, canon, learn_k, inp = [],[],[],{}
    for name in CALIBRATION:
        path=a.raw/name/'layer_17.npz'
        inp[name]=digest(path)
        with np.load(path,allow_pickle=False) as z:
            q=decode(z['q'][:,:4]); positions=z['query_positions']; length=int(positions[0])//128*128
            train_q.append(q); canon.append(rotate(q,-positions[:,None],freq)); learn_k.append(decode(z['k'][:length,0]))
    train_q,canon,learn_k=(np.concatenate(x) for x in (train_q,canon,learn_k))
    learn_k -= learn_k.mean(axis=0)
    k_cov=learn_k.T@learn_k/len(learn_k)

    path=a.raw/'pg19-65536/layer_17.npz'
    inp['pg19-65536']=digest(path)
    assert inp['pg19-65536']==entry['archive_sha256']
    manifest=json.loads(path.with_name('manifest.json').read_bytes())
    cfg_sha=digest(a.config)
    assert cfg_sha==manifest['checkpoint_sha256']['config.json']
    with np.load(path,allow_pickle=False) as z:
        test_k=decode(z['k'][:,0]); test_q=decode(z['q'][:,:4]); test_pos=z['query_positions']
    result=dict(archive_sha256=entry['archive_sha256'],inputs=inp,config_sha256=cfg_sha,theta=theta,numpy=np.__version__,cases=[])
    for case in entry['rows']:
        off,m=case['offset'],case['pool']; position=int(test_pos[off]); n=position+1
        query=test_q[off]/math.sqrt(test_k.shape[1]); live=(query@test_k[:n].T); shift=live.max(axis=1); live=live[:,:m]
        seed=p.ref.seed_for(('smollm3','pg19',entry['nominal'],LAY,0,position),0)
        marks=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
        assert p.prior.sha(marks.astype('<f8').tobytes())==case['shared_mark_sha256']
        realigned=rotate(canon,np.asarray(position),freq)
        details=dict(offset=off,schemes={})
        for label, training in [('unaligned',train_q),('rotary_aligned',realigned)]:
            report={}
            details['schemes'][label]=report
            for r in (16,31,48,64):
                basis=orthonormal(training.reshape(-1,128),r)
                q_resid=query-(query@basis)@basis.T
                approx=(query@basis)@(test_k[:m]@basis).T
                resid=live-approx
                # The best simple native residual norm envelope centered on
                # each subregion: mean and projected max are both free.
                width=8
                residual_keys=test_k[:m]-(test_k[:m]@basis)@basis.T
                blocks=residual_keys.reshape(-1,width,128)
                center=blocks.mean(axis=1)
                rem_radius=np.linalg.norm(blocks-center[:,None],axis=2).max(axis=1)
                projmax=approx.reshape(4,-1,width).max(axis=2)
                norm_cap=projmax+q_resid@center.T+np.linalg.norm(q_resid,axis=1)[:,None]*rem_radius
                report[r]=dict(residual_fraction=(np.linalg.norm(q_resid,axis=1)/np.linalg.norm(query,axis=1)).tolist(),
                               dot_rmse=np.sqrt((resid**2).mean(axis=1)).tolist(),
                               ellipsoid_8=stats(norm_cap,live,marks,shift,case['stops'],n,width))
            wide=training.reshape(-1,128)
            root,inverse=symmetric_root(wide.T@wide/len(wide),0.)
            _,u=np.linalg.eigh(root@k_cov@root); u=u[:,::-1]
            enc,dec=root@u,inverse@u
            k_centered=test_k[:m]-test_k[:m].mean(axis=0)
            transformed=k_centered@enc
            for r in (16,31,48,64):
                report[r]['score_aware'] = score_aware_error(transformed,live,query,r,dec)
            print(off,label,[(r,np.round(row['residual_fraction'],3).tolist(),np.round(row['dot_rmse'],2).tolist(),row['ellipsoid_8']['raw_B'],np.round(row['score_aware']['rmse'],2).tolist()) for r,row in report.items()],flush=True)
        result['cases'].append(details)
    with a.out.open('x') as f:
        json.dump(result,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')


if __name__=='__main__':
    main()
