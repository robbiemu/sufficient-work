#!/usr/bin/env python3
"""Test whether unrotating K itself yields a compact native key support."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from rank_screen import decode,digest
from rotary_screen import rotate


def proposal_bytes(cap, score, marks, threshold, pivot, tail):
    weight=np.exp(np.minimum(0.,cap-pivot[:,None]))
    accepted=(weight >= threshold[:,None]*marks).any(axis=0)
    assert np.all(cap>=score-1e-11)
    return int((accepted.sum()+tail)*256)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('repo','raw','config','out'):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    pilot=a.repo/'artifacts/kv-cache-reuse/rolling-pilots'
    ledger=json.loads((pilot/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())
    entry=next(x for x in ledger['cases'] if x['case']=='smollm3-pg19-65536')
    sys.path.insert(0,str(pilot/'progressive-prefix'))
    import progressive_rows as p

    config=json.loads(a.config.read_bytes()); cfg_sha=digest(a.config)
    assert config['no_rope_layers'][17] and config['rope_scaling'] is None
    freq=(np.float32(1.)/np.float32(config['rope_theta'])**(np.arange(0,128,2,dtype=np.float32)/128)).astype(np.float64)
    path=a.raw/'pg19-65536/layer_17.npz'
    assert digest(path)==entry['archive_sha256']
    assert cfg_sha==json.loads(path.with_name('manifest.json').read_bytes())['checkpoint_sha256']['config.json']
    with np.load(path,allow_pickle=False) as z:
        k=decode(z['k'][:,0]); q=decode(z['q'][:,:4]); qp=z['query_positions']
    cold=entry['rows'][0]['pool']
    all_p=np.arange(len(k))
    exp=dict(archive_sha256=entry['archive_sha256'],config_sha256=cfg_sha,results={})
    for label in ('native','dephased'):
        theta=all_p if label=='dephased' else np.zeros_like(all_p)
        wide=rotate(k,-theta,freq)
        mean=wide[:cold].mean(axis=0)
        local=wide-mean
        en,basis=np.linalg.eigh(local[:cold].T@local[:cold]/cold); en,basis=en[::-1],basis[:,::-1]
        rows=[]
        exp['results'][label]=rows
        for case in entry['rows']:
            off,pool=case['offset'],case['pool']; vis=int(qp[off])+1
            query=q[off]/math.sqrt(len(mean))
            qlocal=rotate(query[:,None,:],-theta[None,:pool],freq)
            score=(query@k[:vis].T); pivot=score.max(axis=1); score=score[:,:pool]
            assert np.allclose(np.einsum('hjd,jd->hj',qlocal,wide[:pool]),score,atol=1e-11)
            seed=p.ref.seed_for(('smollm3','pg19',entry['nominal'],17,0,vis-1),0)
            marks=p.ref.ClockForest(p.ref.dyadic_roots(pool),seed).complete(pool)
            assert p.prior.sha(marks.astype('<f8').tobytes())==case['shared_mark_sha256']
            threshold=np.exp2(-np.asarray(case['stops'])/4.)
            choices=[]
            rows.append(dict(offset=off,ranks=choices))
            for rank in (31,48,64):
                u=basis[:,:rank]
                proj=local[:pool]@u
                query_coeff=qlocal @ u
                mean_dot=qlocal @ mean
                estimate=mean_dot+np.einsum('hjr,jr->hj',query_coeff,proj)
                res=local[:pool]-proj@u.T
                qres=qlocal-query_coeff@u.T
                groups=res.reshape(-1,8,128)
                center=groups.mean(axis=1)
                row_residual=res-np.repeat(center,8,axis=0)
                row_center_score=np.einsum('hjd,jd->hj',qres,np.repeat(center,8,axis=0))
                radius=np.linalg.norm(row_residual,axis=1)
                bound=estimate+row_center_score+np.linalg.norm(qres,axis=2)*radius
                coupled=proposal_bytes(bound,score,marks,threshold,pivot,vis-pool)
                leaf=np.repeat(bound.reshape(4,-1,8).max(axis=2),8,axis=1)
                uncoupled=proposal_bytes(leaf,score,marks,threshold,pivot,vis-pool)
                values=dict(rank=rank,K_variance=float(en[:rank].sum()/en.sum()),
                            score_rmse=np.sqrt(((estimate-score)**2).mean(axis=1)).tolist(),
                            row_cap_raw_B=coupled,leaf_cap_raw_B=uncoupled)
                print(label,off,values,flush=True)
                choices.append(values)
    with a.out.open('x') as f:
        json.dump(exp,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')


if __name__=='__main__':
    main()
