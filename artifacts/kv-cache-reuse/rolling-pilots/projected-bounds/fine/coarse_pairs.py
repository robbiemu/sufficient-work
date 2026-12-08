#!/usr/bin/env python3
"""Give dephased native PCA subspace parents exact favorable component supports."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from hybrid_caps import report
from rank_screen import decode,digest
from rotary_screen import rotate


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
    cold=entry['rows'][0]['pool']; end=entry['rows'][-1]['pool']
    positions=np.arange(end)
    data=rotate(k[:end],-positions,freq)
    mean=data[:cold].mean(axis=0)
    x=data-mean
    _,axis=np.linalg.eigh(x[:cold].T@x[:cold]/cold); axis=axis[:,::-1]
    z=x@axis
    out=dict(archive_sha256=entry['archive_sha256'],config_sha256=cfg_sha,cases=[])
    for case in entry['rows']:
        off,pool=case['offset'],case['pool']; vis=int(qp[off])+1
        query=q[off]/math.sqrt(k.shape[1]); score=query@k[:vis].T
        pivot=score.max(axis=1); live=score[:,:pool]
        seed=p.ref.seed_for(('smollm3','pg19',entry['nominal'],17,0,vis-1),0)
        marks=p.ref.ClockForest(p.ref.dyadic_roots(pool),seed).complete(pool)
        assert p.prior.sha(marks.astype('<f8').tobytes())==case['shared_mark_sha256']
        tau=np.exp2(-np.asarray(case['stops'])/4.)
        rel=rotate(query[:,None,:],-positions[None,:pool],freq)
        coef=rel@axis
        mu=rel@mean
        terms=coef*z[None,:pool]
        assert np.allclose(terms.sum(axis=2)+mu,live,atol=1e-11)
        rows={}
        out['cases'].append(dict(offset=off,pool=pool,rows=rows))
        for size in (16,32,64,128):
            groups=z[:pool].reshape(-1,size,128)
            local=coef.reshape(4,-1,size,128)
            box=np.where(local>=0.,local*groups.max(axis=1)[None,:,None,:],local*groups.min(axis=1)[None,:,None,:])
            parts=dict(box=(box.sum(axis=3)+mu.reshape(4,-1,size)).max(axis=2))
            for width in (2,8,16,32,64):
                subtotal=terms.reshape(4,-1,size,128//width,width).sum(axis=4)
                subtotal[:,:,:,0]+=mu.reshape(4,-1,size)
                parts[str(width)]=subtotal.max(axis=2).sum(axis=2)
            for label,cap in parts.items():
                assert (cap>=live.reshape(4,-1,size).max(axis=2)-1e-10).all()
                rows[f'{size}_{label}']=report(cap,marks,size,pivot,tau)
            print(off,size,{n:rows[f'{size}_{n}']['0.0625']['lower_cut_active_pages'] for n in parts},flush=True)
    with a.out.open('x') as f:
        json.dump(out,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')


if __name__=='__main__':
    main()
