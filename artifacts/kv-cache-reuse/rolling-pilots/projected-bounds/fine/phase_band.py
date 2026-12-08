#!/usr/bin/env python3
"""Frozen calibration span fit on a prospective 512-position band."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from rank_screen import CALIBRATION, decode, digest
from rotary_screen import rotate
from local_screen import stats


def band_axes(center_cov, positions, freq):
    transported = np.zeros_like(center_cov)
    for position in positions:
        partial = rotate(center_cov,np.asarray(position),freq)
        transported += rotate(partial.T,np.asarray(position),freq).T
    transported /= len(positions)
    values,vectors=np.linalg.eigh(transported)
    axes=vectors[:,::-1].copy()
    for col in axes.T:
        if col[np.argmax(np.abs(col))]<0:
            col *= -1
    return values[::-1],axes


def bounds(x, q, axes, leaf):
    xc, qc = x@axes,q@axes
    rem = x - xc@axes.T
    qr = q - qc@axes.T
    rem_blocks = rem.reshape(-1,leaf,x.shape[1])
    centers = rem_blocks.mean(axis=1)
    p = qc @ xc.T
    proj_max = p.reshape(len(q),-1,leaf).max(axis=2)
    score_center = qr@centers.T
    radius = np.linalg.norm(rem_blocks-centers[:,None,:],axis=2).max(axis=1)
    pdot = qr @ rem.T
    maxs = pdot.reshape(len(q),-1,leaf).max(axis=2)
    return dict(pure=proj_max+score_center+np.linalg.norm(qr,axis=1)[:,None]*radius,
                exact_residual=proj_max+maxs),qr,pdot


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('repo','raw','config','out','lattice'):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    pilot=a.repo/'artifacts/kv-cache-reuse/rolling-pilots'
    ledger=json.loads((pilot/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())
    entry=next(x for x in ledger['cases'] if x['case']=='smollm3-pg19-65536')
    sys.path.insert(0,str(pilot/'progressive-prefix'))
    import progressive_rows as p

    config=json.loads(a.config.read_bytes()); cfg_sha=digest(a.config)
    assert config['no_rope_layers'][17] and config['rope_scaling'] is None
    freq=(np.float32(1.) / np.float32(config['rope_theta'])**(np.arange(0,128,2,dtype=np.float32)/128)).astype(np.float64)
    canon, inputs = [],{}
    for name in CALIBRATION:
        path=a.raw/name/'layer_17.npz'
        inputs[name]=digest(path)
        with np.load(path,allow_pickle=False) as z:
            canon.append(rotate(decode(z['q'][:,:4]),-z['query_positions'][:,None],freq).reshape(-1,128))
    canon=np.concatenate(canon)
    cov=canon.T@canon/len(canon)
    path=a.raw/'pg19-65536/layer_17.npz'
    inputs['pg19-65536']=digest(path)
    assert inputs['pg19-65536']==entry['archive_sha256']
    assert cfg_sha==json.loads(path.with_name('manifest.json').read_bytes())['checkpoint_sha256']['config.json']
    with np.load(path,allow_pickle=False) as z:
        k=decode(z['k'][:,0]); q=decode(z['q'][:,:4]); query_positions=z['query_positions']
    begin=int(query_positions[0]); end=begin+512
    positions=np.arange(begin,end,8)
    _,axis=band_axes(cov,positions,freq)
    # Signed dyadic lattice frame for independent experiments. All results
    # in this file deliberately grant the exact orthonormal eigenvectors.
    # Using the published approximate frame requires a corrected remainder.
    packed=np.rint(axis[:,:64]*(1<<14)).astype('<i2')
    with a.lattice.open('xb') as f:
        f.write(packed.tobytes())
    result=dict(inputs=inputs,config_sha256=cfg_sha,phase_begin=begin,phase_end_exclusive=end,phase_calibration_stride=8,
                packed_format='row-major 128x64 signed int16 at step 2^-14',packed_sha256=digest(a.lattice),cases=[])
    for case in entry['rows']:
        off,m=case['offset'],case['pool']; n=int(query_positions[off])+1
        query=q[off]/math.sqrt(k.shape[1]); live=query@k[:n].T; shift=live.max(axis=1); live=live[:,:m]
        seed=p.ref.seed_for(('smollm3','pg19',entry['nominal'],17,0,n-1),0)
        marks=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
        assert p.prior.sha(marks.astype('<f8').tobytes())==case['shared_mark_sha256']
        out=dict(offset=off,rank={})
        for rank in (16,24,31,40,48,56,64):
            dirs=axis[:,:rank]
            trial=dict()
            out['rank'][rank]=trial
            for leaf in (8,16,32):
                b,rq,resid=bounds(k[:m],query,dirs,leaf)
                trial[str(leaf)]={name:stats(cap,live,marks,shift,case['stops'],n,leaf) for name,cap in b.items()}
                trial['q_residual_fraction']=(np.linalg.norm(rq,axis=1)/np.linalg.norm(query,axis=1)).tolist()
                trial['dot_rmse']=np.sqrt((resid**2).mean(axis=1)).tolist()
            print(off,rank,np.round(trial['q_residual_fraction'],3),np.round(trial['dot_rmse'],3),
                  [trial[str(leaf)]['pure']['raw_B'] for leaf in (8,16,32)],flush=True)
        result['cases'].append(out)
    with a.out.open('x') as f:
        json.dump(result,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')


if __name__=='__main__':
    main()
