#!/usr/bin/env python3
"""Grouped error shapes for a dephased rank-64 joint row-support record."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from dephased_codes import BASE,paid_screen
from hybrid_caps import report
from progressive_joint import fit_levels
from rank_screen import decode,digest
from rotary_screen import rotate


def upward_store(norms,cold):
    values=[]
    for group in norms[:cold].T:
        high=float(np.quantile(group,.9999))
        # One infinity in the codebook preserves the upper even for overflow.
        v=(np.r_[0.,high*(5./4.)**np.arange(-13,1),np.inf]).astype('<f2')
        v[1:-1]=np.nextafter(v[1:-1],np.ones_like(v[1:-1])*np.inf)
        values.append(v.astype(np.float64))
    values=np.stack(values,axis=0)
    return np.stack([v[np.searchsorted(v,x)] for x,v in zip(norms.T,values,strict=True)],axis=1)


def build(k,axis,cold,rank):
    z=k@axis
    projection=z[:,:rank]
    resid=z[:,rank:]
    geom=resid.reshape(-1,BASE,resid.shape[1])
    mean=geom.mean(axis=1)
    peak=np.abs(mean).max(axis=1)
    exponent=np.where(peak==0,0,np.frexp(peak/7)[1])
    center=np.ldexp(np.clip(np.rint(np.ldexp(mean,-exponent[:,None])),-7,7),exponent[:,None])
    offset=resid-np.repeat(center,BASE,axis=0)
    norms_resid=upward_store(np.linalg.norm(offset.reshape(len(k),-1,16),axis=2),cold)
    fitted, bottom, top=[],[],[]
    code_width=np.asarray([5]*16+[4]*16+[3]*(rank-32))
    for w,xi in zip(code_width,projection.T,strict=True):
        levels=fit_levels(xi[:cold],1<<int(w))
        cuts=np.r_[-np.inf,.5*(levels[:-1]+levels[1:]),np.inf]
        digit=np.searchsorted(cuts[1:-1],xi)
        fitted.append(levels[digit])
        bottom.append(cuts[digit]-levels[digit])
        top.append(cuts[digit+1]-levels[digit])
    fit=np.stack(fitted,axis=1)
    norms_proj=upward_store(np.linalg.norm((projection-fit).reshape(len(k),-1,16),axis=2),cold)
    return center,fit,norms_resid,norms_proj,np.stack(bottom,axis=1),np.stack(top,axis=1)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('repo','raw','config','out','arrays'):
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
    cold=entry['rows'][0]['pool']; final_pool=entry['rows'][-1]['pool']
    positions=np.arange(final_pool)
    before=rotate(k[:final_pool],-positions,freq)
    mean=before[:cold].mean(axis=0)
    x=before-mean
    _,axis=np.linalg.eigh(x[:cold].T@x[:cold]/cold); axis=axis[:,::-1]
    out=dict(archive_sha256=entry['archive_sha256'],config_sha256=cfg_sha,choices={})
    arrays={}
    for rank in (48,64):
        center,fit,norms_res,norms_proj,lo_i,hi_i=build(x,axis,cold,rank)
        packed_bytes={48:512,64:640}[rank]
        choices=[]
        out['choices'][rank]=dict(record_B=packed_bytes,cases=choices)
        for case in entry['rows']:
            off,pool=case['offset'],case['pool']; vis=int(qp[off])+1
            query=q[off]/math.sqrt(k.shape[1]); score=query@k[:vis].T
            pivot=score.max(axis=1); live=score[:,:pool]
            seed=p.ref.seed_for(('smollm3','pg19',entry['nominal'],17,0,vis-1),0)
            marks=p.ref.ClockForest(p.ref.dyadic_roots(pool),seed).complete(pool)
            assert p.prior.sha(marks.astype('<f8').tobytes())==case['shared_mark_sha256']
            tau=np.exp2(-np.asarray(case['stops'])/4.)
            relative=rotate(query[:,None,:],-positions[None,:pool],freq)
            coeff=relative@axis; top,tail=coeff[:,:,:rank],coeff[:,:,rank:]
            midpoint=relative@mean+np.einsum('hjr,jr->hj',top,fit[:pool])
            midpoint+=np.einsum('hjd,jd->hj',tail,np.repeat(center[:pool//BASE],BASE,axis=0))
            qres=np.linalg.norm(tail.reshape(4,pool,-1,16),axis=3)
            qproj=np.linalg.norm(top.reshape(4,pool,-1,16),axis=3)
            res=np.sum(qres*norms_res[None,:pool],axis=2)
            proj=np.sum(qproj*norms_proj[None,:pool],axis=2)
            cell=np.where(top>0,top*hi_i[None,:pool],np.where(top<0,top*lo_i[None,:pool],0.)).sum(axis=2)
            bound=midpoint+res+np.minimum(proj,cell)
            assert np.all(bound>=live-1e-11)
            paid=paid_screen(bound,live,marks,tau,pivot,vis)
            for values in paid.values():
                for d in values.values():
                    d['base_and_raw_B']=d['raw_B']+packed_bytes*d['base_records']
            choices.append(dict(offset=off,row_cap_error=np.quantile(bound[np.isfinite(bound)]-live[np.isfinite(bound)],[.5,.95,.99]).tolist(),
                                nonfinite_caps=int((~np.isfinite(bound)).sum()),
                                projection_error_factor=np.quantile(proj[np.isfinite(proj)],[.5,.95]).tolist(),
                                residual_error_factor=np.quantile(res[np.isfinite(res)],[.5,.95]).tolist(),
                                exact_ancestor_granted=paid,hybrid={} ))
            arrays[f'grouped{rank}_{off}_rows']=bound
            for s in (8,16,32,64,128):
                parent=bound.reshape(4,-1,s).max(axis=2)
                arrays[f'grouped{rank}_{off}_{s}']=parent
                choices[-1]['hybrid'][str(s)]=report(parent,marks,s,pivot,tau)
            print(rank,off,packed_bytes,choices[-1]['row_cap_error'],
                  [d['base_and_raw_B'] for d in paid['32'].values()],paid['no_parent']['open']['base_and_raw_B'],flush=True)
    with a.out.open('x') as f:
        json.dump(out,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')
    with a.arrays.open('xb') as stream:
        np.savez_compressed(stream,**arrays)


if __name__=='__main__':
    main()
