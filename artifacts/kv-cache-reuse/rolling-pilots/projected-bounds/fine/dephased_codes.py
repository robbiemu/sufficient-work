#!/usr/bin/env python3
"""Physical-size shape screen for row-associated, dephased K PCA codes."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from hybrid_caps import report
from progressive_joint import fit_levels
from rank_screen import decode,digest
from rotary_screen import rotate


BASE=16
ROW=256
LINE=128


def upward_e4m3(x):
    values=[(2.**-9)*i for i in range(8)]
    values += [(1.+m/8.)*2.**(e-7) for e in range(1,15) for m in range(8)]
    values.append(np.inf)
    values=np.asarray(values)
    return values[np.searchsorted(values,x)]


def build(keys, basis, cold, rank):
    rotated=basis[:,:rank]
    proj=keys@rotated
    tail=keys-proj@rotated.T
    groups=tail.reshape(-1,BASE,tail.shape[1])
    mean=groups.mean(axis=1)
    peak=np.abs(mean).max(axis=1)
    exponent=np.where(peak==0,0,np.frexp(peak/7)[1])
    center=np.ldexp(np.clip(np.rint(np.ldexp(mean,-exponent[:,None])),-7,7),exponent[:,None])
    offset=tail-np.repeat(center,BASE,axis=0)
    rr=upward_e4m3(np.linalg.norm(offset,axis=1))
    fitted=[]
    widths=np.asarray([5]*16+[4]*16+[3]*(rank-32))
    for w,xi in zip(widths,proj.T,strict=True):
        levels=fit_levels(xi[:cold],1<<int(w))
        bucket=np.searchsorted((levels[:-1]+levels[1:])*0.5,xi)
        fitted.append(levels[bucket])
    fit=np.stack(fitted,axis=1)
    rp=upward_e4m3(np.linalg.norm(proj-fit,axis=1))
    assert np.isfinite(rp).all() and np.isfinite(rr).all()
    record=(int(widths.sum())//8+2)*BASE+66
    paid=(record+LINE-1)//LINE*LINE
    return rotated,center,fit,rp,rr,dict(bits_per_row=int(widths.sum()),codebook_B=int((1<<widths).sum()*2),record_B=paid)


def paid_screen(row_cap,live,marks,tau,pivot,n):
    def possible(cap,marks):
        weights=np.exp(np.minimum(0.,cap-pivot[:,None]))
        return (weights>=tau[:,None]*marks).any(axis=0)
    result={}
    for ancestor in (32,64,128,'no_parent'):
        choices={}
        result[str(ancestor)]=choices
        if ancestor=='no_parent':
            active=np.ones(len(marks),dtype=bool)
            plan=[('open',active,row_cap)]
        else:
            maxima=live.reshape(4,-1,ancestor).max(axis=2)
            mini=marks.reshape(-1,ancestor).min(axis=1)
            plan=[]
            for delta in (0.,1.,2.):
                upper=maxima+delta
                ok=possible(upper,mini)
                cut=np.minimum(row_cap,np.repeat(upper,ancestor,axis=1))
                plan.append((str(delta),np.repeat(ok,ancestor),cut))
        for name,reach,formula in plan:
            raw=reach&possible(formula,marks)
            assert (~possible(live,marks)|raw).all()
            choices[name]=dict(base_records=int(reach[::BASE].sum()),raw_B=int((raw.sum()+n-len(marks))*ROW))
    return result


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
    _,u=np.linalg.eigh(x[:cold].T@x[:cold]/cold); u=u[:,::-1]
    result=dict(archive_sha256=entry['archive_sha256'],config_sha256=cfg_sha,choices={})
    arrays={}
    for rank in (48,64):
        basis,center,coef,rp,rr,format=build(x,u,cold,rank)
        out=dict(record=format,cases=[])
        result['choices'][rank]=out
        for case in entry['rows']:
            off,pool=case['offset'],case['pool']; n=int(qp[off])+1
            query=q[off]/math.sqrt(k.shape[1]); score=query@k[:n].T
            pivot=score.max(axis=1); live=score[:,:pool]
            seed=p.ref.seed_for(('smollm3','pg19',entry['nominal'],17,0,n-1),0)
            marks=p.ref.ClockForest(p.ref.dyadic_roots(pool),seed).complete(pool)
            assert p.prior.sha(marks.astype('<f8').tobytes())==case['shared_mark_sha256']
            tau=np.exp2(-np.asarray(case['stops'])/4.)
            relative=rotate(query[:,None,:],-positions[None,:pool],freq)
            qc=relative@basis; qr=relative-qc@basis.T
            center_by_row=np.repeat(center[:pool//BASE],BASE,axis=0)
            approximate=relative@mean+np.einsum('hjr,jr->hj',qc,coef[:pool])+np.einsum('hjd,jd->hj',qr,center_by_row)
            cap=approximate+np.linalg.norm(qc,axis=2)*rp[None,:pool]+np.linalg.norm(qr,axis=2)*rr[None,:pool]
            assert np.all(cap>=live-1e-11)
            widths={}
            for size in (8,16,32,64,128):
                parent=cap.reshape(len(cap),-1,size).max(axis=2)
                widths[str(size)]=report(parent,marks,size,pivot,tau)
                arrays[f'dephased{rank}_{off}_{size}']=parent
            arrays[f'dephased{rank}_{off}_rows']=cap
            paid=paid_screen(cap,live,marks,tau,pivot,n)
            for prescreen in paid.values():
                for choice in prescreen.values():
                    choice['base_and_raw_B']=choice['raw_B']+format['record_B']*choice['base_records']
            out['cases'].append(dict(offset=off,row_cap_extra=np.quantile(cap-live,[.5,.95,.99]).tolist(),
                                     exact_ancestor_granted=paid,hybrid=widths))
            print(rank,off,format,[('32+',x['base_and_raw_B']) for x in paid['32'].values()],
                  'flat',paid['no_parent']['open']['base_and_raw_B'],flush=True)
    with a.out.open('x') as f:
        json.dump(result,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')
    with a.arrays.open('xb') as stream:
        np.savez_compressed(stream,**arrays)


if __name__=='__main__':
    main()
