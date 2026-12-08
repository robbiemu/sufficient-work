#!/usr/bin/env python3
"""Export parent-cap diagnostics and high-mark hybrid reachability."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from phase_band import bounds
from rank_screen import decode,digest


def report(cap, mark, size, pivot, tau):
    out={}
    marks=mark.reshape(-1,size)
    normal=np.log(tau)[:,None]+pivot[:,None]
    for t in (1/64,1/32,1/16,1/8):
        high=marks>t
        hi_mark=np.where(high,marks,np.inf).min(axis=1)
        writes=dict(low_raw_rows=int((~high).sum()),
                    lower_cut_active_pages=int((cap>=normal+math.log(t)).any(axis=0).sum()),
                    high_mark_active_pages=int((cap>=normal+np.log(hi_mark)).any(axis=0).sum()))
        out[f'{t:g}']=writes
    return out


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('repo','raw','lattice','arrays','report'):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    pilot=a.repo/'artifacts/kv-cache-reuse/rolling-pilots'
    ledger=json.loads((pilot/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())
    entry=next(x for x in ledger['cases'] if x['case']=='smollm3-pg19-65536')
    sys.path.insert(0,str(pilot/'progressive-prefix'))
    import progressive_rows as p
    import kv_cert_intervals as iv

    path=a.raw/'pg19-65536/layer_17.npz'
    assert digest(path)==entry['archive_sha256']
    with np.load(path,allow_pickle=False) as z:
        k=decode(z['k'][:,0]); q=decode(z['q'][:,:4]); pos=z['query_positions']
    lattice=np.fromfile(a.lattice,dtype='<i2').reshape(128,64).astype(np.float64)/2**14
    axes=np.linalg.qr(lattice,mode='reduced')[0]
    out={}; arrays={}
    for row in entry['rows']:
        off,m=row['offset'],row['pool']; n=int(pos[off])+1
        seed=p.ref.seed_for(('smollm3','pg19',entry['nominal'],17,0,n-1),0)
        mark=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
        assert p.prior.sha(mark.astype('<f8').tobytes())==row['shared_mark_sha256']
        query=q[off]/math.sqrt(k.shape[1]); sc=query@k[:n].T
        lo,hi=iv.scores(q[off],k[:n]); pivot=lo.max(axis=1)
        tau=np.exp2(-np.asarray(row['stops'])/4.)
        arrays.update({f'pivot_{off}':pivot,f'tau_{off}':tau,f'marks_{off}':mark,f'score_{off}':sc[:,:m]})
        sections={}; out[off]=dict(pool=m,sections=sections)
        for size in (8,16,32,64,128):
            scored=sc[:,:m].reshape(len(query),-1,size)
            upper=hi[:,:m].reshape(len(query),-1,size).max(axis=2)
            mean=scored.mean(axis=2)
            cov=mean+np.sqrt(((scored-mean[:,:,None])**2).sum(axis=2)*(size-1)/size)
            arms=dict(exact=upper,exact_plus1=upper+1.,exact_plus2=upper+2.,covariance=cov)
            for rank in (48,64):
                caps,_,_=bounds(k[:m],query,axes[:,:rank],size)
                arms[f'band{rank}']=caps['pure']
            for arm,cap in arms.items():
                assert (cap+1e-10>=upper).all()
                arrays[f'{arm}_{off}_{size}']=cap
                sections[f'{arm}_{size}']=report(cap,mark,size,pivot,tau)
            print(off,size,{kind:sections[f'{kind}_{size}']['0.0625']['lower_cut_active_pages'] for kind in arms},'of',m//size,flush=True)
    with a.arrays.open('xb') as stream:
        np.savez_compressed(stream,**arrays)
    with a.report.open('x') as stream:
        json.dump(dict(description='Dense nominal diagnostics, grants and byte-unfunded candidate shape only.',
                       archive_sha256=entry['archive_sha256'],lattice_sha256=digest(a.lattice),cases=out),stream,indent=2,sort_keys=True)
        stream.write('\n')


if __name__=='__main__':
    main()
