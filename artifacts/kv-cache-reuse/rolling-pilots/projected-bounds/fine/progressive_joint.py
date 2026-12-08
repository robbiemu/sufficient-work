#!/usr/bin/env python3
"""Screen a 3+2-bit joint row-support ladder beneath favorable parent caps."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from rank_screen import decode, digest


BASE = 16
FINE = 4
BLOCK = 16
LINE = 128
BASE_B = 896   # 16 rows, 48 packed code bytes and 8 upper radius bytes per row
FINE_B = 256   # 4 rows, 32 packed code bytes and 8 upper radius bytes per row plus line padding


def fit_levels(col, size):
    levels = np.quantile(col,(np.arange(size)+0.5)/size)
    for _ in range(24):
        codes = np.searchsorted((levels[1:]+levels[:-1])*0.5,col)
        counts = np.bincount(codes,minlength=size)
        sums = np.bincount(codes,weights=col,minlength=size)
        levels = np.divide(sums,counts,out=levels.copy(),where=counts>0)
    return levels.astype('<f2').astype(np.float64)


def approximate(k, cold):
    coarse, fine = np.empty_like(k), np.empty_like(k)
    for i,x in enumerate(k.T):
        outer = fit_levels(x[:cold],8)
        cells = np.searchsorted((outer[1:]+outer[:-1])*0.5,x)
        coarse[:,i] = outer[cells]
        for b in range(8):
            child = cells==b
            calibration = child[:cold]
            inner = fit_levels(x[:cold][calibration],4) if calibration.any() else np.repeat(outer[b],4)
            fine[child,i] = inner[np.searchsorted((inner[1:]+inner[:-1])*0.5,x[child])]
    return coarse, fine


def enclosing_radii(k, approx):
    norms = np.linalg.norm((k-approx).reshape(len(k),-1,BLOCK),axis=2)
    # Encode upward in unsigned signless E4M3 slots. One infinite fallback
    # code means this row may be conservatively bought raw.
    units = [0.] + [2.**-9 * i for i in range(1,8)]
    units.extend((1.+mantissa/8.)*2.**(exponent-7) for exponent in range(1,15) for mantissa in range(8))
    units.append(np.inf)
    units = np.asarray(units)
    return units[np.searchsorted(units,norms)]


def scores(approx, radii, q):
    return q@approx.T + np.linalg.norm(q.reshape(len(q),-1,BLOCK),axis=2)@radii.T


def group(x, width):
    return x.reshape(len(x),-1,width)


def final_mask(cap, limit, marks, shift, levels):
    weights = np.exp(np.minimum(0.,np.minimum(cap,limit)-shift[:,None]))
    return (weights >= (levels[:,None]*marks)).any(axis=0)


def bill(live, base, fine, shift, marks, tau, tail, ancestor, recipe):
    ancestor_cap = group(live,ancestor).max(axis=2)
    if recipe == 'covariance':
        blocks = group(live,ancestor)
        mean = blocks.mean(axis=2)
        ancestor_cap = mean + np.sqrt(((blocks-mean[:,:,None])**2).sum(axis=2)*(ancestor-1)/ancestor)
    else:
        ancestor_cap += recipe
    can_reach = final_mask(ancestor_cap,ancestor_cap,marks.reshape(-1,ancestor).min(axis=1),shift,tau)
    reached = np.repeat(can_reach,ancestor)
    inherited = np.repeat(ancestor_cap,ancestor,axis=1)
    partial = reached & final_mask(base,inherited,marks,shift,tau)
    refined = partial & final_mask(fine,inherited,marks,shift,tau)
    fine_tiles = partial.reshape(-1,FINE).sum(axis=1)>=2
    buy_rows = np.where(np.repeat(fine_tiles,FINE),refined,partial)
    actual = final_mask(live,live,marks,shift,tau)
    assert (~actual|buy_rows).all()
    base_reads = int(reached[::BASE].sum())
    fine_reads = int(fine_tiles.sum())
    raw_reads = int(buy_rows.sum())
    return dict(recipe=recipe,ancestor=ancestor,base_reads=base_reads,base_B=BASE_B*base_reads,
                base_proposals=int(partial.sum()),fine_reads=fine_reads,fine_B=FINE_B*fine_reads,raw_reads=raw_reads,
                raw_B=256*(raw_reads+tail),total_B=BASE_B*base_reads+FINE_B*fine_reads+256*(raw_reads+tail))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ('repo','raw','out'):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    pilot=a.repo/'artifacts/kv-cache-reuse/rolling-pilots'
    ledger=json.loads((pilot/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())
    entry=next(x for x in ledger['cases'] if x['case']=='smollm3-pg19-65536')
    sys.path.insert(0,str(pilot/'progressive-prefix'))
    import progressive_rows as p

    path=a.raw/'pg19-65536/layer_17.npz'
    assert digest(path)==entry['archive_sha256']
    with np.load(path,allow_pickle=False) as z:
        k=decode(z['k'][:,0]); q=decode(z['q'][:,:4]); positions=z['query_positions']
    cold=entry['rows'][0]['pool']
    outer,inner=approximate(k,cold)
    base_norms,enclosed_norms=enclosing_radii(k,outer),enclosing_radii(k,inner)
    result=dict(archive_sha256=entry['archive_sha256'],numpy=np.__version__,cases=[])
    for case in entry['rows']:
        off,m=case['offset'],case['pool']; n=int(positions[off])+1
        query=q[off]/math.sqrt(k.shape[1])
        seed=p.ref.seed_for(('smollm3','pg19',entry['nominal'],17,0,n-1),0)
        marks=p.ref.ClockForest(p.ref.dyadic_roots(m),seed).complete(m)
        assert p.prior.sha(marks.astype('<f8').tobytes())==case['shared_mark_sha256']
        live=query@k[:n].T
        shift,live=live.max(axis=1),live[:,:m]
        base,fine=scores(outer[:m],base_norms[:m],query),scores(inner[:m],enclosed_norms[:m],query)
        assert (base>=live-1e-11).all() and (fine>=live-1e-11).all()
        tau=np.exp2(-np.asarray(case['stops'])/4.)
        measurements=dict(offset=off,base_error=np.quantile(base-live,[.5,.95]).tolist(),
                          fine_error=np.quantile(fine-live,[.5,.95]).tolist(),split_B=case['split']['query_K_B'],rows=[])
        for ancestor in (16,32,64):
            for recipe in (0.,1.,2.,'covariance'):
                measurements['rows'].append(bill(live,base,fine,shift,marks,tau,n-m,ancestor,recipe))
        print(off,measurements['base_error'],measurements['fine_error'],flush=True)
        for r in measurements['rows']:
            print(r['ancestor'],r['recipe'],r['total_B'],r['base_reads'],r['raw_reads'],flush=True)
        result['cases'].append(measurements)
    with a.out.open('x') as f:
        json.dump(result,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')


if __name__=='__main__':
    main()
