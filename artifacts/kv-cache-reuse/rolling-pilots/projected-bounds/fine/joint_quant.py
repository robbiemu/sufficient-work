#!/usr/bin/env python3
"""Screen joint row codes with exact ancestor supports and original marks granted."""

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from rank_screen import decode, digest, quantiles


LEAF = 8
GROUP = 16
LEVELS = 32


def codebook(x):
    """Fixed five-bit scalar Lloyd centers, trained on the cold sealed rows."""
    centers = []
    for column in x.T:
        levels = np.quantile(column, (np.arange(LEVELS)+0.5)/LEVELS)
        for _ in range(20):
            cuts = (levels[:-1] + levels[1:])*0.5
            codes = np.searchsorted(cuts,column)
            sums = np.bincount(codes,weights=column,minlength=LEVELS)
            counts = np.bincount(codes,minlength=LEVELS)
            levels = np.divide(sums, counts, out=levels.copy(), where=counts>0)
        centers.append(levels)
    return np.asarray(centers)


def quantize(x, book):
    levels = []
    codes = []
    for coord, nearest in zip(x.T, book, strict=True):
        cuts = (nearest[:-1] + nearest[1:])*0.5
        i = np.searchsorted(cuts, coord)
        codes.append(i)
        levels.append(nearest[i])
    return np.array(levels).T.copy(),np.array(codes,dtype='u1').T.copy()


def score_caps(k, k_hat, q):
    approximation = q @ k_hat.T
    d = k - k_hat
    residual = d.reshape(len(d),-1,GROUP)
    q_grouped = q.reshape(len(q),-1,GROUP)
    norms = np.linalg.norm(residual,axis=2)
    grouped = np.linalg.norm(q_grouped,axis=2) @ norms.T
    signs = np.signbit(residual)
    paired = []
    for head in q_grouped:
        compatible = signs==np.signbit(head)[None]
        directional = np.sqrt(np.where(compatible,head[None]**2,0.).sum(axis=2))
        paired.append((directional*norms).sum(axis=1))
    return dict(grouped=approximation+grouped, orthant=approximation+np.array(paired), approximation=approximation)


def bill(cap, live, marks, shift, tau, visible, record_B):
    group_peak = live.reshape(len(live),-1,LEAF).max(axis=2)
    cap = cap.reshape(len(live),-1,LEAF).max(axis=2)
    assert (cap >= group_peak-1e-10).all()
    parent = live.reshape(len(live),-1,2*LEAF).max(axis=2)
    parent_marks = marks.reshape(-1,2*LEAF).min(axis=1)
    parent_weight = np.exp(np.minimum(0.,parent-shift[:,None]))
    parent_live = (parent_weight >= (tau[:,None]*parent_marks)).any(axis=0)
    # All caps and inference above leaf level are granted. Exact ancestor
    # supports enforce minimum possible leaf coverage for the arm.
    envelope = np.minimum(cap,np.repeat(parent,2,axis=1))
    weights = np.exp(np.minimum(0.,envelope-shift[:,None]))
    proposal = (np.repeat(weights,LEAF,axis=1) >= (tau[:,None]*marks)).any(axis=0)
    assert (np.repeat(parent_live,2*LEAF) | ~proposal).all()
    reads = int(2*parent_live.sum())
    raw_B = 256*(int(proposal.sum())+visible-len(marks))
    charged = reads*record_B
    return dict(leaf_cap_excess=quantiles(cap-group_peak,axis=1),proposed=int(proposal.sum()),raw_B=raw_B,
                leaf_records=reads,one_leaf_B=record_B,leaf_read_B=charged,lower_B=charged+raw_B)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ('repo','raw','out'):
        ap.add_argument(name,type=Path)
    a = ap.parse_args()
    pilot = a.repo/'artifacts/kv-cache-reuse/rolling-pilots'
    ledger = json.loads((pilot/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())
    entry = next(x for x in ledger['cases'] if x['case']=='smollm3-pg19-65536')
    sys.path.insert(0,str(pilot/'progressive-prefix'))
    import progressive_rows as p

    path=a.raw/'pg19-65536/layer_17.npz'
    assert digest(path)==entry['archive_sha256']
    with np.load(path,allow_pickle=False) as z:
        k=decode(z['k'][:,0]); q=decode(z['q'][:,:4]); positions=z['query_positions']
    cold=entry['rows'][0]['pool']
    mu=k[:cold].mean(axis=0)
    x=k-mu
    _,v=np.linalg.eigh(x[:cold].T@x[:cold]/cold)
    frames=dict(native=np.eye(x.shape[1]),pca=v[:,::-1])
    result=dict(archive_sha256=entry['archive_sha256'],numpy=np.__version__,cases=[])
    for name,frame in frames.items():
        features=x @ frame
        learned=codebook(features[:cold]).astype('<f2').astype(np.float64)
        fitted,codes=quantize(features,learned)
        assert codes.max()<LEVELS
        for case in entry['rows']:
            off,pool=case['offset'],case['pool']
            visible=int(positions[off])+1
            query=q[off]/math.sqrt(k.shape[1]); dual=query@frame
            offset = query @ mu
            seed=p.ref.seed_for(('smollm3','pg19',entry['nominal'],17,0,visible-1),0)
            marks=p.ref.ClockForest(p.ref.dyadic_roots(pool),seed).complete(pool)
            assert p.prior.sha(marks.astype('<f8').tobytes())==case['shared_mark_sha256']
            score=query@k[:visible].T
            live=score[:,:pool]; shift=score.max(axis=1)
            tau=np.exp2(-np.asarray(case['stops'])/4.)
            cap=score_caps(features[:pool],fitted[:pool],dual)
            assert np.allclose(score[:,:pool],dual @ features[:pool].T + offset[:,None],atol=1e-11)
            out=dict(offset=off,frame=name,raw_split_B=case['split']['query_K_B'],
                     optimistic_byte_model='true ancestors, exact marks and pivot, exact residual group norms and exact basis. Charge only nominal physical leaf record sizes and raw reads. No directory or ancestor spending.')
            out['rmse_apx']=np.sqrt(np.mean((cap['approximation']+offset[:,None]-live)**2,axis=1)).tolist()
            out['ideal']=bill(live,live,marks,shift,tau,visible,0)
            fits=dict(grouped=768,orthant=896)
            for recipe,record_B in fits.items():
                out[recipe]=bill(cap[recipe]+offset[:,None],live,marks,shift,tau,visible,record_B)
            print(name,off,[(r,out[r]['raw_B'],out[r]['lower_B']) for r in ('ideal',*fits)],flush=True)
            result['cases'].append(out)
    with a.out.open('x') as f:
        json.dump(result,f,indent=2,sort_keys=True,allow_nan=False)
        f.write('\n')


if __name__=='__main__':
    main()
