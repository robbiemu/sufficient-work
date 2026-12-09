#!/usr/bin/env python3
"""Exact dyadic threshold/rank lower bounds for transformed directions."""
import argparse
from collections import defaultdict
from fractions import Fraction
import json
import math
from pathlib import Path
import sys
import numpy as np
from continuum import ROOT, RAW, CONFIG, load, decode, digest, rotate

PILOT = ROOT/'artifacts/kv-cache-reuse/rolling-pilots'
sys.path[:0] = [str(PILOT/'projected-bounds'/p) for p in ('exact/checked','exact','screen')]
sys.path[:0] += [str(PILOT/'progressive-prefix'),str(ROOT/'scripts')]
from block_support import COMPARATORS, LEVELS
from physical_rows import fitted_basis, prior, wire

D, LINE = 128,128
APPROX_ROOM={0:968448,383:1522176}
Q_SHIFT = 28
K_SHIFT = 23
LOG2_LO = float.fromhex('0x1.62e42fefa39efp-1')
LOG2_HI = math.nextafter(LOG2_LO, math.inf)
_N = 64
_ln_series = sum(Fraction(2,(2*i+1)*3**(2*i+1)) for i in range(_N))
_ln_tail = Fraction(2, (2*_N+1)*3**(2*_N+1)) / (1-Fraction(1,9))
assert Fraction(LOG2_LO) <= _ln_series and _ln_series+_ln_tail <= Fraction(LOG2_HI)

def roots(n):
    i=0
    while n or i:
        if not n:
            break
        w=1<<(n.bit_length()-1)
        yield slice(i,i+w)
        i+=w
        n-=w

def l1(x):
    return int(np.abs(x).sum(1).max())

def prep_basis(basis):
    assert basis.dtype.kind=='i' and np.abs(basis).max() < 1<<15 and basis.shape==(D,D)
    return basis.astype('<i2')

def signed_box(ext,coeff):
    return np.maximum(coeff,0)@ext[1] + np.minimum(coeff,0)@ext[0]

def dot_budget(a,b):
    return int((np.abs(a).astype(object)@np.abs(b).max(0).astype(object)).max())

def direction_payload(basis,key_lattice,query_lattice,pair,mode):
    selected=prep_basis(basis).astype('i8')
    lim=l1(selected)*int(np.abs(key_lattice).max())
    assert lim < 2**53
    projected=(key_lattice.astype(np.float64)@selected.T.astype(np.float64)).astype(np.int64)
    # Post score rail is signed int16 at 2^(-6), bounded and outward both sides.
    # Give the floor all exact sorted projections; the physical replay will pay
    # floor/ceiling quantized values and the separate signed residual record.
    unit=2**(K_SHIFT+9-6)
    assert -32768*unit <= projected.min() <= projected.max() <= 32767*unit
    q= np.ldexp(query_lattice.astype('f8'),-Q_SHIFT)
    # Same fixed-point proposal as the earlier packed physical row reader.
    proposal=np.linalg.solve(np.ldexp(selected.T.astype('f8'),-9),q.T).T
    coeff=np.rint(np.ldexp(proposal,19)).astype(np.int64)
    assert l1(coeff)*int(np.abs(selected).max())<2**53
    resid=query_lattice-coeff@selected
    # Work at common 2^(-51) native-dot scale.
    raw_bound=dot_budget(query_lattice,key_lattice)
    err_bound=dot_budget(resid,key_lattice)
    cap_bound=dot_budget(coeff,projected)
    assert raw_bound < 2**62 and err_bound + cap_bound < 2**62, (raw_bound,err_bound,cap_bound)
    audits=(pair[0],pair[1])
    return selected,projected,coeff,resid

def thresholds(offset,live,weights):
    plo,phi=prior.inv_sqrt(D)
    raw_cut={}
    for tag,gap in weights.items():
        # The upper and lower are directed and include slack from scalar
        # log(2) and division (2^-51 dots are exactly representable).
        delta_lo=prior.down(-gap*LOG2_HI)
        delta_hi=prior.up(-gap*LOG2_LO)
        unit=-(Q_SHIFT+K_SHIFT)
        if not np.any(gap):
            bound=np.stack([live,live])
        else:
            below=np.floor(prior.down(np.ldexp(prior.down(delta_lo/plo),-unit))).astype(np.int64)
            above=np.ceil(prior.up(np.ldexp(prior.up(delta_hi/phi),-unit))).astype(np.int64)
            bound=np.stack([live+below,live+above])
            assert (bound[0]<bound[1]).all()
        raw_cut[tag]=bound
    return raw_cut

def raw_floor(ordered, coeff, box_lo, threshold, dual=False):
    values=np.where(coeff[None]>=0, ordered[::-1], ordered)*coeff[None]
    box=values.sum(1)
    assert (box[:-1]>=box[1:]).all()
    depth=len(box)-int(np.searchsorted(box[::-1],int(threshold)-box_lo,'right'))
    if not dual:
        return depth,0
    possible=0
    rank=np.arange(len(ordered),dtype=np.int64)[:,None]
    for exp in range(16,51,2):
        t=1<<exp
        if t * (len(ordered)-1) + int(np.abs(values).max()) >= 1<<63:
            continue
        bound=sum(map(int,(t*rank+values).min(axis=0)))+box_lo-int(threshold)
        possible=max(possible,-(-bound//t))
    return depth,possible

def phase_head_bases(canon,freq,phase,metric):
    external=rotate(canon,np.asarray(phase),freq)
    value,vector=np.linalg.eigh(metric)
    transform=(vector*np.sqrt(value))@vector.T
    inverse=(vector*(1./np.sqrt(value)))@vector.T
    res=[]
    for h in range(4):
        a=external[:,h,:]@transform
        cov=(a.T@a)/len(a)
        _,vec=np.linalg.eigh(cov)
        res.append(np.rint(np.ldexp(vec.T[::-1]@inverse,9)).astype('i8'))
    return res

def phase_mean_bases(canon,freq,phase,metric):
    external=rotate(canon,np.asarray(phase),freq)
    value,vector=np.linalg.eigh(metric)
    value=np.sqrt(value)
    transform=(vector*value)@vector.T
    inverse=(vector/value)@vector.T
    res=[]
    for h in range(4):
        a=external[:,h,:]@transform
        mean=a.mean(0)
        mean/=np.linalg.norm(mean)
        p=np.eye(D)-np.outer(mean,mean)
        _,_,v=np.linalg.svd(a@p,full_matrices=False)
        b=np.r_[mean[None],v[:-1]]
        assert abs(b@b.T-np.eye(D)).max()<1.e-8
        res.append(np.rint(np.ldexp(b@inverse,9)).astype('i8'))
    return res

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    ap.add_argument('--dual',action='store_true')
    args=ap.parse_args()
    source,freq,canon=load()
    with np.load(source,allow_pickle=False) as z:
        k=decode(z['k'][:,0])
        query=decode(z['q'][[0,383],:4])
        positions=z['query_positions'][[0,383]].astype(int)
    ki=np.ldexp(k,K_SHIFT).astype(np.int64)
    qi=np.ldexp(query,Q_SHIFT).astype(np.int64)
    assert np.array_equal(ki,np.ldexp(k,K_SHIFT)) and np.array_equal(qi,np.ldexp(query,Q_SHIFT))
    cov=(k[:65024]-k[:65024].mean(0)).T@(k[:65024]-k[:65024].mean(0))/65024
    configs={}
    for flavor in ('native-ends','external-ends','query-ends','partial-ends'):
        configs[flavor]=fitted_basis(RAW,flavor)
    configs['native-coordinates']=np.eye(D,dtype='i8')<<9
    results={}
    out=dict(archive_sha256=digest(source),config_sha256=digest(CONFIG),
             calibration_sha256={name:digest(RAW/name/'layer_17.npz') for name in ('pg19-16384','pg19-32768','ruler-16384','ruler-32768','ruler-65536')},
             results=results)
    for i,off in enumerate((0,383)):
        visible=int(positions[i])+1
        m=(visible-64)//128*128
        assert visible-m in (64,65)
        split=COMPARATORS[off][0]
        q=qi[i]
        prefix=ki[:m]
        assert dot_budget(q,ki[:visible]) < 2**62
        dot=q@ki[:visible].T
        true=dot.max(1)
        warm=np.concatenate(([0],np.arange(m,visible)))
        assert np.array_equal(dot[:,warm].max(1),true)
        # Exact attained levels are an oracle grant used for direct comparison.
        level=np.array(LEVELS[off])
        cases={0:0,18:18,32:5+level/4,16:4+level/4}
        cuts=thresholds(off,true,cases)
        truth={}
        for tag,(lo,hi) in cuts.items():
            truth[tag]=(dot[:,:m]>=hi[:,None]).any(0).sum().item()
            if tag!=0:
                assert np.array_equal(dot[:,:m]>=hi[:,None],dot[:,:m]>=lo[:,None])
        results[off]=dict(pool=m,visible=visible,pivot=dot.argmax(1).tolist(),high_counts=truth,levels=level.tolist(),
                         bounds={},mfg_room_c2_18_B=APPROX_ROOM[off],split_K_B=split)
        names=dict(configs)
        # Both phase schedules are public fixed capture setup metadata, and
        # no query from the tested PG-19 archive supplies either basis.
        names['head-key-covariance']=phase_head_bases(canon,freq,int(positions[i]),cov)
        names['head-key-covariance-half']=phase_head_bases(canon,freq,int(positions[i]),np.linalg.cholesky(cov)@np.eye(D)@np.linalg.cholesky(cov).T+.2*np.eye(D))
        names['head-phase-mean']=phase_mean_bases(canon,freq,int(positions[i]),cov)
        for name,b in names.items():
            rlist=list(roots(m))
            parts={tag:np.zeros((len(rlist),4,3),dtype=np.int64) for tag in cases}
            for hs,bb in ([([h],b[h]) for h in range(4)] if isinstance(b,list) else [(list(range(4)),b)]):
                b,values,coefs,residual=direction_payload(bb,prefix,q[hs],(off,name),None)
                for r,R in enumerate(rlist):
                    K=prefix[R]
                    # Every valid upper residual cap on a nonempty remainder
                    # is at least the exact residual minimum of the full run.
                    # Grant that minimum even when its row has been removed.
                    e=(residual@K.T).min(1)
                    sorted_vals=np.sort(values[R],axis=0)
                    for p,h in enumerate(hs):
                        for tag,lim in cuts.items():
                            below,reads=raw_floor(sorted_vals,coefs[p],int(e[p]),int(lim[1,h]),args.dual)
                            # Full pay is allowed if the root is exhausted.
                            price=min((R.stop-R.start)*256,below*256+4*reads)
                            parts[tag][r,h]=below,reads,price
            summary={}
            for tag,by_root in parts.items():
                nrows=int(by_root[:,:,0].max(axis=1).sum())
                bill=int(by_root[:,:,2].max(axis=1).sum())+(visible-m)*256
                summary[tag]=dict(by_root=by_root.tolist(),necessary_raw_rows=nrows,
                                  relaxed_query_B=bill,
                                  nominal_truth_rows=truth[tag],
                                  extra_raw_above_truth_B=256*(nrows-truth[tag]))
            results[off]['bounds'][name]=summary
            print(off,name,
                  [(tag,arm['necessary_raw_rows'],arm['relaxed_query_B']) for tag,arm in summary.items()],flush=True)
    with args.out.open('x') as f:
        json.dump(out,f,sort_keys=True,indent=2,allow_nan=False)
        f.write('\n')

if __name__=='__main__':
    main()

