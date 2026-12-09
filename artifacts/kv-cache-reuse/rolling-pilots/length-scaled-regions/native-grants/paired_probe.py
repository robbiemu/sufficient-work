#!/usr/bin/env python3
"""Reprice a published paired cap format against the earned adaptive checkpoints."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
import adaptive as oracle


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('repo','raw','cfg','issued','out'):
        parser.add_argument(name,type=Path)
    parser.add_argument('--widths',nargs='+',type=int,default=[128])
    args=parser.parse_args()
    package=oracle.setup(args.repo,True)
    iv=oracle.iv
    sys.path.insert(0,str(package/'regional-hull/hull'))
    import paired_hull as h
    h.configure(args.repo,args.cfg)
    ext=tuple(name for name in h.ph.CAL if name.startswith('ruler-'))
    archive=args.raw/'pg19-65536/layer_17.npz'
    cfg=json.loads(args.cfg.read_bytes())
    fn=(np.float32(1.)/np.float32(cfg['rope_theta'])**(np.arange(0,128,2,dtype='f4')/128)).astype('f8')
    cal=[]
    for src in (16384,32768,65536):
        with np.load(args.raw/f'ruler-{src}/layer_17.npz', allow_pickle=False) as d:
            cal.append((oracle.decode(d['q'][:,:4]),d['query_positions']))
    phases=(65536-448,65536-65)
    templates=[np.concatenate([oracle.rotate(q,(phase-p0)[:,None,None],fn) for q,p0 in cal]).mean(0)/math.sqrt(128) for phase in phases]
    books=h.learn(args.raw,phases,ext)
    rows=[]
    with np.load(archive,allow_pickle=False) as f:
        k=f['k'][:,0].copy()
        q=oracle.decode(f['q'][:,:4])
    for ref in json.loads(args.issued.read_bytes())['results']:
        off=ref['offset']
        if ref['arm']!='rank:1024:16' or ref['grid']!='mass' or not ref['issued']:
            continue
        m,n=ref['pool'],ref['visible']
        phase=int(off>191)
        anchor=templates[phase]
        qq=q[off]
        chosen=books[phase]
        key=oracle.decode(k[:m])
        scores=anchor @ key.T
        z=np.exp(scores-scores.max(1,keepdims=True))
        rank=np.sort(np.argsort(-(z/z.sum(1,keepdims=True)).max(0),kind='stable')[:1024])
        assert oracle.sha(rank.astype('<u4'))==ref['core_ids_sha256']
        retained, rank_B = np.r_[rank,np.arange(m,n)],oracle.align(rank.size*4)
        all_paid=np.unique(np.r_[retained,ref['origin_rows']])
        omit=~np.isin(np.arange(m),rank,assume_unique=True)
        new_key=~np.isin(np.arange(m),all_paid,assume_unique=True)
        origin,_=oracle.base_shift(qq,k,m,n)
        raw=oracle.exact_dots(qq,key)
        _,weight_hi=oracle.enclose_weights(raw,origin)
        oracle_past_origin=np.ldexp(origin.astype(float),-266)
        dlo=iv.down(oracle_past_origin)
        scale_lo, scale_hi=iv._inverse_sqrt_bounds(128)
        origin_lo=iv.down(dlo*np.where(dlo<0,scale_hi,scale_lo))
        u=oracle.p.ref.ClockForest(oracle.p.ref.dyadic_roots(m),ref['seed']).complete(m)
        tau=np.asarray(ref['physical_budget']['earned_tau'])
        coef=h.coeffs(qq,chosen)
        for w in args.widths:
            for trim in (False,True):
                ii=np.arange(m).reshape(-1,w)
                region_live=omit.reshape(-1,w).any(1)
                rr=ii[region_live].copy()
                if trim:
                    # Pad a conditioned region with one duplicate remaining row.
                    # The hull of distinct complement rows is unchanged. The stored
                    # center differs from the case in which its mean ignores repeats.
                    missing=~omit[rr]
                    rr=np.where(missing,rr[np.arange(len(rr)),np.argmin(missing,axis=1)][:,None],rr)
                data,_=h.make_records(k[rr.reshape(-1)],w,[chosen])
                rec=np.frombuffer(data[0],dtype=h.REGION)
                score_hi=h.bound(rec,qq,coef)
                sh=iv.up(score_hi-origin_lo[:,None])
                cap=iv.exp_bounds(sh,sh)[1]
                wg=np.zeros((4,m//w))
                wg[:,region_live]=cap
                upper=np.repeat(wg,w,axis=1)
                assert np.all(weight_hi[:,omit]<=upper[:,omit])
                p=np.max(upper/tau[:,None],axis=0)
                proposed=(u<=p)&new_key
                packed_B=len(data[0])+len(chosen)+128
                k_B=oracle.ROW*(len(all_paid)+int(proposed.sum()))+rank_B+packed_B
                v_B=ref['V_B']
                exact=np.zeros_like(wg)
                exact[:,region_live]=np.where(omit,weight_hi,0).reshape(4,-1,w).max(2)[:,region_live]
                slack=(np.log(cap)-np.log(exact[:,region_live])).reshape(-1)
                row=dict(offset=off,width=w,trim=trim,hit_checkpoints=ref['stops'],proposals=int(proposed.sum()),
                         K_B=k_B,V_B=v_B,packed_and_bank_B=packed_B,rank_B=rank_B,
                         split_K_margin_B=ref['baseline_split_K_B']-k_B,
                         split_joint_margin_B=ref['baseline_split_K_B']+ref['baseline_split_V_B']-k_B-v_B,
                         cap_logit_slack_quantiles=np.quantile(slack,[0,.1,.5,.9,1]).tolist(),
                         public_rank_and_paid_caps_need_sealed_source_K_B=m*256,
                         native_phase_bank_B=len(chosen))
                rows.append(row)
                print(row,flush=True)
                args.out.write_text(json.dumps(rows,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
