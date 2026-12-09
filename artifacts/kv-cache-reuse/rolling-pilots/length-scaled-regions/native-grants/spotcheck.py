#!/usr/bin/env python3
"""Second calculation of issued masks/bytes and the separate ordinary-mass criterion."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

import adaptive as a


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for x in ('repo','raw','cfg','input','out'):
        ap.add_argument(x,type=Path)
    ap.add_argument('--also',type=Path,nargs='*',default=[])
    opts=ap.parse_args()
    a.setup(opts.repo, True)
    iv=a.iv
    rows=[r for p in (opts.input,*opts.also) for r in json.loads(p.read_bytes())['results']
          if r['arm']=='rank:1024:16' and r['grid']=='mass-one' and r['issued']]
    sources=[]
    for name in ('ruler-16384','ruler-32768','ruler-65536'):
        with np.load(opts.raw/name/'layer_17.npz',allow_pickle=False) as d:
            sources.append((a.decode(d['q'][:,:4]),d['query_positions']))
    cfg=json.loads(opts.cfg.read_bytes())
    frequency=(np.float32(1.)/np.float32(cfg['rope_theta'])**(np.arange(0,128,2,dtype='f4')/128)).astype('f8')
    output=[]
    for l in sorted({r['nominal'] for r in rows}):
        with np.load(opts.raw/f'pg19-{l}'/'layer_17.npz',allow_pickle=False) as d:
            full_k,full_v,q=a.decode(d['k'][:,0]),a.decode(d['v'][:,0]),a.decode(d['q'][:,:4])
        for r in [r for r in rows if r['nominal']==l]:
            off,m,n=r['offset'],r['pool'],r['visible']
            key,val=full_k[:n],full_v[:n]
            phase=l-(448 if off<=191 else 65)
            query=q[off]
            rank_query=np.concatenate([a.rotate(t,(phase-p)[:,None,None],frequency) for t,p in sources]).mean(0)/math.sqrt(128)
            rank_logits=rank_query @ key[:m].T
            rank_mass=np.exp(rank_logits-rank_logits.max(1,keepdims=True))
            rank=np.sort(np.argsort(-(rank_mass/rank_mass.sum(1,keepdims=True)).max(0),kind='stable')[:1024])
            assert a.sha(rank.astype('<u4'))==r['core_ids_sha256']
            retained=np.r_[rank,np.arange(m,n)]
            known=np.unique(np.r_[retained,r['origin_rows']])
            kscore=(query @ key.T)/math.sqrt(128)
            pivot=kscore[np.arange(len(query)),r['origin_rows']]
            weights=np.exp(kscore-pivot[:,None])
            tau=np.asarray(r['physical_budget']['earned_tau'])
            marks=a.p.ref.ClockForest(a.p.ref.dyadic_roots(m),r['seed']).complete(m)
            outside_mask=~np.isin(np.arange(m),rank,assume_unique=True)
            threshold=weights[:,:m]/tau[:,None]
            hits=(threshold>=marks[None,:]) & outside_mask
            heavy=weights[:,:m]>=tau[:,None]
            caps=np.where(outside_mask, threshold, 0.).reshape(4,-1,16).max(2)
            candidate=(np.repeat(caps.max(0),16)>=marks)&outside_mask
            originals=np.unique(np.r_[known,np.flatnonzero(candidate)])
            true_V=np.unique(np.r_[retained,np.flatnonzero(hits.any(0))])
            assert len(originals)==r['paid_K_rows'] and len(true_V)==r['paid_V_rows']
            assert int(candidate.sum())==r['prefix_proposals']
            assert hits.sum(1).tolist()==r['full_hit_count']
            assert len(originals)*256+r['cap_B']+r['rank_B']+r['descriptor_B']==r['K_B']
            assert len(true_V)*256==r['V_B']
            true_w=np.where(np.isin(np.arange(n),retained),weights,0.)
            true_w[:,:m]=np.where(hits,np.maximum(weights[:,:m],tau[:,None]),true_w[:,:m])
            nums=true_w @ val
            words=(nums/true_w.sum(1)[:,None]).astype('<f4')
            assert a.sha(words)==r['output_sha256']
            # Verify original ordinary cap from the same directed granted maxima and paid exact rows.
            exact=a.exact_dots(query,key)
            origin_dots=exact[np.arange(len(query)),r['origin_rows']]
            _,whi=a.enclose_weights(exact[:,:m], origin_dots)
            rho=np.where(outside_mask,whi,0.).reshape(4,-1,16).max(2)
            unopened=~np.isin(np.arange(m),originals)
            count=unopened.reshape(-1,16).sum(1)
            ceil_total=iv.positive_sum_bounds(iv.up(rho*count))[1]
            wlo,_=a.enclose_weights(exact[:, originals], origin_dots)
            d_lower=iv.positive_sum_bounds(wlo)[0]
            ordinary=iv.up(ceil_total/iv.down(ceil_total+d_lower))
            actual=weights[:,:m][:,unopened].sum(1)/weights.sum(1)
            assert (actual<=ordinary).all()
            # Hold tau, query, marks and output normalizer fixed. Change only deterministic eligibility.
            denom=weights.sum(1)
            value2=np.einsum('ij,ij->i',val,val)
            scale=denom*np.sqrt(weights@value2/denom)
            vari={}
            for name,ids in {'rank1024':retained,'matched_recent1024':np.arange(m-1024,n),'sink':np.r_[0,np.arange(m,n)]}.items():
                light=np.ones(n,bool)
                light[ids]=False
                sigma=[]
                for h in range(4):
                    live=(weights[h]<tau[h]) & light
                    wht=weights[h,~live]
                    c=(wht @ val[~live])/wht.sum()
                    d2=np.einsum('ij,ij->i',val[live]-c,val[live]-c)
                    s=np.sqrt((weights[h,live]*(tau[h]-weights[h,live]))@d2)/scale[h]
                    sigma.append(float(s))
                vari[name]=sigma
            out=dict(nominal=l,offset=off,proposal_count=int(candidate.sum()),K=r['K_B'],V=r['V_B'],
                     certified=max(x['rms_upper'] for x in r['attempts'][0]['checks']),actual=max(r['actual_RMS']),
                     oracle_ordinary_cap=ordinary.tolist(),actual_unopened_ordinary=actual.tolist(),
                     fixed_threshold_exact_centered_HT_sd_over_RMS=vari,
                     rank_vs_recent_sigma_ratio=(np.asarray(vari['rank1024'])/np.asarray(vari['matched_recent1024'])).tolist())
            output.append(out)
            print(l,off,out['K'],out['V'],'cert/actual',out['certified'],out['actual'],'ord',out['oracle_ordinary_cap'],
                  'variance SD ratio',out['rank_vs_recent_sigma_ratio'],flush=True)
    opts.out.write_text(json.dumps(output,indent=2,sort_keys=True)+'\n')


if __name__ == '__main__':
    main()
