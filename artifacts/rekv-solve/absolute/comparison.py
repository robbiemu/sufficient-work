"""Pair compact-layout results by group and retain exact forecast comparisons."""
from pathlib import Path
import argparse
import json
import numpy as np

def describe(x):
    x=np.asarray(x)
    return [round(float(a),5) for a in (x.mean(),np.median(x),np.quantile(x,.95,method='inverted_cdf'),x.max())]

def summarize(rows,check):
    groups={}
    for r in rows:
        workload=r['id'][0].split('-')[0]
        key=r['variant'],r['precision'],r['distortion']
        cond=workload,8 if r['n']<10000 else 32
        for select in [(*key,*cond),(*key,'joint',0)]:
            groups.setdefault(select,[]).append(r)
    for key,S in groups.items():
        den=np.array([r['plain'] for r in S])
        mode=lambda s:[r['methods'][s] for r in S]
        weighted=mode('weighted')
        bills={m:np.array([x['bytes'] for x in mode(m)]) for m in S[0]['methods']}
        wb=bills['weighted']
        ratio=lambda y:100.*np.asarray(y)/den
        pp=lambda y:round(float(np.mean(ratio(y))),6)
        static=np.stack([bills[m] for m in bills if m not in ('weighted','adaptive')]).min(axis=0)
        same=lambda m,k:sum(x[k]==y[k] for x,y in zip(weighted,mode(m)))
        paired={m:dict(savings=pp(x-wb),wins=int((wb<x).sum()),losses=int((wb>x).sum()),
                       same_choices=same(m,'mask'),same_path=same(m,'trajectory_sha256'))
                for m,x in bills.items() if m!='weighted'}
        extra=np.array([s['pages']//2 if y['rankings']==2 else 0 for s,y in zip(S,weighted)])
        per_page_spare=(np.sum((bills['fixed']-wb)/den)/np.sum(extra/den)) if extra.any() else None
        spill=np.array([m['spill_each_batch'] for m in weighted])
        ans=dict(group=key,groups=len(S),methods={m:describe(ratio(x)) for m,x in bills.items()},
                 weighted_pairs=paired,weighted_beat_fixed_envelope=int((wb<static).sum()),
                 weighted_below_plain=int((wb<den).sum()),
                 weighted_bound=max(max(x['bounds']) for x in weighted),
                 weighted_error=max(max(x['actual']) for x in weighted),
                 all_bound=max(max(z['bounds']) for s in S for z in s['methods'].values()),
                 retries=sum(z['candidates']-1 for s in S for z in s['methods'].values()),
                 weighted_spill=describe(ratio(wb+spill)),
                 weighted_extra_page=per_page_spare,nominal_gain_ratio=np.median([s['gain_ratio'] for s in S]),
                 weighted_state=describe([x['state'] for x in weighted]),
                 storage_vs_raw=describe([100*(s['sidecar']+s['packed'])/s['bf16'] for s in S]),
                 weighted_vs_raw=describe([100*y['bytes']/s['bf16'] for s,y in zip(S,weighted)]),
                 weighted_vs_matched=describe([100*y['bytes']/s['packed'] for s,y in zip(S,weighted)]))
        if check and key[:3]==('a35',12,'radius'):
            from plane2 import charges
            assert all(check[tuple(s['id'])]==2 for s in S)
            ans['exact_plane2']={}
            for m in bills:
                comp=np.array([charges(s,2)[m] for s in S])
                ans['exact_plane2'][m]=describe(ratio(comp))
            ans['reload_radius']=describe(ratio([charges(s,'radius')['weighted'] for s in S]))
        print(json.dumps(ans,allow_nan=False))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('rows',type=Path)
    p.add_argument('--plane2',type=Path)
    args=p.parse_args()
    with args.rows.open() as f:
        rows=list(map(json.loads,f))
    check=None
    if args.plane2:
        with args.plane2.open() as f:
            check={tuple(r['id']):r['bytes_per_page'] for r in map(json.loads,f)}
    summarize(rows,check)
