"""Pair frozen selectors by prompt, layer, KV group and query position."""
import argparse
import json
from pathlib import Path

import numpy as np
from frozen import CHOICES, STATIC, METHODS, MANIFEST, lines

def cohort(row):
    return row['id'][0].split('-')[0]

def comparison(a, b, dense):
    return dict(mean_saved_pp=float(np.mean((b-a)*100/dense)),
                mean_saved_bytes=float(np.mean(b-a)),
                wins=int((a<b).sum()),ties=int((a==b).sum()),losses=int((a>b).sum()))

def quantile(x,p):
    return float(np.quantile(x,p,method='inverted_cdf'))

def profile(x):
    return dict(mean=float(x.mean()),p50=quantile(x,.5),p95=quantile(x,.95),max=float(x.max()))

def pick(row,kind,name,byte_key):
    model=row[kind]
    selectors=CHOICES[kind]
    if name=='workload_static':
        name=selectors[cohort(row)]
    elif name=='cheapest_static':
        name=min(STATIC[kind],key=lambda k:model['methods'][k][byte_key])
    elif name in selectors:
        name=selectors[name]
    return model['methods'][name]

def group(rows):
    out=dict(n=len(rows),audits=sum(r['audit'] for r in rows))
    labels=('feedback','fixed','proxy','global_static','workload_static','cheapest_static','blind')
    for style,key,base in (('packed','kv_bytes','plain_kv'),('raw_v','bytes','plain')):
        dense=np.array([r['centered'][base] for r in rows])
        vals={}
        out[style]=table={'dense':profile(dense)}
        for kind in CHOICES:
            table[kind]=mout={}
            xs={}
            for label in labels:
                p=[pick(r,kind,label,key) for r in rows]
                b=xs[label]=np.array([q[key] for q in p])
                state=np.array([q['state']+(r[kind]['v_directory'] if style=='packed' else 0)
                                for r,q in zip(rows,p)])
                spill=np.array([q['spill_each_batch'] for q in p])
                hits=sum(q['batches']==r[kind]['floor']['checkpoint'] for q,r in zip(p,rows))
                mout[label]=dict(bytes=profile(b),pct_dense=profile(b*100/dense),
                    below_dense=int((b<dense).sum()),hits=hits,state=profile(state),
                    full_spill_p95=quantile((b+spill)*100/dense,.95),
                    candidates=max(q['candidates'] for q in p),
                    max_actual=max(max(q['actual']) for q in p),
                    max_bound=max(max(q['bounds']) for q in p))
            mout['paired']={k:comparison(xs['feedback'],xs[k],dense) for k in labels[1:]}
            pairs=[(pick(r,kind,'feedback',key),pick(r,kind,'global_static',key)) for r in rows]
            mout['global_stops']=dict(
                feedback_earlier=sum(a['batches']<b['batches'] for a,b in pairs),
                same_step=sum(a['batches']==b['batches'] for a,b in pairs),
                forecast_earlier=sum(a['batches']>b['batches'] for a,b in pairs),
                same_mask=sum(a['mask']==b['mask'] for a,b in pairs),
                same_trajectory=sum(a['trajectory']==b['trajectory'] for a,b in pairs))
            mout['guard']=comparison(xs['fixed'],xs['blind'],dense)
            mout['any_static_hits']=sum(any(r[kind]['methods'][k]['batches']==r[kind]['floor']['checkpoint'] for k in STATIC[kind]) for r in rows)
            vals[kind]=xs
        table['midpoint_vs_centered']={k:comparison(vals['midpoint'][k],vals['centered'][k],dense)
                                      for k in labels}
    return out

def summarize(rows):
    assert len(rows)==len({tuple(r['id']) for r in rows})==128
    assert sum(r['audit'] for r in rows)==8
    assert {cohort(r) for r in rows}=={'pg19','ruler'}
    assert {r['id'][1] for r in rows}=={0,27}
    assert {r['manifest'] for r in rows}=={MANIFEST}
    records=[m for r in rows for k in CHOICES for m in r[k]['methods'].values()]
    assert all(tuple(r[k]['methods'])==METHODS[k] for r in rows for k in CHOICES)
    assert all(len(m['actual'])==len(m['bounds'])==6 and
        all(0<=a<=b<.05 for a,b in zip(m['actual'],m['bounds'])) for m in records)
    out=dict(choices=CHOICES,completed=len(records),fallbacks=0,
             max_bound=max(max(m['bounds']) for m in records),
             max_actual=max(max(m['actual']) for m in records),
             retries=sum(m['candidates']-1 for m in records),groups={})
    for w in ('all','pg19','ruler'):
        for layer in ('all',0,27):
            selected=[r for r in rows if (w=='all' or cohort(r)==w)
                      and (layer=='all' or r['id'][1]==layer)]
            assert len(selected)==32*(1+(w=='all'))*(1+(layer=='all'))
            out['groups'][f'{w}/{layer}']=group(selected)
    return out

if __name__=='__main__':
    if not __debug__:raise RuntimeError('verification requires assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('receipts',type=Path)
    args=p.parse_args()
    print(json.dumps(summarize(list(lines(args.receipts))),separators=(',',':'),allow_nan=False))
