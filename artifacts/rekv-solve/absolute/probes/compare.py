"""Pair byte and stop receipts with exact LP floor calculations."""
import argparse
from pathlib import Path
import json
import numpy as np

A='actual/16/4/1'
H='high/16/4/1'
F='full/32/4/all'
K='same/32/32/all'
X='feedback/16/4/1'

def rows(path):
    with path.open() as f:return list(map(json.loads,f))

def q(a,t):
    return float(np.quantile(a,t,method='inverted_cdf'))

def stats(a):
    return dict(mean=float(np.mean(a)),p50=q(a,.50),p95=q(a,.95),max=q(a,1))

def summary(R):
    dense=np.asarray([r['dense'] for r in R])
    pick=lambda name,key:np.asarray([r['plans'][name][key] for r in R])
    plans=[A,H,F,K,X,'same/16/4/1','prior/16/4/1']
    B={k:pick(k,'B') for k in plans}
    static=[n for n in R[0]['plans'] if not n.startswith(('actual','feedback'))]
    for k in ('fixed','drift-center25'):
        B[k]=np.asarray([r['ref'][k] for r in R])
    B['static_min']=np.min([pick(n,'B') for n in static]+[B['fixed'],B['drift-center25']],axis=0)
    for size in (16,32):
        name=f'prior/{size}/4/1'
        rank=[r['plans'][name]['ledger']['probe_rank'] for r in R]
        assert all(k%157==0 for k in rank)
        B[f'sum{size}']=pick(name,'B')-np.asarray(rank)//157*128
    B['sum_min']=np.min([B[k] for k in ('static_min','sum16','sum32')],axis=0)
    matches=int(np.sum(pick(A,'full')==pick('prior/16/4/1','full')))
    if 'dual' in R[0]:
        for k in ('full','keys'):
            B[k+'_floor']=np.asarray([r['dual'][k]['floor'] for r in R])
            assert np.all(B[A if k=='keys' else F]>=B[k+'_floor'])
    out=dict(n=len(dense),dense=stats(dense),sum_steps_match=matches,m={})
    for k,x in B.items():
        entry=out['m'][k]=dict(B=stats(x),pct=stats(100*x/dense))
        if k in plans:
            for mode in ('reread','spill'):
                entry[mode]=stats(100*pick(k,mode)/dense)
            for count in ('k','v','full','steps'):
                entry[count]=stats(pick(k,count))
    for k in ('mask','keymask','full'):
        out[k+'_match']=int(np.sum(pick(A,k)==pick(H,k)))
    out['full_diff']=dict(wins=int(np.sum(pick(A,'full')<pick(H,'full'))),
                          losses=int(np.sum(pick(A,'full')>pick(H,'full'))))
    def paired(label,a,b):
        diff=B[b]-B[a]
        out[label]=dict(pp=float(np.mean(100*diff/dense)),B=float(np.mean(diff)),
            wins=int((diff>0).sum()),losses=int((diff<0).sum()),ties=int((diff==0).sum()))
    for k in B:
        if k!=A:paired('vs_'+k,A,k)
    if 'dual' in R[0]:
        paired('floor_delta','keys_floor','full_floor')
        out['max_dual_gap']=max(r['dual'][n]['gap'] for r in R for n in ('keys','full'))
        for name in ('pred','high'):
            out[name+'_rel_error']=np.median([r['dual'][name] for r in R],axis=0).tolist()
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument('panel',type=Path)
    p.add_argument('--dual',type=Path)
    p.add_argument('--original',type=Path)
    a=p.parse_args()
    R=rows(a.panel)
    assert len(R) in (96,128) and len(R)==len({tuple(x['id']) for x in R})
    assert all(len(r['plans'])==12 for r in R)
    if a.original:
        X=rows(a.original)
        assert len(R)==len(X)
        for r,orig in zip(R,X):
            assert (r['id'],r['manifest'],r['layer'])==(orig['id'],orig['manifest'],orig['layer'])
            m=orig.get('midpoint',orig)
            assert r['dense']==m['plain_kv']
            assert all(m['methods'][k]['kv_bytes']==v for k,v in r['ref'].items())
    if a.dual:
        D=rows(a.dual)
        assert len(D)==len(R)
        for r,d in zip(R,D):
            assert all(r[k]==d[k] for k in ('id','manifest','layer','dense'))
            r['dual']=d
            assert all(e['B']>=d['keys']['floor'] for e in r['plans'].values())
    vals=[e for r in R for e in r['plans'].values()]
    out=dict(complete=len(vals),audits=sum(r['audit'] for r in R),
             retries=sum(e['candidates']-1 for e in vals),
             max_bound=max(e['max_bound'] for e in vals),
             max_actual=max(e['max_actual'] for e in vals),groups={})
    for w in ('all','pg19','ruler'):
        for l in ('all',*sorted(set(r['id'][1] for r in R))):
            S=[r for r in R if (w=='all' or r['id'][0].startswith(w))
               and (l=='all' or r['id'][1]==l)]
            out['groups'][f'{w}/{l}']=summary(S)
    print(json.dumps(out,allow_nan=False,separators=(',',':')))

if __name__=='__main__':main()
