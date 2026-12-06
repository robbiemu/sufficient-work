"""Development-only aggregation and checks for incremental reads."""
import json,sys
import numpy as np

def rows(path):
    return list(map(json.loads,open(path)))

def report():
    S,R,C=map(rows,sys.argv[1:4])
    assert len(S)==len(R)==len(C)==12
    for s,r,c in zip(S,R,C):
        assert s['id']==r['id']==c['id']
        assert s['manifest']==r['manifest']==c['manifest']
        assert s['layer']==r['layer']==c['layer']
        assert all(m['dense']==c['dense'] for m in s['result'].values())
        assert all(m['prefix']>=100*(1-3072*c['P']/c['dense']) for m in s['result'].values())
        for layout,m in r['results'].items():
            assert m['dense']==c['dense'] and m['scan']==s['result'][layout]['scan']
            assert all(v['B']>=s['result'][layout]['lp']['B'] and
                       sum(v['ledger'].values())==v['B'] for v in m['plans'].values())
        r['base']=c;r['screen']=s
    cases=[m for r in R for t in r['results'].values() for m in t['plans'].values()]
    assert len(cases)==168
    groups={}
    out=dict(groups=groups,cases=len(cases),audits=sum(r['audit'] for r in R),
             max_actual=max(m['max_actual'] for m in cases),max_bound=max(m['max_bound'] for m in cases),
             max_candidates=max(m['candidates'] for m in cases))
    for w in ('all','pg19','ruler'):
        v=[r for r in R if w=='all' or r['id'][0].startswith(w)]
        cost=lambda fn:np.array([fn(e) for e in v])
        dense=cost(lambda r:r['base']['dense'])
        def summary(x):
            p=x*100/dense
            return dict(B=float(x.mean()),mean=float(p.mean()),
                median=float(np.quantile(p,.5,method='inverted_cdf')),
                p95=float(np.quantile(p,.95,method='inverted_cdf')))
        a=groups[w]={}
        a['absolute_floor']=summary(cost(lambda r:r['base']['dense']-3072*r['base']['P']))
        a['prior']=summary(cost(lambda r:r['base']['ref']['drift-center25']))
        a['partial']=summary(cost(lambda r:r['base']['plans']['actual/16/4/1']['B']))
        a['lp_envelope']=summary(cost(lambda r:min(t['lp']['B']for t in r['screen']['result'].values())))
        for layout in R[0]['results']:
            modes=list(R[0]['results'][layout]['plans'])
            plans=[r['results'][layout]['plans'] for r in v]
            b=a[layout]={}
            for m in modes:
                B=np.array([t[m]['B'] for t in plans])
                b[m]=dict(**summary(B),counts=np.mean([t[m]['counts']for t in plans],axis=0).tolist())
            best=min((b[m]['mean'],m)for m in modes if m!='observed')[1]
            b['best']=best
            e=np.array([min(t[m]['B'] for m in modes if m!='observed') for t in plans])
            b['static_envelope']=summary(e)
            b['matched_set']=sum(t['forecast']['status']==t['observed']['status'] for t in plans)
            b['matched_cost']=sum(t['forecast']['B']==t['observed']['B'] for t in plans)
            b['envelope_wins']=sum(int(t['observed']['B']<e[i])for i,t in enumerate(plans))
    return out

if __name__=='__main__':print(json.dumps(report(),indent=2))
