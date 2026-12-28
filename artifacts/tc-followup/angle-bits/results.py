"""Probe counts against the supplied records. No timings inferred."""
from collections import Counter
from pathlib import Path
import json
from replay_words import WIDTHS, CHECKS

GROUPS = [('primary','suffix'),('extra','suffix'),('paired','suffix'),('paired','all')]


def end(x):
    return next((c for c in CHECKS if c>=x),64)


def work(requests,width,t):
    out=Counter()
    for r in requests:
        z=r['trials'][str(width)]['costs']
        j=z[t]
        d,l=r['depth'],r['layers']
        if d is None:
            d=l
        out.update(n=64,yes=j<64,save=64-j,grid=64-end(j),early=j==0,half=j<=32,
                   prior=j<z['decode'],beat=j<z['pair'],
                   blocks=64*l,projected=64*d,full=j*l,skip=j*d)
    out['resume']=out['full']+out['projected']-out['skip']
    out['repeat']=out['full']+out['projected']
    return out


def reuse(requests,width,t):
    cache={}
    paid=0
    for r in requests:
        z=r['trials'][str(width)]
        path=z['direct' if t in ('hard','soft') else 'pair' if t=='pair' else 'path']
        j=z['costs'][t]
        active=cache.setdefault(r['task'],set())
        if j==64:
            # Direct completion buys every row.
            active.update(range(64))
        else:
            assert len(path)>=j
            active.update(path[:j])
        paid+=j
    return paid, sum(len(s) for s in cache.values()),len(cache)*64


def report(rows):
    assert len(rows)==272
    for g,name in GROUPS:
        group=[r for r in rows if (r['group'],r['name'])==(g,name)]
        for tag in ('single','average'):
            sub=[r for r in group if r['tag']==tag]
            print(g,name,tag,len(sub),'rank',sum(r['discord']<=504 for r in sub),
                'direction',sum(r['passed'] for r in sub))
            print('bits. releases/savings for rank, hits, exact, decode, upper, pair, direction, both')
            print('then direction. zero <=32 before decode before pair saved on reporting grid')
            for w in WIDTHS:
                stats=[work(sub,w,t) for t in ('rank','hits','exact','decode','soft','pair','tight','both')]
                line=['%d/%d'%(a['yes'],a['save']) for a in stats]
                print(w,*line,'|',*(stats[-2][k] for k in ('early','half','prior','beat','grid')))
            print('3 bits. blocks direct projected full repeat resume')
            for t in ('tight','both','pair'):
                c=work(sub,3,t)
                print(t,*(c[k] for k in ('blocks','projected','full','repeat','resume')))
        print('3 bits. both queries paid, unique rows with full reuse after setup, full setup')
        for t in ('tight','both','pair'):
            print(t,*reuse(group,3,t))
        for t in ('tight','both','pair'):
            violations=sum(r['trials'][str(a)]['costs'][t]<r['trials'][str(b)]['costs'][t]
                   for r in group for a,b in zip(WIDTHS,WIDTHS[1:]))
            print('increases with added information',t,violations)


if __name__=='__main__':
    assert __debug__
    report(json.loads(Path(__file__).with_name('outcomes.json').read_bytes()))
