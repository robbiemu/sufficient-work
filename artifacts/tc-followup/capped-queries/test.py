"""Strict quarter decisions with a single nonuniform symbol at the selected depth."""
from pathlib import Path
import sys
import json
from math import isqrt
from collections import Counter
from check import points,trig

X=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(X/'cutoff'))
from bank import sweep,banks,choices,dots,IDS
from encoder import Q
from rule import ceil_ratio
from angles import roof


def table(m):
    z=next(xs for k,xs in points() if k==m)
    a=[]
    for f in z:
        c,s=trig(f)
        a.append((c.numerator**2,c.denominator**2,
                  int(c*Q),-((-c*Q)//1),int(s*Q),-((-s*Q)//1)))
    return a


def encode(d,total,grid):
    # At an internal boundary the larger cell index wins.
    assert 0<d<=total
    return max(j for j,(a,b,*_) in enumerate(grid) if total*a>=d*b)


def peak(a,d,v,grid,j):
    """Enclose the supremum by a lower and an upper integer tick."""
    def ends(row):
        _,_,cl,ch,sl,sh=row
        p0,p1=-ceil_ratio(-a*Q,d),ceil_ratio(a*Q,d)
        lo=p0*(cl if p0>=0 else ch)+isqrt(v*Q*Q)*sl
        hi=p1*(ch if p1>=0 else cl)+roof(v*Q*Q)*sh
        return lo//(Q*Q),-(-hi//(Q*Q))
    def rising(row):
        c,b=row[:2]
        return v*d*c-a*a*(b-c)
    if a<=0 or rising(grid[j+1])>=0:
        return ends(grid[j+1])
    if rising(grid[j])<=0:
        return ends(grid[j])
    return isqrt((v*d+a*a)//d),roof((v*d+a*a+d-1)//d)


def answer(a,d,v,q,j,grid):
    h,H=peak(a,d,v,grid,j)
    l,L=peak(-a,d,v,grid,j)
    def yes(x):
        return x>0 and 16*x*x>q
    if yes(-L):
        return True
    if not yes(H):
        return False
    assert (l>=0 or 16*l*l<q) and yes(h)
    return None


def run():
    previous={(z['group'],z['task']):z for z in sweep.load(X/'cutoff/masks.json.gz')['banks']
              if z['name']=='suffix'}
    grid=table(8)
    groups={}
    for group,task,name,layers,parts,g in banks():
        if name!='suffix':
            continue
        words=[[encode(p[i][i],g[i][i],grid) for i in IDS] for p in parts]
        assert all(all(i>=j for i,j in zip(a,b)) for a,b in zip(words,words[1:]))
        for z,(subset,depth,q,v) in enumerate(choices(name,parts,g)):
            assert depth is not None and 10*v<=q
            part=parts[depth]
            trial=[answer(a,part[i][i],v,q,words[depth][i],grid)
                   for i,a in enumerate(dots(part,subset))]
            old=previous[group,task]['rows'][z]
            assert old['d']==depth
            truth=old['truth'][0]
            assert all(x is None or x==bool(truth>>i&1) for i,x in enumerate(trial))
            mask=sum(1<<i for i,x in enumerate(trial) if x is None)
            for bit in (0,3):
                former=old['amb'][bit][0]
                if bit==0:
                    assert not mask&~former
                    continue
                for view in (['all']+(['first'] if z==0 else ['mean'] if z==14 else [])):
                    p=groups.setdefault((group,view),Counter())
                    p.update(call=1,positive=truth.bit_count(),prior=former.bit_count(),
                         now=mask.bit_count(),released=(truth&~mask).bit_count(),
                         gained=(former&~mask).bit_count(),lost=(mask&~former).bit_count(),
                         prior_blocks=64*depth+former.bit_count()*layers,
                         now_blocks=64*depth+mask.bit_count()*layers,
                         resume=64*depth+mask.bit_count()*(layers-depth),
                         direct=64*layers,better=mask.bit_count()<former.bit_count(),
                         worse=mask.bit_count()>former.bit_count())
    return groups


if __name__=='__main__':
    assert __debug__
    stats=run()
    cols='call positive prior now released gained lost prior_blocks now_blocks resume direct better worse'
    print('group view',cols)
    for view in ('first','mean','all'):
        total=Counter()
        for g in ('primary','extra','paired','total'):
            if g=='total':
                p=total
            else:
                p=stats[g,view]
                total+=p
            print(g,view,*(p[k] for k in cols.split()))
