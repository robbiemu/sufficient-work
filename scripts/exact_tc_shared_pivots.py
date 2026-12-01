#!/usr/bin/env python3
"""Exact pooled-visibility witness and rational audits of three shared-mass intervals."""
from fractions import Fraction as F
from itertools import product
import json
from random import Random


def coefs(v, label):
    return [F(a,sum(v))-int(i==label) for i,a in enumerate(v)]


def interval(u, mass, ids, cap, floor):
    # floor <= probability on seen classes <= cap.
    bar = sum(u[i]*mass[i] for i in ids)/sum(mass[i] for i in ids)
    tail = [a for i,a in enumerate(u) if i not in ids]
    return (min(t*bar+(1-t)*min(tail) for t in (floor,cap)),
            max(t*bar+(1-t)*max(tail) for t in (floor,cap)))


def score_interval(bounds, h, cy):
    x,y=(h*(t-cy) for t in bounds)
    return min(x,y),max(x,y)


def run():
    # Realizable with x=e0, v_j=e0+e_{j+1}, three feature dimensions and no bias.
    # Set W[:,0]=log(mass), W[:,j+1]=log(validation_mass[j])-log(mass).
    mass=[1,4,4,1,2,4]
    val=[[8,4,2,1,1,8],[1,2,1,1,8,7]]
    vlabels=[0,3]
    y=4
    U=[coefs(v,l) for v,l in zip(val,vlabels)]
    own=[{l,max(range(len(u)),key=u.__getitem__)} for l,u in zip(vlabels,U)]
    pool=set.union(*own)
    taus=[F(1,48),-F(1,12)]
    witness=[]
    for u,ids,tau in zip(U,own,taus):
        local=score_interval(interval(u,mass,ids,F(1),F(0)),1,u[y])
        full=score_interval(interval(u,mass,pool,F(1),F(0)),1,u[y])
        score=sum(a*b for a,b in zip(mass,u))/sum(mass)-u[y]
        assert local[0]<tau<local[1] and full[0]<=score<=full[1]
        assert tau<full[0] or full[1]<tau
        witness.append(dict(direction=list(map(str,u)),own_pivots=sorted(ids),
                            local=list(map(str,local)),full=list(map(str,full)),
                            score=str(score),cutoff=str(tau),accept=score>tau))
    assert [w['accept'] for w in witness]==[True,False]
    print(json.dumps(dict(kind='witness',candidate_masses=mass,validation_masses=val,
                          validation_labels=vlabels,candidate_label=y,pool=sorted(pool),queries=witness)))
    rng=Random(57)
    counts={k:0 for k in ('cases','ties','cold','jensen','warm','strict_pool_gain',
                          'jensen_exact_geomean','common_bundle_fallback_rows_removed')}
    for _ in range(240):
        c,q=9,3
        vl=rng.sample(range(c),q)
        us=[coefs([rng.randrange(1,10) for _ in range(c)],label) for label in vl]
        local=[{label,max(range(c),key=u.__getitem__)} for label,u in zip(vl,us)]
        pool=set.union(*local)
        logs=[rng.randrange(-3,4) for _ in range(c)]
        masses=[F(2)**l for l in logs]
        rest=set(range(c))-pool
        seen=sum(masses[i] for i in pool)
        denom=sum(masses)
        t=sum(masses[i] for i in rest)
        # Check AM-GM exactly. When the mean exponent is nonintegral, round it down
        # to get a rational, valid but potentially looser Jensen mass lower bound.
        logsum=sum(logs[i] for i in rest)
        assert t**len(rest) >= len(rest)**len(rest)*F(2)**logsum
        jensen_mass=len(rest)*F(2)**(logsum//len(rest))
        assert jensen_mass<=t
        if logsum%len(rest)==0:
            counts['jensen_exact_geomean']+=1
        cap=seen/(seen+jensen_mass)
        warm=seen/denom
        for y,h in product((0,4,8),(-2,0,3)):
            per=[]
            for u,p in zip(us,local):
                bounds={k:score_interval(interval(u,masses,rows,hi,lo),h,u[y])
                        for k,rows,hi,lo in [('local',p,F(1),F(0)),('cold',pool,F(1),F(0)),
                                              ('jensen',pool,cap,F(0)),('warm',pool,warm,warm)]}
                target=h*(sum(a*b for a,b in zip(masses,u))/denom-u[y])
                a,b=bounds['local']
                for key in ('cold','jensen','warm'):
                    lo,hi=bounds[key]
                    assert a<=lo<=target<=hi<=b
                    a,b=lo,hi
                per.append((bounds,target))
                for tau in (F(0),F(1,20),-F(1,20),target):
                    counts['cases']+=1
                    counts['ties']+=target==tau
                    for key in ('cold','jensen','warm'):
                        a,b=bounds[key]
                        if a>tau or b<=tau:
                            counts[key]+=1
                            assert (a>tau)==(target>tau)
                    counts['strict_pool_gain']+=(bounds['local'][0]<tau<bounds['local'][1] and
                                                 (bounds['cold'][0]>tau or bounds['cold'][1]<tau))
            for tau in (F(0),F(1,20),-F(1,20)):
                def pending(key):
                    return any(b[key][0]<=tau<b[key][1] for b,target in per)
                counts['common_bundle_fallback_rows_removed']+=pending('local') and not pending('cold')
    print(json.dumps(dict(kind='audit',seed=57,**counts,disagreements=0)))
if __name__=='__main__':
    run()
