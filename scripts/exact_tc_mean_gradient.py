#!/usr/bin/env python3
"""Fraction-only support audit for cold alignment on the mean validation gradient."""
from fractions import Fraction as F
import json
import random


def dot(a, b):
    return sum(x*y for x, y in zip(a,b))


def intervals(probs, labels, h, y, observed):
    """h includes 1/Q. observed maps pivot class to positive unnormalized mass."""
    q, c = len(h), len(probs[0])
    tail = sorted(set(range(c))-set(observed))
    assert tail and set(labels)<=set(observed) and all(sum(p)==1 for p in probs)
    u = [[p[i]-(i==label) for i in range(c)] for p,label in zip(probs,labels)]
    pivot = [sum(row[i]*m for i,m in observed.items())/sum(observed.values()) for row in u]
    shift = sum(hj*row[y] for hj,row in zip(h,u))
    known = dot(h,pivot)
    def box(ids, with_pivot=False):
        low = high = F(0)
        for j, hj in enumerate(h):
            values = [hj*u[j][i] for i in ids]
            if with_pivot:
                values.append(hj*pivot[j])
            low += min(values)
            high += max(values)
        return low,high
    def merged(bounds):
        return min([known]+[lo for lo,_ in bounds]), max([known]+[hi for _,hi in bounds])
    groups = {}
    for i in tail:
        peak = max(range(q),key=lambda j:u[j][i])
        groups.setdefault(peak,[]).append(i)
    values = [sum(hj*row[i] for hj,row in zip(h,u)) for i in tail]
    result = [box(tail,True),merged([box(tail)]),merged([box(ids) for ids in groups.values()]),
              merged([(z,z) for z in values])]
    return [(lo-shift,hi-shift) for lo,hi in result], u


def actual(u,h,y,masses):
    total = sum(masses)
    return sum(hj*(dot(row,masses)/total-row[y]) for hj,row in zip(h,u))


def main():
    probs=[[F(i,32) for i in row] for row in ((18,4,4,2,3,1),(2,9,7,2,6,6))]
    labels=[0,1]
    h=[F(1),F(-1)]
    y=3
    observed={0:F(3),1:F(1)}
    intervals_w,u=intervals(probs,labels,h,y,observed)
    assert intervals_w == [(F(-33,64),F(33,128)),(F(-3,16),F(1,16)),
                           (F(-3,16),F(0)),(F(-21,128),F(0))]
    for idx,tau in enumerate([F(1,8),F(1,32),F(-11,64)]):
        lo,hi=intervals_w[idx]
        nxt_lo,nxt_hi=intervals_w[idx+1]
        assert lo < tau < hi and (nxt_lo>tau or nxt_hi<tau)
    # A sequence of legal finite logits approaches both sharp endpoints:
    # the observed pivot face at the lower end and class 3 at the upper end.
    for factor in (10,100,1000):
        toward_pivot=actual(u,h,y,[F(3),F(1)]+[F(1,factor)]*4)
        toward_class=actual(u,h,y,[F(3),F(1),F(1),F(factor),F(1),F(1)])
        assert 0<toward_pivot-intervals_w[-1][0]<F(1,factor)
        assert 0<intervals_w[-1][1]-toward_class<F(2,factor)
    print(json.dumps(dict(kind='witness',intervals=[[str(a),str(b)] for a,b in intervals_w],
                          adjacent_separating_cutoffs=['1/8','1/32','-11/64'])))
    rng=random.Random(23917)
    samples=0
    for case in range(1000):
        q=rng.randint(1,5)
        c=rng.randint(q+2,14)
        labels=[rng.randrange(c) for _ in range(q)]
        pivot=set(labels)
        while len(pivot)<min(c-1,q+1):
            pivot.add(rng.randrange(c))
        obs={i:F(rng.randint(1,30)) for i in pivot}
        probs=[]
        for _ in labels:
            row=[rng.randint(1,50) for _ in range(c)]
            probs.append([F(j,sum(row)) for j in row])
        h=[F(rng.randint(-6,6),q) for _ in labels]
        y=rng.randrange(c)
        bounds,u=intervals(probs,labels,h,y,obs)
        assert all(a<=c0<=d<=b for (a,b),(c0,d) in zip(bounds,bounds[1:]))
        if q==1:
            assert len(set(bounds))==1
        for trial in range(7):
            masses=[obs.get(i,F(rng.randint(1,100),rng.randint(1,100))) for i in range(c)]
            score=actual(u,h,y,masses)
            lo,hi=bounds[-1]
            assert lo<=score<=hi
            if lo<hi:
                assert lo<score<hi
            samples+=1
    print(json.dumps(dict(kind='random_fraction_oracle',bundles=1000,positive_completions=samples,
                          containment_failures=0,nesting_failures=0,seed=23917)))


if __name__=='__main__':
    main()
