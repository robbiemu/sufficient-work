"""Worst Kendall error of two maps of affine keys on closed segments.

Each key is a + b*t with integer coefficients, sorted in decreasing order.
An original candidate ID breaks ties increasingly. All computations after
one binary64 normalization are exact.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import isfinite, sqrt


def columns(dots, norms, ids):
    """Access the four requested dot entries of just the given IDs."""
    scaled = {}
    for i in ids:
        n = norms[i]
        if not (n>0 and isfinite(n)):
            raise ValueError("invalid candidate squared norm")
        z = sqrt(n)
        row = [dots[i][j]/z for j in range(1,5)]
        if not all(map(isfinite,row)):
            raise ValueError("invalid candidate coefficient")
        scaled[i] = [x.as_integer_ratio() for x in row]
    if not scaled or len(scaled)!=len(ids):
        raise ValueError("need different candidate IDs")
    # Binary64 denominators are powers of two, hence linearly ordered by divisibility.
    den = max(q for vals in scaled.values() for _,q in vals)
    return {i:tuple(a*(den//q) for a,q in row) for i,row in scaled.items()}


def lines(tab,j):
    """Four times each score in the positive common scale of its mode."""
    assert 0<=j<4
    return {i:(sum(row), 4*row[j]-sum(row)) for i,row in tab.items()}


def positive(gram,j,t):
    """Return True iff the squared query norm is positive on the closed path."""
    assert 0<=j<4 and isinstance(t,F) and 0<=t<=1
    g = [[F(x) for x in row] for row in gram]
    assert len(g)==4 and all(len(row)==4 for row in g)
    # Sixteen times w^T G w for 4w = (1,1,1,1) + x * (4e_j - 1).
    z = [4*int(k==j)-1 for k in range(4)]
    a = sum(sum(row) for row in g)
    b = sum(g[i][k]*(z[i]+z[k]) for i in range(4) for k in range(4))
    c = sum(g[i][k]*z[i]*z[k] for i in range(4) for k in range(4))
    if min(a, a+b*t+c*t*t)<=0:
        return False
    return not (c>0 and 0 < -b < 2*c*t and 4*a*c<=b*b)


def ranking(tab,t):
    n,d=t.numerator,t.denominator
    return sorted(tab,key=lambda i:(-tab[i][0]*d-tab[i][1]*n,i))


def count(first,second,t):
    a = ranking(first,t)
    b = {i:j for j,i in enumerate(ranking(second,t))}
    assert set(a)==set(b)
    return sum(b[i]>b[j] for i,j in combinations(a,2))


def diff(first,i,j):
    x,y=first[i],first[j]
    return x[0]-y[0], x[1]-y[1]


def pair_events(h,f):
    """All possible changes left -> point -> right for an increasing ID pair."""
    a,b=h
    c,d=f
    roots = set()
    for v,w in (h,f):
        if w and min(v,v+w)<=0<=max(v,v+w):
            roots.add(F(-v,w))
    for t in roots:
        x = a*t.denominator+b*t.numerator
        y = c*t.denominator+d*t.numerator
        at = (x>=0)^(y>=0)
        left = (x>0 or (x==0 and b<=0))^(y>0 or (y==0 and d<=0))
        right = (x>0 or (x==0 and b>=0))^(y>0 or (y==0 and d>=0))
        yield t, at-left, right-at


def sweep(first,second,limits=(F(0),F(1,4),F(1))):
    """One scan suffices for nested prefixes. Return the first worst cells."""
    assert set(first)==set(second) and len(first)>1
    assert limits and all(isinstance(x,F) and 0<=x<=1 for x in limits)
    top = max(limits)
    events = defaultdict(lambda:[0,0])
    for x in {*limits,F(0)}:
        events[x]
    initial = roots = 0
    for i,j in combinations(sorted(first),2):
        h,f=diff(first,i,j),diff(second,i,j)
        initial += (h[0]>=0)^(f[0]>=0)
        for t,du,dv in pair_events(h,f):
            if t<=top:
                events[t][0]+=du
                events[t][1]+=dv
                roots+=1
    members = set(limits)
    count_at = worst = initial
    witness = F(0)
    result = {}
    previous = F(0)
    for t,(du,dv) in sorted(events.items()):
        if t:
            if count_at>worst:
                worst,witness=count_at,(previous+t)/2
            count_at += du
            if count_at>worst:
                worst,witness=count_at,t
        if t in members:
            result[t]=(worst,witness)
        count_at += dv
        previous=t
    assert set(result)==members
    return result, dict(roots=roots,coordinates=len(events))


def maximum(h,f,limits):
    """Return each path family's worst witness. No calls on undisclosed IDs."""
    sweeps=[]
    for j in range(4):
        sweeps.append(sweep(lines(h,j),lines(f,j),limits))
    ans = {}
    for t in limits:
        bad = max(v[0][t][0] for v in sweeps)
        j = next(j for j,v in enumerate(sweeps) if v[0][t][0]==bad)
        ans[t] = (bad,j,sweeps[j][0][t][1])
    return ans,[w for _,w in sweeps]


def check_max(h,f,worst):
    """Verify that direct ranking attains every reported value."""
    for limit,(bad,j,t) in worst.items():
        assert 0<=t<=limit and count(lines(h,j),lines(f,j),t)==bad


def trits(rows,limit):
    """Per-candidate decision. 1 means always, 0 never and -1 ambiguous."""
    assert 0<=limit<=1
    out=[]
    for a,b in rows:
        lo,hi = sorted((a*limit.denominator,a*limit.denominator+b*limit.numerator))
        out.append(1 if lo>0 else 0 if hi<=0 else -1)
    return tuple(out)


def merge_trits(tags):
    return tuple(a[0] if all(v==a[0] for v in a) else -1 for a in zip(*tags,strict=True))
