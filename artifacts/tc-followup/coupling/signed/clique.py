"""One-budget construction on a clique and a star with exact rational means."""
from collections import defaultdict
from fractions import Fraction as F
from math import floor


def rational(value):
    if type(value) not in (F,int):
        raise ValueError("exact integer or fraction required")
    return F(value)


def constants(p,q):
    p=tuple(map(rational,p))
    q=rational(q)
    n=len(p)
    if n<2 or any(not 0<=v<=1 for v in (*p,q)):
        raise ValueError("at least two leaves and means in [0,1] required")
    s=sum(p)
    r=sum(v*v for v in p)
    lo=sum((max(F(0),v+q-1) for v in p),F(0))
    c1=(n-1)*s-(n-2)*r-s*s
    c2=s+n*q-r-2*q*s-n*q*q
    return p,q,s,lo,c1,c2


def pairs(x):
    k=floor(x)
    return k*x-F(k*(k+1),2)


def h(s,q,v):
    return (q*pairs(v/q) if q else 0)+((1-q)*pairs((s-v)/(1-q)) if q<1 else 0)


def value(p,q,b):
    """Return (second,first,v) or None if infeasible. v is the star overlap."""
    p,q,s,lo,c1,c2=constants(p,q)
    v=min(q*s,(rational(b)-c2)/2)
    if v<lo:
        return None
    return c2+2*v,c1+2*h(s,q,v),v


def knots(p,q):
    """Candidate budgets for the lower boundary, including any flat tail."""
    p,q,s,lo,_,c2=constants(p,q)
    pool={lo,q*s}
    for i in range(len(p)+1):
        pool.update((q*i,s-(1-q)*i))
    return sorted(c2+2*v for v in pool if lo<=v<=q*s)


def intervals(means):
    boundaries={F(0),F(1)}
    prefix=[F(0)]
    for x in means:
        prefix.append(prefix[-1]+x)
        boundaries.add((-prefix[-1])%1)
    cuts=sorted(boundaries)
    for left,right in zip(cuts,cuts[1:]):
        r=(left+right)/2
        c=[floor(x+r) for x in prefix]
        yield tuple(b-a for a,b in zip(c,c[1:])),right-left


def law(p,q,b):
    """Exact finite law with the star center last. Return None if infeasible."""
    p,q,s,lo,_,_=constants(p,q)
    answer=value(p,q,b)
    if answer is None:
        return None
    y,x,v=answer
    left=v-lo
    z=[]
    for a in p:
        low=max(F(0),a+q-1)
        extra=min(min(a,q)-low,left)
        z.append(low+extra)
        left-=extra
    assert not left
    out=defaultdict(F)
    for star,mass,nums in [(1,q,z),(0,1-q,[a-c for a,c in zip(p,z,strict=True)])]:
        if mass:
            for word,t in intervals([a/mass for a in nums]):
                out[word+(star,)]+=mass*t
    return y,x,dict(out)
