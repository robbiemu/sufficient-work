"""Strict cosine tests for archived dyadic summary arithmetic."""
from math import isqrt
from bank import X, IDS
from encoder import Q, encode, grid, upper
from rule import ceil_ratio, maximum

THRESHOLDS = (1,-1,0,2)   # quarter units
WIDTHS = (0,1,2,3,4,6,'exact')


def inner(a,d,vv,C,j):
    """Lower bound on the supremum, which need not be attained."""
    p = -ceil_ratio(-a*Q,d)
    b = isqrt(vv*Q*Q)
    def at(i):
        c = C[i][0 if p>=0 else 1]
        s = C[-1-i][0]
        return (p*c+b*s)//(Q*Q)
    if (a>0 and vv*d*C[j][0]**2>a*a*C[-1-j][1]**2
            and vv*d*C[j+1][1]**2<a*a*C[-2-j][0]**2):
        return isqrt((vv*d+a*a)//d)
    return max(at(j),at(j+1))


def extrema(a,d,vv,width,record):
    if width=='exact':
        r=record
        return (-ceil_ratio(-a-isqrt(vv*r),d+r),maximum(a,d,vv,'fixed',r))
    C=grid(width)
    return inner(a,d,vv,C,record),upper(a,d,vv,C,record)


def key(x):
    return 16*x*abs(x)


def decisions(a,d,vv,q,width,record):
    """Decoder gets only this row's projection, query and prescribed message."""
    u,U=extrema(a,d,vv,width,record)
    l,L=extrema(-a,d,vv,width,record)
    assert -L<=-l and u<=U
    lo,li,ui,hi = key(-L),key(-l),key(u),key(U)
    for t in THRESHOLDS:
        value=t*abs(t)*q
        if lo>value:
            yield 1
        elif hi<=value:
            yield -1
        else:
            # The resolution suffices to prove two attainable strict sides here.
            # If this assertion fails, retain the full fallback but do not
            # count it as proven necessary without an additional check.
            assert li<value<ui, (width,t,'numerical overlap')
            yield 0


def columns(parts,full):
    """Encoder pays for the full row. Symbols are nonincreasing with depth."""
    words={b:[] for b in WIDTHS}
    for part in parts:
        d=[part[i][i] for i in IDS]
        r=[full[i][i]-d[i] for i in IDS]
        assert min(d)>0 and min(r)>=0
        for b in WIDTHS:
            words[b].append(r if b=='exact' else [encode(x,y,b) for x,y in zip(d,r)])
    assert all(all(x>=y for x,y in zip(s,t)) for a in words.values() for s,t in zip(a,a[1:]))
    return words


def masks(part,a,q,vv,width,record):
    yes,amb=[0]*4,[0]*4
    for i in IDS:
        for k,v in enumerate(decisions(a[i],part[i][i],vv,q,width,record[i])):
            if v==0:
                amb[k]|=1<<i
            elif v==1:
                yes[k]|=1<<i
    return yes,amb
