"""Exhaust closed cells independently and test truncation at the requested t."""
from fractions import Fraction as F
from itertools import product, combinations
from math import inf, nan
from random import Random

from query_sweep import count, columns, positive, sweep, maximum, check_max, lines, trits, merge_trits


def brute(a,b,limits):
    # Find intersections without pair events. Sort the actual lists at each
    # point and at a single interior point between any two such points.
    grid = {F(0),*limits}
    for system in a,b:
        for (x,y),(z,w) in combinations(system.values(),2):
            if w!=y:
                r=F(x-z,w-y)
                if 0<=r<=max(limits):
                    grid.add(r)
    seq=sorted(grid)
    grid.update((x+y)/2 for x,y in zip(seq,seq[1:]))
    result = {}
    for t in sorted(grid):
        orders = []
        for tab in (a,b):
            orders.append(sorted(tab,key=lambda i:(-(tab[i][0]+tab[i][1]*t),i)))
        first,second=orders
        bad=sum(second.index(i)>second.index(j) for i,j in combinations(first,2))
        result[t]=bad
    return {x:max(bad for t,bad in result.items() if t<=x) for x in limits}


def run():
    limits=(F(0),F(1,4),F(1))
    keys=[(-1,2),(1,-2),(0,1),(0,0),(1,-1)]
    ids=(8,1,17)
    small=0
    for vals in product(keys,repeat=6):
        a,b=dict(zip(ids,vals[:3],strict=True)),dict(zip(ids,vals[3:],strict=True))
        got,_=sweep(a,b,limits)
        assert {t:v[0] for t,v in got.items()}==brute(a,b,limits)
        assert all(count(a,b,y)==n for n,y in got.values())
        small+=1
    print(small,"closed segment comparisons with three limits")
    # Both discordances occur together only at the isolated tie.
    a={0:(9,2),1:(10,0),2:(1,-2),3:(0,0)}
    b={0:(9,0),1:(10,0),2:(-1,0),3:(0,0)}
    z,_=sweep(a,b)
    assert z[F(1)]==(2,F(1,2)) and z[F(1,4)][0]==1
    assert sweep(a,b,[F(1,2)])[0][F(1,2)]==(2,F(1,2))
    rng=Random(2026122404)
    for _ in range(22):
        a,b=({i:tuple(rng.randrange(-5,6) for _ in range(4)) for i in range(8)}
             for _ in range(2))
        result,_=maximum(a,b,limits)
        check_max(a,b,result)
        direct=[brute(lines(a,j),lines(b,j),limits) for j in range(4)]
        for t in limits:
            assert max(r[t] for r in direct)==result[t][0]
            tri=merge_trits([trits(lines(a,j).values(),t) for j in range(4)])
            for i in a:
                m=sum(a[i])
                extrema=[m]+[m+(4*x-m)*t for x in a[i]]
                assert tri[i]==(1 if min(extrema)>0 else 0 if max(extrema)<=0 else -1)
    print("isolated tie and 22 four-path comparisons")
    v=[-1,1,1,1]
    g=[[x*y for x in v] for y in v]
    assert positive(g,0,F(1,4)) and not positive(g,0,F(1,3))
    assert not positive(g,0,F(1)) and all(positive(g,j,F(1)) for j in range(1,4))
    w=[1,-1,1,-1]
    assert not positive([[x*y for x in w] for y in w],0,F(0))
    tab={12:(nan,-1.,.5,0.,1.)}
    assert columns(tab,{12:4.},[12])=={12:(-2,1,0,2)}
    for value in (-1.,0.,nan,inf):
        try:
            columns(tab,{12:value},[12])
        except ValueError:
            pass
        else:
            raise AssertionError("invalid norm accepted")
    assert trits([(-1,1),(0,1),(1,-1),(0,0),(1,0)],F(1))==(0,-1,-1,0,1)
    print("query norm interior, endpoint and candidate boundaries passed")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    run()
