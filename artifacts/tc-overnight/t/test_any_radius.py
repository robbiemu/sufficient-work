"""Compare licensed radii to independent rankings at each tie and interval."""
from fractions import Fraction as F
from itertools import combinations
from random import Random

from any_radius import COMPLETE,EMPTY,covers,limit,threshold


def oracle(h,f,cap):
    points = {F(0),F(1)}
    for m in (h,f):
        for i,j in combinations(h,2):
            x,y = m[i]
            a,b = m[j]
            if y!=b and 0<=F(a-x,y-b)<=1:
                points.add(F(a-x,y-b))
    times = sorted(points)
    for i,t in enumerate(times):
        candidates = [(t,False)]
        if t<1:
            candidates.append(((t+times[i+1])/2,True))
        for z,inc in candidates:
            orders = []
            for m in (h,f):
                ids = sorted(m,key=lambda v:(-m[v][0]-m[v][1]*z,v))
                orders.append({k:j for j,k in enumerate(ids)})
            a,b = orders
            bad = sum((a[i]-a[j])*(b[i]-b[j])<0 for i,j in combinations(h,2))
            if bad>cap:
                return (t,inc)
    return COMPLETE


def main():
    assert threshold(32)==48 and threshold(56)==183 and threshold(60)==258
    # Two disjoint score bands with simultaneous crossings. At the tie
    # both pairs disagree, while on either side only one pair disagrees.
    f = {0:(9,0),1:(10,0),2:(-1,0),3:(0,0)}
    h = {0:(9,2),1:(10,0),2:(1,-2),3:(0,0)}
    result = limit(h,f,1)
    assert result[0]==(F(1,2),False) and result[1]==(F(1,2),2)
    assert limit(f,h,0)[0]==EMPTY
    assert not covers(EMPTY,F(0)) and covers((F(0),True),F(0))
    rng = Random(6160)
    total = 0
    kinds = set()
    for n in range(2,10):
        for _ in range(30):
            h,f = ({j:(rng.randrange(-8,9),rng.randrange(-8,9)) for j in range(n)} for _ in range(2))
            for c in sorted({0,n-1,n*(n-1)//2,rng.randrange(n*(n-1)//2+1)}):
                end,ex,_ = limit(h,f,c)
                assert end==oracle(h,f,c)
                if ex is not None:
                    assert not covers(end,ex[0])
                kinds.add((end[0] in (0,1),end[1]))
                total += 1
    assert len(kinds)==4
    print("independent sweeps",total,"endpoint types",len(kinds))
    print("isolated disagreement at 1/2 excluded")


if __name__=="__main__":
    main()
