"""Exact small tests of the sharp criterion and its polynomial checker."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from random import Random

from trace_alignment import assure, nonnegative, times


def polynomial():
    assert nonnegative(()) and nonnegative((0,0,0)) and not nonnegative((-1,))
    assert nonnegative((1,0,-2,0,1)) and not nonnegative((-1,0,1))
    assert nonnegative((4,0,-4,0,1)) and not nonnegative((4-F(1,10**30),0,-4,0,1))
    count=0
    for n in range(5):
        for roots in combinations_with_replacement(range(-4,5),n):
            p = (1,)
            for r in roots:
                p = times(p,(-r,1))
            for up in [False,True]:
                f = p if up else tuple(-x for x in p)
                for mult in ((1,),(2,-1,1)):
                    good = up and all(roots.count(i)%2==0 for i in set(roots))
                    assert nonnegative(times(f,mult)) == good
                    count += 1
    print("known multiplicity sign tests",count)


def angles():
    assert assure(8,4,2,2,2,4,(F(4,9),1000))
    assert not assure(8,4,2,2,2,4,(F(1,2),0))
    assert assure(8,4,2,2,2,4,(F(1,2),0),F(7,9))
    assert not assure(8,4,2,1,1,4,(0,0))
    assert not assure(8,4,2,2,2,4,(4,4),overlaps=(2,0))
    assert assure(8,4,2,2,2,4,(4-F(1,10**10),4),overlaps=(2,0))
    print("disjoint 4/5 and 7/9 thresholds, zero projection and exact collapse passed")
    n=0
    for m in range(2,9):
        for k in range(1,m+1):
            lo=max(0,2*k-m)
            for l in range(lo,k+1):
                u,w=F(m-k,m*k),F(l*m-k*k,m*k*k)
                for T in (F(0),F(1,9),F(1,2),F(1),F(4),F(17)):
                    for c in (F(1,10),F(4,5),F(99,100)):
                        exact = (T*u<1 and 1-T*u>=c*(1-T*w))
                        ans = assure(2*m,m,k,k,k,4,(T,0),c,(l,0))
                        assert ans == exact
                        n+=1
    print("one-block optimum comparisons",n)


def sample(scale):
    rng=Random(2385)
    def dot(x,y):
        return sum(i*j for i,j in zip(x,y))
    def avg(lst):
        return [F(sum(p),len(lst)) for p in zip(*lst)]
    def sub(x,y):
        return [i-j for i,j in zip(x,y)]
    def sq(v):
        return dot(v,v)
    pairs=certified=0
    for trial in range(45):
        N,m,k=8,3+trial%3,2+trial%2
        items=[(rng.randrange(-1,2)+scale*(trial%10)*int(i<m),rng.randrange(-2,3),rng.randrange(-1,2)) for i in range(N)]
        g=(items[:m],items[m:])
        means=list(map(avg,g))
        L2=sq(sub(*means))
        trace=[sum(sq(sub(x,u)) for x in group) for u,group in zip(means,g)]
        ksets=list(combinations(range(N),k))
        center=avg(items)
        for _ in range(40):
            S,Fset=rng.choices(ksets,k=2)
            x,y=[sub(avg([items[i] for i in z]),center) for z in (S,Fset)]
            s,t=[sum(i<m for i in z) for z in (S,Fset)]
            cross=set(S)&set(Fset)
            l=sum(i<m for i in cross)
            both=(l,len(cross)-l)
            for c in (F(1,4),F(4,5)):
                all_pass=assure(N,m,k,s,t,L2,trace,c)
                given=assure(N,m,k,s,t,L2,trace,c,both)
                assert not all_pass or given
                if given:
                    certified+=1
                    assert sq(x)>0 and sq(y)>0 and dot(x,y)>0
                    assert dot(x,y)**2 >= c*c*sq(x)*sq(y)
                pairs+=1
    print("shift scale",scale,"actual rational gradient comparisons",pairs,"certified with overlaps",certified)
    return certified


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    polynomial()
    angles()
    initial = sample(1)
    separated = sample(8)
    assert separated>100 and separated>initial>0
