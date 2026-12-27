"""Exact bounds and a small finite model for wide-gap.md. Requires only Python 3.11."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

from three_check import left_inverse, states


def geometry():
    sets = states()
    assert left_inverse(sets)==F(1923,16)<121
    # Check scaled bounds after multiplying D,E by R^2 and the transverse ratio by 1/B.
    # Since R>=1 the 2*eps^2*R^2 term is largest at 1, as is E/B.
    b,k,m,eps = (F(1,2**j) for j in (42,54,57,80))
    d = 2*eps**2+(121*b)**2+16*k*k
    e = 24*(2*eps+d)
    a = F(24,1000)
    assert 0<d<1 and e<m/300 and 96*k+e<a*b
    assert (1-a*a)/(1+a*a)>F(998,1000) and m/k+a<F(15,100)
    assert m*m+e*e<k*k
    print("uniform bounds",e/m,"of small desired length,", (96*k+e)/b,"of large")


def limits():
    # cos(theta) >= 1-theta^2/2. For L=1 use exactly cos(theta)^2=1/2.
    assert F(708,10000)**2>F(2,20**2)
    for L in (1,2,4,8,16,32,64,128,256):
        theta = F(22,7)/(2*L+2)
        c = 1-theta*theta/2
        lower = F(1,20)/(1-F(1,(126*L+1)**2))
        upper = F(1,20)/c
        if L==1:
            upper = F(708,10000)
        if L==128:
            assert upper<F(50004,10**6)
        assert F(1,20)<lower<upper
        print("L",L,"R",63*L+1,"approval bounds",lower,upper)


def square():
    # Field Q(sqrt(2)) with weights [1,sqrt(2),1]. Here c = sqrt(2)/2.
    def add(x,y):
        return x[0]+y[0],x[1]+y[1]
    def times_c(x):
        return x[1],x[0]/2
    def weight(zz):
        m = zz.count(0)
        a = F(1<<int(m//2))
        return (F(0),a) if m%2 else (a,F(0))
    for n in range(2,6):
        zero = F(0),F(0)
        r = [1]*(n-1)+[n]
        H = sum(r)
        cells = defaultdict(lambda:zero)
        for prefix in product((-1,0,1),repeat=n-1):
            w = weight(prefix)
            for s in (-1,0,1):
                v = prefix+(s-sum(prefix),)
                assert abs(v[-1])<=n
                approval = sum(F(r[i]*r[j]-v[i]*v[j],H*H)
                               for i,j in product(range(n),repeat=2))
                assert approval==1-F(s*s,H*H)
                for i in range(n):
                    key = i,v[:i]+v[i+1:]
                    target = w if i==n-1 else times_c(w)
                    entry = tuple(-u for u in target) if s==0 else tuple(u/2 for u in w)
                    cells[key] = add(cells[key],entry)
        assert all(a>=0 and b>=0 for a,b in cells.values())
        print("small rows",n,"positive or zero bad excess on",len(cells),"fibers")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    geometry()
    limits()
    square()
