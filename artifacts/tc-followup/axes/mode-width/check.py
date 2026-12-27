"""Uniform controls as a type crosses the activation threshold."""
from fractions import Fraction as F
from itertools import product
from math import ceil, prod


def law(L,p):
    mu = L*p
    v = mu*(1-p)
    z = [int(mu/2),int(mu)-1,ceil(mu)+1,ceil(3*mu/2)]
    assert 0 < min(z) < max(z) <= L and len(set(z))==4
    pr = {}
    for t in z:
        other = [j for j in z if j!=t]
        x = [j-mu for j in other]
        pr[t] = (v*(1-2*p)-v*sum(x)-prod(x))/prod(t-j for j in other)
    assert min(pr.values())>0
    for i in range(4):
        assert sum(w*prod(t-j for j in range(i)) for t,w in pr.items()) == (
            p**i*prod(L-j for j in range(i)))
    assert sum(w*abs(t-mu) for t,w in pr.items())<5
    return pr


def cross(s):
    # One group, weight and first input centers 1/2, second input K/s
    # times one of three nearby factors. L=s^2. K is a count threshold.
    L = s*s
    K = 512
    big = law(L,F(1,2*s))
    assert min(big)**2>0 and max(big)**2<L
    for u in (F(1,3),F(999,1000),F(1),F(1001,1000),F(7,4)):
        p = F(1,2*s)
        v = u*K/L
        mean = L*p*v
        assert 0<mean<1 and v*s<1
        if v*L<K:
            # Large pair is still rounded to 0 or 1. Conditional on the count
            # of weight hits the second pair has the indicated binomial law.
            t2 = sum(w*(n*v*(1-v)+(n*v)**2) for n,w in big.items())
            assert t2-mean==mean**2*(1-F(1,L))
            assert 0<t2-mean<F(K,s)
        else:
            other = law(L,v)
            t2 = 0
            for a,b,c in product(big,big,other):
                r = F(a*b*c,L*L)
                assert 0<r<F(1,2) and a+b+c<L and min(a,b,c)>=2
                for x,y in ((a,b),(a,c),(b,c)):
                    assert 0 < (F(x*y,L)-r)/(1-r)<1
                # Triple contributes 1, otherwise an adjacent indicator.
                t2 += big[a]*big[b]*other[c]*(r+F(a*c,L)-r)
            assert t2==mean
    print("slots",L,"five small/large switches checked")


def budgets():
    # Polygon with absolute first price and second excess in rational units.
    # Charge the common allowance on both coordinates at once.
    def value(b):
        assert b>=0
        return max(F(3)-3*b,F(2)-b,F(1))
    e = F(1,64)
    for j in range(1025):
        b = F(j,512)
        if b<e:
            q,y = 0,value(0)+e
        else:
            q,y = b,value(b-e)+e
        assert q<=b and value(b)<=y<=value(b)+4*e
    print("hard ceilings",j+1,"including the floor and both switches")
    # Unit vectors meeting at pi/4. The chord at half budget costs under
    # .21 and the cost at pi/8 exceeds .30.
    assert F(142,100)**2>2 and 2*F(69,100)**2<1 and F(13,10)**2==F(169,100)
    print("deterministic and mixed midpoints separated")


if __name__=="__main__":
    assert __debug__
    for s in (4096,8192,2**20,2**30):
        cross(s)
    budgets()
