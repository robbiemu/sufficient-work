"""Exact moment, capacity and rare-event checks. No large slot arrays."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, ceil, prod


def counts(L, mu, q):
    assert isinstance(mu, F) and 0 < mu < L
    lo, hi = (mu//2,ceil(3*mu/2)) if mu>=q else (0,ceil(2*mu+1))
    assert 0 <= lo < hi <= L
    near = int(mu)
    u = mu-near
    target = mu*(1-mu/L)
    minimum = u*(1-u)
    maximum = (mu-lo)*(hi-mu)
    assert minimum <= target <= maximum and minimum < maximum
    t = (target-minimum)/(maximum-minimum)
    result = defaultdict(F)
    for i,p in ((lo,t*(hi-mu)/(hi-lo)),(hi,t*(mu-lo)/(hi-lo)),
                (near,(1-t)*(1-u)),(near+1,(1-t)*u)):
        if p:
            result[i] += p
    assert sum(result.values())==1 and min(result.values())>0
    assert sum(n*w for n,w in result.items())==mu
    assert sum(n*(n-1)*w for n,w in result.items())==mu*mu*(L-1)/L
    assert 1-result.get(0,0) >= mu/(1+mu)
    return result


def miniature():
    # Original pair (1/2,1/2) times [(1/256,-1/256); (1/2,1/2)] in columns.
    # Apply the count argument directly at a smaller width, checking every cap.
    L = 256
    p = [F(1,32), F(1,4096), F(1,32)]*2
    laws = [counts(L,L*a,8) for a in p]
    for law in laws:
        assert sum(law.values())==1
    occ = 1-laws[1][0]
    req = F(1,512)
    double, single = req/(occ*occ), req/occ
    assert double+2*single < 1
    assert all(sum(max(law) for law in laws[i:i+3])<=L for i in (0,3))
    # Check the count-conditioned event distribution. Non-rare type counts
    # are independent, with minimum four, more than all possible incident pairs.
    assert all(min(laws[k])==4 for k in (0,2,3,5))
    pair = defaultdict(F)
    mass = first = second = both = 0
    for a,b in product(laws[1],laws[4]):
        base = laws[1][a]*laws[4][b]
        rare = {(0,3): double if a and b else 0,
                (1,): single if a else 0, (4,): single if b else 0}
        rare[()] = 1-sum(rare.values())
        for choice,rw in rare.items():
            for regular,pw in ((0,F(1,4)),(3,F(1,4)),(None,F(1,2))):
                prob = base*rw*pw
                if not prob:
                    continue
                hits = [(j,j+1) for j in choice]
                if regular is not None:
                    hits.append((regular,regular+2))
                uses = [sum(j in h for h in hits) for j in range(6)]
                assert all(z<=n for z,n in zip(uses,[4,a,4,4,b,4]))
                for h in hits:
                    pair[h] += prob
                z = int((0,1) in hits)-int((3,4) in hits)
                u = int((0,2) in hits)+int((3,5) in hits)
                assert z==0 and u in (0,1)
                mass += prob
                first += prob*z*z
                second += prob*u*u
                both += prob*((0,1) in hits and (3,4) in hits)
    assert (mass,first,second,both)==(1,0,F(1,2),req)
    # Distinct positions in one group, equal positions, cross-group pairs.
    # Same-type distinct positions already follow from the factorial checks.
    for i,j in combinations(range(6),2):
        nn = L**2*p[i]*p[j]
        if i//3==j//3:
            assert pair[i,j]/L == p[i]*p[j] == (nn-pair[i,j])/(L*(L-1))
        else:
            assert nn/L**2 == p[i]*p[j]
    assert occ**2*req < req
    print("toy width",2*L,"bits",2*L*2*3,"rare availability",occ)
    print("conditional matched, single, max list",double,single,double+2*single)
    print("wrong uncorrected match",occ**2*req,"needed",both)
    print("losses",first,second-F(1,4),"physical pairs",(6*L)*(6*L-1)//2)


def sizes(d,r,sigma):
    ia = 4*d*r*r
    q = 8*d
    B = q*ia
    H = 4*d**4
    C = 4*H*(1+B)
    T = ceil(4*H*d*(1+B)**2*C*C*ia/sigma)
    L = max(C*C,isqrt(T-1)+1)
    assert L**2 >= T and (L-1 < C*C or (L-1)**2 < T)
    assert C>=q*d*ia and d*(2*L//C+2)<=L
    assert (1+B)*C*4*H<=L and (1+B)**2*4*H<=L
    for mu in (F(q),F(q)+F(1,4), F(C), F(L,C), F(1,L), F(3,2), F(B)):
        law = counts(L,mu,q)
        if mu>=q:
            assert min(law)>=d+1+d*mu/C
    print("d,r,sigma",d,r,sigma,"copies",L)


if __name__ == "__main__":
    assert __debug__
    miniature()
    for d,r in ((3,1),(4,2),(35,14),(150,54)):
        for sigma in (F(1,2),F(1,2**80)):
            sizes(d,r,sigma)
