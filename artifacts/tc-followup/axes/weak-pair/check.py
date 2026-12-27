"""Rational checks for the two incidences, support leak and explicit width."""
from itertools import combinations
from fractions import Fraction as F
from math import comb, isqrt


def transpose(a):
    return list(zip(*a))


def multiply(a,b):
    cols = transpose(b)
    return [[sum(x*y for x,y in zip(u,v)) for v in cols] for u in a]


def incidence(n,edges):
    return [[(i==a)-(i==b) for i in range(n)] for a,b in edges]


def laplace(n):
    return [[n*(i==j)-1 for i in range(n)] for j in range(n)]


def check():
    strong = list(combinations(range(10),2))
    weak = [(i,(i+t)%5) for i in range(5) for t in (1,2)]
    dt = incidence(10,strong)
    e = incidence(5,weak)
    assert multiply(transpose(dt),dt)==laplace(10)
    assert multiply(transpose(e),e)==laplace(5)
    assert all(sum(r)==0 for r in transpose(e))
    assert sum(abs(z) for v in e for z in v)==20
    de = multiply(dt,e)
    assert multiply(transpose(dt),de)==[[10*x for x in v] for v in e]
    bound = max(sum(map(abs,v)) for v in transpose(de))
    assert bound <= 36
    # Each extreme centered absolute profile places 1/2 at two coordinates.
    losses = [4-sum(abs(e[i][j]) for i in a for j in b)
              for a in strong for b in combinations(range(5),2)]
    assert min(losses)==1
    print("basis identity, D^t E maximum column sum", bound)
    print("support pairs, minima of 4 times leakage",len(losses),min(losses))
    # Four- and five-vertex overlaps used to join local inclusions.
    # Regression: the earlier 35 per edge missed some five-sets.
    copies = comb(8,3)
    assert copies == 56
    assert all(sum(set(e0)<=set(s) for s in combinations(range(10),5))==copies for e0 in strong)
    assert comb(10,5)*20==copies*90
    assert 20*F(14,3)**2 > (20+F(1,64))**2
    # 9(1-h)/(1+h) <= .81^2 at h >= sqrt(3)/2.
    t = F(81,100)**2
    assert (9-t)**2 < (9+t)**2*F(3,4)
    assert F(181,19)<10 and 2*F(4,3)**2<4
    lam = F(1,2**15)
    assert 6*lam <= F(1,4096)
    assert copies*64 < 4096 and 24*copies<4096 and 45*(12*copies*lam)**2<10
    a,b,delta = F(1,2),F(1,1024),F(1,2**80)
    assert delta < min(F(1,4096),b*lam/16)
    assert a-35*b-1120*delta>0 and 250*2*7**2 < 160**2
    assert a*a+10*b*b+5*delta**2 < 1
    assert 5*delta**2 < min(a*a-10*b*b,F(1,64**2))
    m = 120/b
    assert 33*bound/(10*b) <= m
    floor = 2/(9*m*m*delta)
    k = isqrt(int(floor))
    while k*(k-1)<floor:
        k += 1
    assert (k-1)*(k-2)<floor<=k*(k-1) and k>4_000_000
    print("delta",delta, "M",m,"lambda",lam)
    print("minimum integer allowed by the bound", k, "minimum bits",300*k)
    p = 45*a+90*b+20*delta-(45*a*a+90*b*b+20*delta**2)
    n2 = sum(F(j,64)*(1-F(j,64)) for j in range(1,46))
    print("P",p,"N2",n2)


if __name__=="__main__":
    assert __debug__
    check()
