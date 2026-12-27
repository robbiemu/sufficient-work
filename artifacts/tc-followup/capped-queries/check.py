"""Prove two rational margins for each code size. No floating decision."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

T=F(1,4)
S=10**36


def root(x,up):
    return F(isqrt(x.numerator*S*S//x.denominator)+int(up),S)


def trig(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def loss(x,y,up):
    assert 0<=x<y<=1
    c=root(1-T*T,up)
    gamma=root(F(1,10),up)
    cx,sx=trig(x)
    cy,sy=trig(y)
    h=T*(1-cx*cy-sx*sy)
    s=sy*cx-sx*cy
    assert s>0
    f=h+(min(c,(gamma-T*sy)/cy) if cy else c)*s
    g=(-h+min(c,(gamma+T*sy)/cy)*s if cy>=T else cx-T)
    j=T*(1-cy/cx) if cx>=T else h+c*s
    return max(f,g,j)


def points():
    z=json.loads(Path(__file__).with_name('knots.json').read_bytes())
    for k,a in z['knots'].items():
        cuts=[F(t,z['denominator']) for t in a]
        m=int(k)
        assert cuts[0]==0 and cuts[-1]==1 and len(cuts)==m+1
        assert all(x<y for x,y in zip(cuts,cuts[1:]))
        yield m,cuts


def show(m,cuts):
    test=cuts[:-1]+[1-F(1,10**24)]
    # Pigeonhole lower bound on m+1 actual finite-length candidate rays.
    low=min(loss(a,b,False) for a,b in zip(test,test[1:]))
    high=max(loss(a,b,True) for a,b in zip(cuts,cuts[1:]))
    assert 0<low<=high and high-low<F(1,10**11)
    # Independent lower check on every pair of distinct test points.
    assert all(loss(a,b,False)>=low for i,a in enumerate(test) for b in test[i+1:])
    unit=10**12
    l,h=int(low*unit),-((-high*unit)//1)
    assert l<=low*unit and h>=high*unit
    def as_text(k):
        return '%d.%012d'%divmod(k,unit)
    print(m,as_text(l),as_text(h))


if __name__=='__main__':
    assert __debug__
    print('cells, lower by separated grid, upper by displayed cuts')
    for m,cuts in points():
        show(m,cuts)
