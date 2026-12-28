"""Rational bounds for the three failed amplification steps. No large arrays."""
from fractions import Fraction as F
from math import isqrt

DEN = 1 << 96


def roots(z):
    x = F(z)
    i = isqrt(x.numerator*DEN**2//x.denominator)
    assert F(i, DEN)**2 <= x < F(i+1, DEN)**2
    return F(i, DEN), F(i+1, DEN)


def lo(z):
    return roots(z)[0]


def hi(z):
    return roots(z)[1]


def lower(p, q):
    assert p <= q
    return (lo(p) + lo(1-q) - 1)/2


def upper(p):
    return (hi(p) + hi(1-p) - 1)/2


def run():
    m = 10**7
    s = [16**j for j in range(4, -1, -1)]
    x = [F(1, 2*t) for t in s]
    assert sum(a*a for a in x)<1
    paid = m*hi(5)/2 + 5*hi(sum(t*t for t in s))
    claimed = F(m,4)*(1+4*F(15,16)) - sum(F(1,8*t) for t in s)
    assert claimed > 11874999 and paid < 11520000
    print('Rank five. Lower integral and upper entrywise bound to integer floors',
          int(claimed), int(paid))
    assert 4*(lo(1+1/hi(2))-1)>4-2*lo(2)
    print('Two flags on the triangular matrix exceed its price')
    old = hi(2)*(1+upper(F(1,2))+36*upper(F(1,72)))
    p,q=(1+1/hi(5))/2, (1+1/lo(5))/2
    top=lower(p,q)+36*lower((1-q)/36,(1-p)/36)
    bottom=36*lower(F(1,36),F(1,36))
    gain=lo(5)+top+(lo(5)-1)*bottom/2-old
    assert gain>F(11,10)
    print('Increase after one unit column exceeds 1.10')


if __name__=='__main__':
    assert __debug__
    run()
