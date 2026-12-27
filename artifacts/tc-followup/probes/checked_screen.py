"""Use this entry point for centered update decisions.

screen.py is retained at its measured revision for the old replays. Its
low-level visible triple must already be rational. We convert before any
arithmetic, including direct exact/support calls, and validate the domain.
"""
from fractions import Fraction as Q
from operator import index
import screen as archived
from diagnostic import _fraction

if not __debug__:
    raise RuntimeError("These certificates require assertions")


def vector(values):
    return tuple(_fraction(x) for x in values)


def matrix(rows):
    return tuple(vector(row) for row in rows)


def coefficients(c,d):
    out = vector(c),vector(d)
    for row in out:
        if len(row)!=64 or row.count(Q(3,4))!=16 or row.count(Q(-1,4))!=48:
            raise ValueError("expected weights of two 16-of-64 centered sets")
    return out


def ids(items):
    seq = tuple(index(i) for i in items)
    if len(seq)!=16 or len(set(seq))!=16 or not 0<=min(seq)<=max(seq)<64:
        raise ValueError("expected 16 distinct candidate IDs in range")
    return seq


def moments(v,same):
    x,y,z = vector(v)
    if x<0 or y<0 or x*y<z*z or (same and not x==y==z):
        raise ValueError("inconsistent projected moments")
    return x,y,z


class Gram(archived.Gram):
    def __init__(self,dots,norms,gram,tolerance=0):
        d,n,g,e = matrix(dots),vector(norms),matrix(gram),_fraction(tolerance)
        if (len(n)!=64 or len(d)!=64 or len(g)!=4 or any(len(a)!=4 for a in d+g)
                or g!=tuple(zip(*g)) or e<0):
            raise ValueError("malformed 64 by 4 observations")
        super().__init__(d,n,g,e)

    def exact(self,c,d,visible=archived.ZERO):
        c,d = coefficients(c,d)
        return super().exact(c,d,moments(visible,c==d))

    def support(self,c,d,lam,visible=archived.ZERO):
        c,d = coefficients(c,d)
        lam = _fraction(lam)
        if not self.ok or not self.e or not Q(1,2)<lam<2:
            raise ValueError("requires consistent observations, positive tolerance and admissible trial")
        return super().support(c,d,lam,moments(visible,c==d))

    def decide(self,first,second,visible=archived.ZERO):
        first,second = ids(first),ids(second)
        return super().decide(first,second,moments(visible,set(first)==set(second)))
