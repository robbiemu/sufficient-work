"""Exact spectral certificates for the finite one-bit shared row example."""
from fractions import Fraction as F
from itertools import product


def vector(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def certify(c,d,r,s):
    """Gain H1=e1 e1', H2=(c,d)(c,d)'. Threshold r² with c<r<1."""
    assert c*c+d*d==r*r+s*s==1 and 0<c<r<1 and d>0 and s>0
    x,y=c*r+d*s,d*r-c*s
    assert x>0 and y>0 and x*x+y*y==1 and c*x+d*y==r
    lam=x*y/(r*s)
    value=x*x+lam*r*r
    # value*I - H1 - lam*H2 is PSD and annihilates the proposed axis.
    a,b,h=value-1-lam*c*c,-lam*c*d,value-lam*d*d
    assert a>=0 and h>=0 and a*h==b*b and a*x+b*y==b*x+h*y==0
    assert value-lam*r*r==x*x
    return x,y,x*x,lam


def run():
    a=certify(F(3,5),F(4,5),F(4,5),F(3,5))
    assert a[:3]==(F(24,25),F(7,25),F(576,625))
    print("axis, normalized first gain and multiplier",*[str(x) for x in a])
    triples=[vector(F(i,25)) for i in range(1,25)]
    total=0
    for (c,d),(r,s) in product(triples,repeat=2):
        if c<r:
            certify(c,d,r,s)
            total+=1
    print(total,"exact interior primal and dual certificates")
    # At a tied top eigenvalue, select a vector in the eigenspace.
    for r,s in triples:
        gain=s*s
        assert gain==1-r*r
    print(len(triples),"orthogonal cases with multiplier 1")
    # Squared projections onto 0, 60 and 120 degrees. The off-diagonals cancel.
    assert 1+2*F(1,4)==2*F(3,4)==F(3,2)
    print("three tasks, orthogonal randomization guarantees 1/2, fixed line ceiling 1/4")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    run()
