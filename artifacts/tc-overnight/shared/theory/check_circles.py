"""Exact widths, fibers and step boundaries. All angles here are in full turns."""
from fractions import Fraction as F
from math import floor, ceil, lcm
from itertools import product


def design(M,h):
    assert M>=1 and 0<=h<=1
    k = floor(M*h)
    if k == 0:
        return None
    q = ceil(1/h)
    if k*q <= M:
        centers = [(F(i,k),F(j,q)) for i in range(k) for j in range(q)]
        return F(1,k),centers,"grid"
    centers = [(F((i*q)%M,M),F(i,M)) for i in range(M)]
    return F(q,M),centers,"step"


def oracle(centers,h,m=1,n=1):
    """Use the actual polygons. Split at every covered arc endpoint, then
    find the largest gap on the other circle in every open and closed cell.
    An empty fiber means infeasible.
    """
    lists = [([((a+i)/m)%1 for i in range(m)], [((b+j)/n)%1 for j in range(n)])
             for a,b in centers]
    radius = h/(2*n)
    mod = 2*lcm(radius.denominator,*(z.denominator for x,y in lists for z in x+y))
    def scale(v):
        y = v*mod
        assert y.denominator == 1
        return int(y)
    r = scale(radius)
    codes = [([scale(v) for v in x],[scale(v) for v in y]) for x,y in lists]
    edges = sorted({(b+sign*r)%mod for x,y in codes for b in y for sign in (-1,1)})
    cells = edges+[(a+b)//2 for a,b in zip(edges,edges[1:]+[edges[0]+mod])]
    largest = 0
    for t in cells:
        seen = sorted(p for xs,ys in codes if any(
            min((t-z)%mod,(z-t)%mod) <= r for z in ys) for p in xs)
        if not seen:
            return None
        largest = max(largest,max(b-a for a,b in zip(seen,seen[1:]+[seen[0]+mod])))
    return F(largest,mod)


def lower(M,g,h):
    return floor(M*h)*g>=1 and floor(M*g)*h>=1


def check():
    tally = {"grid":0,"step":0,"infeasible":0}
    # Include exact integer and reciprocal breakpoints, and a value strictly
    # below each one without crossing a different breakpoint.
    for M in range(1,25):
        tol = F(1,10*M*M+1)
        knots = {F(i,M) for i in range(M+1)} | {F(1,i) for i in range(1,M+1)}
        for h in sorted(knots | {x-tol for x in knots if x}):
            data = design(M,h)
            if data is None:
                assert not lower(M,F(1),h)
                tally["infeasible"] += 1
                continue
            g,centers,kind = data
            assert len(centers) <= M and lower(M,g,h) and not lower(M,g-tol,h)
            assert oracle(centers,h) == g
            if M <= 11:
                assert oracle(centers,h,2,3) == g/2
            tally[kind] += 1
    print("exact circular tests",tally)
    # Direct five-bit reconstruction in the two uncompressed input planes.
    h = F(3,8)
    x = F(3,16)
    words = [(F(3*j,8)%1,F(j,8)) for j in range(8)]
    assert oracle(words,h,2,2) == x
    assert design(8,h)[0]/2 == design(32,x)[0] == x
    assert design(8,h-F(1,65536))[0]/2 == F(1,4)
    assert design(8,F(1,8))[0] == 1
    assert design(8,F(1,8)-F(1,65536)) is None
    assert not lower(8,F(1,3),h) and 8*h*F(1,3)==1
    print("5 bit shared and unrestricted worst angular radius/pi", x)
    print("just below second limit, first radius/pi", F(1,4))
    count = 0
    for m,n in product(range(1,4),repeat=2):
        for M in (2,3,5,8,11):
            for j in range(1,M+1):
                h = F(j,M)
                g,c,_ = design(M,h)
                assert oracle(c,h,m,n) == g/m
                count += 1
    print("direct private polygon sizes and mixed modes",count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check()
