"""Rational boundary, monotonicity and correlated edit checks."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import direction_transfer as dt
import edit_angles as ea


def check():
    z = F(0)
    anchor = (F(1),)*5
    center = dt.centers(F(1),F(1),F(1),z)
    assert dt.shared(center,z,z,F(9,10),z)
    assert not dt.separate(center,F(9,10),F(9,10))
    assert ea.passes(anchor,z,z,F(9,10),z)[0]
    for r,ok in [(F(32,100),True),(F(17,50),False),(F(1),False)]:
        # The exact worst-case cosine for the opposite change is rational.
        assert ((1-r*r)/(1+r*r)>=dt.RHO)==ok
        assert ea.passes(anchor,z,z,z,r)[0]==ok
    assert dt.shared(center,z,z,z,F(1,3))
    assert (1-F(1,9))/(1+F(1,9))==dt.RHO
    assert not dt.separate(center,F(3,5),z)  # Outward rounding, true equality.
    assert dt.centers(F(1),F(1),F(2)) is None
    print("shared radius 9/10, opposite boundary 1/3, independent equality")
    for sign in (-1,1):
        prev = F(1)
        for l in range(ea.N+1):
            t = F(l,ea.N)
            a = 1-t+sign*t*dt.RHO
            b = (1-t)**2+t*t+2*sign*t*(1-t)*dt.RHO
            upper = ea.boundary(l,sign)
            assert -1<=upper<=prev
            if a>=0:
                assert upper>=0 and upper**2*b>=a*a
            else:
                assert upper<0 and upper**2*b<=a*a
            prev = upper
    print("outward monotone coordinate bounds",2*(ea.N+1))
    # All support maxima for a trial direction can be realized in R^2.
    # Compare every disclosed pass against a rational subset of planar edits.
    directions = [(F(0),F(0))]+[(x,y) for x,y in ((1,0),(0,1),(-1,0),(0,-1))]
    directions += [(F(s*3,5),F(t*4,5)) for s,t in product((-1,1),repeat=2)]
    count = screens = 0
    for a,b in ((F(1),F(0)),(F(24,25),F(7,25)),(F(12,13),F(5,13))):
        data = (F(1),F(1),F(1),F(1),a)
        for p,q,c,d in [(F(v,100) for v in t) for t in [(9,7,5,4),(9,6,18,4),(1,2,19,1),(0,0,55,0)]]:
            if not ea.passes(data,p,q,c,d)[0]:
                continue
            screens += 1
            for (i,j),(k,l),(m,n),(o,r) in product(directions,repeat=4):
                x,y = 1+i*p+m*c+o*d,j*p+n*c+r*d
                w,z = a+k*q+m*c-o*d,b+l*q+n*c-r*d
                u,v = x*w+y*z,x*x+y*y
                assert u>0 and 25*u*u>=16*v*(w*w+z*z)
                count += 1
    print("sampled passing screens",screens,"rational edits checked",count)


if __name__=="__main__":
    check()
