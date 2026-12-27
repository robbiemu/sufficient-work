"""Rational enclosures for the examples and angle intervals. Assertions required."""
from fractions import Fraction as F
from itertools import product
from math import isqrt

STEP = 10**10


def root(x):
    k = isqrt(x.numerator*STEP**2//x.denominator)
    l,h = F(k,STEP),F(k+1,STEP)
    assert 0 <= l and l*l <= x < h*h
    return l,h


def interval(a,b,r):
    sl = root(1-b*b)[0]
    sh = root(1-a*a)[1]
    lo = root(2+2*a)[0]
    hi = root(2+2*b)[1]
    rho_min = 2*(1+a)*(lo-sh)/((1+b+sh)*(hi+1+b))
    rho_max = 2*(1+b)*(hi-sl)/((1+a+sl)*(lo+1+a))
    e,f = root(1-F(2,r)-F(1,r*r))
    lower = min((1-F(9,r*r))/2,F(1,2)-(1-e)/a)
    upper = min((1-F(9,r*r))/2,F(1,2)-(1-f)/b)
    return lower-rho_max,upper-rho_min


def ranges():
    for l,h,r in [(200,600,20),(100,710,36)]:
        places = [interval(F(i,1000),F(i+1,1000),r)[0] for i in range(l,h)]
        assert min(places)>0
        print(r,"cosine thousandths",l,h,"boxes",len(places),
              "minimum margin at least",min(places)*10**6//1,"millionths")
    for c,r in [(F(1,5),19),(F(4,5),1000)]:
        low,high=interval(c,c,r)
        assert high<0
        print(c,r,"fails by at least",-high*10**6//1,"millionths")


def probes():
    tests=0
    for t in (F(1,8),F(2,7),F(1,2),F(4,5)):
        c,s=(1-t*t)/(1+t*t),2*t/(1+t*t)
        for r in (4,15,20,36):
            for a,b in ((F(r),F(1)),(F(r*3,2),F(1,2))):
                for x0 in {F(0),F(1),F(1,r-2),F(1,r-1),F(2,r-2),F(4,5)}:
                    z=(1-x0*x0)/(1+x0*x0)
                    for x in (z,2*x0/(1+x0*x0)):
                        tail=z if x!=z else 2*x0/(1+x0*x0)
                        for sign in (-1,1):
                            y=c*x+sign*s*tail
                            assert x*x+y*y-2*c*x*y==s*s
                            W=a*x*x+b*x*y+b*s*(1-x*x)
                            X,Y=a*x,b*abs(y)
                            assert X+Y-W >= (1-F(2,r))*(1-x)*X
                            for p in (F(0), F(1,7), F(3,5), F(99,100), F(1)):
                                q=1-p
                                if x<=F(1,r-2):
                                    k=1-F(3,r)
                                    d,e=1-p*k,F(1)
                                    assert 1-q*d*d>=p*(1+q*k*(2-k)/2)**2
                                else:
                                    d,e=1+p/r,1-p
                                    assert 1-q*d*d>=p*(1-q*(F(2,r)+F(1,r*r)))
                                    assert 1-q*e*e>=p*(1+q/2)**2
                                assert d*X+e*Y>=W
                                tests+=1
    print(tests,"off-plane and mixing checks including both signs")


def example():
    planes=[(F(7,25),F(24,25),F(1,2),F(1,80)),
            (F(5,13),F(12,13),F(1),F(1,2)),
            (F(3,5),F(4,5),F(1,10),F(1))]
    start=sum(a*(c+s-1) for c,s,a,b in planes)
    switches=[a/b for c,s,a,b in planes]
    assert switches==[40,2,F(1,10)]
    def costs(mask):
        A=B=F(0)
        for (c,s,a,b),aligned in zip(planes,mask):
            assert c*c+s*s==1
            # Adjacent ternary magnitudes are Bernoulli. Charge both floors.
            for t,d in enumerate([a,b]):
                vals=(d,0) if aligned==(t==0) else (c*d,s*d)
                err=sum(u*(1-u) for u in vals)-(d-d*d)
                if t==0:
                    A+=err
                else:
                    B+=err
        return B,A
    pairs=[costs(mask) for mask in product((0,1),repeat=len(planes))]
    frontier=[costs([1]*j+[0]*(3-j)) for j in range(4)]
    assert frontier==[(F(0),start),(F(3,1000),F(4,13)+F(1,25)),
                      (F(3,1000)+F(2,13),F(1,25)),(F(3,1000)+F(2,13)+F(2,5),0)]
    for j,z in enumerate(switches):
        low=sum(min(a,b*z)*(c+s-1) for c,s,a,b in planes)
        contacts=[(B,A) for B,A in pairs if A+z*B==low]
        assert min(A+z*B for B,A in pairs)==low
        assert set(contacts)==set(frontier[j:j+2])
    print("vertices",[(str(B),str(A)) for B,A in frontier])
    print("middle conditional contact",*[str((u+v)/2) for u,v in zip(*frontier[1:3])])


if __name__=="__main__":
    assert __debug__
    ranges()
    probes()
    example()
