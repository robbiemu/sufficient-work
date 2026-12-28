"""Regression for direct binary64 callers and both visible-error contracts."""
from fractions import Fraction as Q
from math import nextafter
import screen as old
import checked_screen as safe
from uncertain import combined,grouped


def test():
    a,b = range(16),range(1,17)
    c,d = old.weights(a,b)
    args = ([[0]*4 for _ in range(64)],[0]*64,[[int(i==j) for i in range(4)] for j in range(4)],Q(1,1024))
    raw = old.Gram(*args)
    z = safe.Gram(*args)
    v = (141.,141.,112.8)
    assert Q(v[2])/141-Q(4,5)==-Q(1,49609964645253120)
    assert raw.decide(a,b,v)["box"]=="guaranteed"
    assert z.decide(a,b,v)==raw.decide(a,b,tuple(map(Q,v)))
    assert z.decide(a,b,v)["box"]=="adverse"
    assert z.exact(c,d,v)[0]["answer"]=="adverse"
    assert z.support(c,d,1.,v)==-Q(1,439804651110400)
    assert z.decide(a,b,(*v[:2],nextafter(v[2],200.)))["box"]=="guaranteed"
    assert z.decide(a,b,(5,5,4))["box"]=="unknown"
    assert z.decide(a,b,(5,5,4))["exact"]["answer"]=="guaranteed"
    print("direct visible float failure preserved and corrected, both adjacent decisions and equality checked")
    for invalid in (lambda:z.decide(a,b,(1,1,1.0001)),lambda:z.decide(a,a,v),
                    lambda:z.decide([*a,0],b,v),lambda:z.decide(list(a)[:-1],b,v),
                    lambda:z.decide(a,b,(float("nan"),0,0)),lambda:z.support(c,d,.5,v),
                    lambda:z.support(c,d,2,v),lambda:z.support(c[:-1],d,1,v)):
        try:
            invalid()
        except ValueError:
            pass
        else:
            raise AssertionError("accepted invalid observations")
    print("eight malformed domain checks passed")
    for lam in (Q(3,4),Q(1),Q(7,4)):
        s = [(1-old.RHO*lam)*x+(1-old.RHO/lam)*y for x,y in zip(c,d)]
        h = [x-y for x,y in zip(c,d)]
        n = [Q(i%7)**2 for i in range(64)]
        direct = sum(abs(s[i]*s[j]-old.K*h[i]*h[j])*(i%7)*(j%7) for i in range(64)
                     for j in range(64) if i!=j)
        assert grouped(n,c,d,s,h)==direct
    print("three direct off-diagonal checks passed")
    for r in (0,1,10,100):
        # One visible coordinate. Omit the two switches and two common
        # losers from the common term so its two centered sums vanish.
        visible = [r*int(i not in (0,16,17,18))+int(i==1) for i in range(64)]
        assert sum(u*x for u,x in zip(c,visible))==sum(u*x for u,x in zip(d,visible))==Q(3,4)
        n = [x*x for x in visible]
        sol = combined(z,n,[0]*4,a,b,[Q(9,16)]*3)
        assert sol["aggregate"]
        if r==0:
            assert sol["entry"]
        if r==100:
            assert not sol["entry"]
    # If the canceled term also covers the switches, even the aggregate
    # method pays for large errors in the two hidden lengths by subtraction.
    n = [(100+int(i==1))**2 for i in range(64)]
    sol = combined(z,n,[0]*4,a,b,[Q(9,16)]*3)
    assert not sol["aggregate"] and not sol["entry"]
    print("canceled common components show a separation and a shared failure")


if __name__=="__main__":
    assert __debug__
    test()
