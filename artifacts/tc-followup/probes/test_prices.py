"""Guard tests including both known failures of the archived reporting path."""
from fractions import Fraction as Q

from price_boxes import prices,up
from checked_screen import Gram

a,b = range(16),range(1,17)
g = [[int(i==j) for i in range(4)] for j in range(4)]
zero = [[0]*4]*64
e = Q(1,1024)


def test():
    x,t = Q(2,3),Q(1,3*2**44)
    dots = [[Q(1,2),0,0,0]]+zero[1:]
    for rate in (e,(1+4*t)/(1+4*up(x))):
        h = Gram(dots,[x]+[0]*63,[g[0]]+zero[1:4],rate)
        z = prices(h,[t]+[0]*63,[0]*4,a,a,(9*t/16,)*3)
        for k,j in (("entry",up(t)**2),("aggregate",9*t)):
            expected = Q(9,400)*(1+4*t-rate*(1+4*up(x+t)+4*j))
            assert z[k]==expected>0
    print("two exact price reversals checked at both tolerances")
    h = Gram(zero,[0]*64,g,e)
    for x in (2.**1023,Q(2)**-16000):
        n = [x]+[0]*15+[x]+[0]*47
        z = prices(h,n,[0]*4,a,b,(x,x,-x))
        assert max(z["entry"],z["aggregate"])<0
        z = prices(h,n,[0]*4,a,a,(Q(x),)*3)
        assert min(z["entry"],z["aggregate"])>0
    print("large and tiny rational decisions passed without formatting")
    n = [0,16]+[0]*62
    for limit,field in ((Q(1023,1025),"entry"),(Q(1015,1025),"aggregate")):
        for delta in (0,Q(-1,2**200),Q(1,2**200)):
            y = limit+delta
            h = Gram(zero,[y]+[0]*15+[y]+[0]*47,g,e)
            z = prices(h,n,[0]*4,a,b,[9]*3)
            assert z[field]==-Q(36,25)*(1+e)*delta
    h = Gram(zero,[0]*64,g,e)
    z = prices(h,[0,16,4096,4096]+[0]*60,[0]*4,a,b,[9]*3)
    assert z["entry"]<0<z["aggregate"]
    print("strict equality, rational perturbations and opposite decisions passed")
    for n,r in (([0]*64,1),([1]*64,.5),([1]*64,2),([1]*63,1)):
        try:
            prices(h,n,[0]*4,a,b,(1,1,1),trial=r)
        except ValueError:
            continue
        raise AssertionError("expected a rejection")
    print("shape, zero budget and both endpoints rejected")


if __name__=="__main__":
    assert __debug__
    test()
