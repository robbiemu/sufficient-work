"""Exact integration of the period-reduced decoder for the 24-bit example."""
from fractions import Fraction as Q
from itertools import product


def cell(z, delta, count=4):
    """Integrate first two moments on a translated period window of the fine law."""
    width = delta*count
    lo, hi = z-delta/2, z+delta/2
    index = (lo+width/2)//width
    first = second = size = 0
    for k in (index,index+1):
        x = max(lo-k*width,-width/2)
        y = min(hi-k*width,width/2)
        if y>x:
            size += y-x
            first += (y*y-x*x)/2
            second += (y**3-x**3)/3
    assert size==delta
    return first/delta,second/delta


def mm(x,y):
    return [[sum(x[i][k]*y[k][j] for k in range(2)) for j in range(2)] for i in range(2)]


def risk(w, v, c):
    total = Q()
    for i, j in product(range(2),repeat=2):
        first = second = Q()
        for k in range(2):
            a,b = w[i][k]
            x,y = v[k][j]
            second += b*y+2*first*a*x
            first += a*x
        total += second-2*c[i][j]*first+c[i][j]**2
    return total


def solve(j, tail):
    c = [[Q(7,6),Q()],[Q(),tail]]
    g = [[Q(1),Q(224*j*j)],[-Q(1,336*j),Q(4*j)]]
    det = g[0][0]*g[1][1]-g[0][1]*g[1][0]
    assert det == Q(14*j,3)
    inv = [[g[1][1]/det,-g[0][1]/det],[-g[1][0]/det,g[0][0]/det]]
    b = mm(inv,c)
    assert mm(g,b)==c
    w = [[cell(a,Q(1)) for a in r] for r in g]
    v = [[cell(a,Q(d)) for a in r] for r,d in zip(b,(1,2))]
    assert [[x for x,_ in row] for row in w]==[[1,0],[-Q(1,336*j),0]]
    assert [[x for x,_ in row] for row in v]==[[1,0],[Q(1,1344*j*j),Q(3,14*j)*tail]]
    floor = Q(1,2)+tail**2
    delta = risk(w,v,c)-floor
    assert delta==Q(7,6*(336*j)**2)+(Q(1,(1344*j*j)**2)+(Q(3,14*j)*tail)**2)/6
    assert delta>0
    return delta


def main():
    checks = 0
    for count, delta, r in product((1,2,3,4,9),(Q(1,3),Q(1),Q(5,4)),range(65)):
        t = delta*count
        u = Q(r,64)
        z = (t-delta)/2+u*delta
        mu,v = cell(z,delta,count)
        assert mu==(t-delta)*(Q(1,2)-u)
        assert v-mu**2==delta**2/12+t*(t-delta)*u*(1-u)
        checks += 1
    print("wrapped scalar windows",checks)
    for x in [Q(1,6), Q(1,4)]:
        previous = Q(1)
        for j in [*range(1,129),2**20,10**20+1]:
            error = solve(j,x)
            assert error<previous
            previous = error
        print("second entry", x,"separate infimum", Q(1,2)+x*x,"first excess",solve(1,x))
    print("24 fixed bits, 260 gauge evaluations verified")


if __name__=="__main__":
    assert __debug__
    main()
