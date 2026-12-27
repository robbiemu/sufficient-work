"""Directed integer enclosures for the local cap inequalities. Standard library only."""
from fractions import Fraction as F
from math import factorial, isqrt

SCALE = 10**39


class I:
    def __init__(self,x,y=None):
        if y is None:
            if isinstance(x,I):
                self.lo,self.hi=x.lo,x.hi
            else:
                assert isinstance(x,(int,str,F))
                t=F(x)*SCALE
                self.lo,self.hi=t//1,-((-t)//1)
        else:
            assert type(x)==type(y)==int and x<=y
            self.lo,self.hi=x,y

    def __add__(self,other):
        b=I(other)
        return I(self.lo+b.lo,self.hi+b.hi)

    __radd__=__add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self,b):
        return self+(-I(b))

    def __rsub__(self,b):
        return -self+b

    def __mul__(self,other):
        b=I(other)
        p=[a*z for a in (self.lo,self.hi) for z in (b.lo,b.hi)]
        return I(min(p)//SCALE,-((-max(p))//SCALE))

    __rmul__=__mul__

    def __truediv__(self,other):
        b=I(other)
        assert b.lo>0
        return self*I(SCALE*SCALE//b.hi,-((-SCALE*SCALE)//b.lo))

    def __rtruediv__(self,b):
        return I(b)/self

    def root(self):
        assert self.lo>=0
        return I(isqrt(self.lo*SCALE),isqrt(self.hi*SCALE)+1)

    def __pow__(self,n):
        assert type(n)==int and n>=0
        z=I(1)
        for _ in range(n):
            z=z*self
        return z

    def __lt__(self,b):
        return self.hi<I(b).lo

    def __gt__(self,b):
        return self.lo>I(b).hi

    def __str__(self):
        def show(x):
            a,b=divmod(abs(x),10**15)
            return ("-" if x<0 else "")+str(a)+"."+str(b).zfill(15)
        d=SCALE//10**15
        return "["+show(self.lo//d)+", "+show(-((-self.hi)//d))+"]"


def atan(z):
    # Alternating series through degree 61. The next term bounds both tails.
    assert -I("0.21")<z<I("0.21")
    return sum((-1)**i*(z**(2*i+1))/(2*i+1) for i in range(31))+I(-1,1)


PI=16*atan(I(1)/5)-4*atan(I(1)/239)
assert F(21,100)**63/63<F(1,SCALE)
assert F(22,7)**61/factorial(61)<F(1,SCALE)


def trig(deg,kind):
    # Taylor polynomials of degree 60. The argument is in [0,pi].
    x=I(deg)*PI/180
    assert 0<=x.lo and x<F(22,7)
    return sum((-1)**i*(x**j)/factorial(j) for i,j in
               enumerate(range(kind,61,2)))+I(-1,1)


def sin(a):
    return trig(a,1)


def cos(a):
    return trig(a,0)


def tan(a):
    return sin(a)/cos(a)


def cap(D,faces):
    h=(1-D).root()
    t=(1-h)/(1+h)
    assert 0<D<"0.16" and 0<t<"0.05"
    limit=(720+480*L)/faces

    def g(x):
        return (180-I(x))/2 + atan(t*sin(x)/(1+t*cos(x)))*180/PI

    def slope(x):
        return -h/(2*(1-D*sin(I(x)/2)**2))

    def bound(tag,value):
        assert value<limit, (tag,str(value),str(limit))
        print(tag,str(value),"clearance",str(limit-value))

    print("faces",faces,"D",str(D),"cosine",str(h),"limit",str(limit))
    e0=6*g(120)-180
    bound("k0",e0)
    bound("k3",e0+L*(180+e0-192))
    bound("obtuse-area",4*g(90)-180)
    assert 4*g(90)-180<e0
    # In F(s), the only stationary point in (0,180) can be a minimum.
    assert D>L*(1-D)
    for k in (1,2):
        extra=L*(90*(k-1)-64*k)
        bound("k"+str(k)+"-left",180*L+extra)
        bound("k"+str(k)+"-right",2*(2+L)*g(90)-180+extra)
    def tangent(k,x,a,b):
        y=(180-I(x)/2)
        val=a*g(x)+2*b*g(y)-180-64*k*L
        deriv=a*slope(x)-b*slope(y)
        bound("k"+str(k)+"-tangent-0",val-I(x)*deriv)
        bound("k"+str(k)+"-tangent-180",val+(180-I(x))*deriv)
    if faces==60:
        tangent(2,106,2+2*L,2+L)
    else:
        tangent(1,"134.77752",2,2+L)
        tangent(2,"106.51272",2+2*L,2+L)


D0=1-1/(tan(36)**2+2*tan(36)*tan(24))
L=2*D0*(sin(36)**2-sin(24)**2)/(1-D0*sin(36)**2)


if __name__=="__main__":
    assert __debug__
    assert "0.14880519062261"<D0<"0.14880519062262"
    assert "0.05649103106034"<L<"0.05649103106035"
    print("pi",str(PI),"multiplier",str(L))
    cap(D0,60)
    cap(I("0.1535"),58)
