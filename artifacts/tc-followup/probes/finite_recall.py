"""Check all split inequalities and both sides of the finite recall bracket."""
from fractions import Fraction as F
from math import comb
from decimal import Decimal, localcontext


def small(x):
    with localcontext() as ctx:
        ctx.prec=12
        return f"{Decimal(x.numerator)/Decimal(x.denominator):.9E}"


def splits(k,n,r,b):
    miss=lambda n,s:F(comb(n-s,r),comb(n,r))
    return {s:(miss(k,s),miss(n,b-s)) for s in range(max(0,b-n),min(k,b)+1)}


def constants(v,d):
    assert 0<v<F(1,2) and 0<d<1
    f=d*(1-v*d)/(1-v)
    assert 0<f<1 and d==(1-v)*f+v*d*d
    return f


def certify(k,n,r,b,v,d):
    values=splits(k,n,r,b)
    q,j=min((x+y-x*y,s) for s,(x,y) in values.items())
    x0,y0=values[j]
    def least(z):
        return z if z>=0 else z/d
    def bound(x,y,z):
        return least(x)+least(y)-max(0,z)/(v*d*d)
    base=bound(x0,y0,x0*y0)
    margin,worst=min((bound(x-x0,y-y0,x*y-x0*y0),s)
                     for s,(x,y) in values.items() if s!=j)
    assert base>0 and margin>0
    assert x0+(1-x0)*y0/d<=1 and y0+(1-y0)*x0/d<=1
    print("k n r b, optimal split and risk",k,n,r,b,j,b-j,q)
    print("base and smallest split slack",base,margin,"at",worst)
    return q,j


def expansion():
    # Formal truncation of a finite version of the operator identity.
    # Set both times initially to 0. Discard moves outside [-3,3].
    # Each direction has positive steps 1 and 2 with position-dependent laws.
    def clock(t):
        p=F(5+t,10)
        return [(1,p),(2,1-p)]
    def shift(inp,e):
        out={}
        for (i,j),mass in inp.items():
            for d,p in clock(i if e else j):
                a,b=(i+d,j) if e else (i,j-d)
                if a<=3 and b>=-3:
                    out[a,b]=out.get((a,b),0)+mass*p
        return out
    def add(a,b,x):
        out=dict(a)
        for key,z in b.items():
            out[key]=out.get(key,0)+x*z
        return {key:z for key,z in out.items() if z}
    def resolvent(a,e,z):
        out=dict(a)
        for _ in range(3):
            out=add(a,shift(out,e),z)
        return out
    P={(0,0):F(1)}
    U,V=shift(P,True),shift(P,False)
    W=shift(U,False)
    assert W==shift(V,True)
    for x,y in splits(16,48,5,30).values():
        def lift(a):
            return resolvent(resolvent(a,True,x),False,y)
        source=add(add(add({},U,x),V,y),W,-x*y)
        assert lift(source)==add(lift(P),P,-1)
    print("label-free time identity on all 17 splits with two nonconstant kernels")


def main():
    k,n,r,b,M=16,48,5,30,65536
    v,d=F(3,50),F(23,25)
    f=constants(v,d)
    a=F(1,20)
    q,j=certify(k,n,r,b,v,d)
    p=a/q
    assert p==F(32994,33485)
    L=(M-2*(k+n)-2*r)//(4*r)
    e=2*f**(L+1)/(1+f)
    diff=(1-a)*e/q
    assert 10**109*diff<1
    print("prior ratio, retained half-width, levels",f,L,2*(k+n)+2*r*(2*L+1))
    print("reference",p,small(p),"additive upper error",small(diff))
    # Switch from the last insider to another outsider after 7 + 22.
    t=b-j
    x,y=splits(k,n,r,b-1)[j-1]
    good=(1-x)*y*r/(n-t)
    cost=x*(1-y)*r/(k-j+1)
    assert 3*good>cost>0
    print("benefit, cost, uniform coefficient",good,cost,3*good-cost)
    gain=(3*good-cost)*F(1,3**(M-1))
    assert a<q-gain
    print("adaptive coverage gain",small(a*gain/(q*(q-gain))))
    certify(k,n,r,31,F(43,100),F(99,100))
    certify(k,n,r,32,F(27,100),F(87,100))
    expansion()


if __name__=="__main__":
    assert __debug__
    main()
