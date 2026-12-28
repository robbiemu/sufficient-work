"""Rational bounds for the unit-gradient construction in direction-cap.md."""
from fractions import Fraction as F
from math import isqrt


def box(p):
    return (p,p)


def plus(*terms):
    return (sum(x[0] for x in terms),sum(x[1] for x in terms))


def scale(a,z):
    return tuple(sorted((a*z[0],a*z[1])))


def low_square(z):
    return 0 if z[0]<=0<=z[1] else min(x*x for x in z)


def cosine(x,y):
    dot = sum(max(p*q for p in a for q in b) for a,b in zip(x,y))
    xx = sum(map(low_square,x))
    yy = sum(map(low_square,y))
    assert min(xx,yy)>0
    if dot<=0:
        return 0
    r = dot**2*10**12
    s = xx*yy
    assert 25*dot**2<16*s
    return isqrt((r-1)//s)+1


def strict():
    # Drop identically zero coordinates. Use integer boxes in units 1/scale.
    k,n = 16,48
    N = k+n
    unit = 80*10**13*(1<<N)
    eps = unit//80
    a = [(eps if i<k else 0)+(1<<(N-1-i)) for i in range(N)]
    assert all(x>y for x,y in zip(a,a[1:]))
    # A centered visible projection cannot vanish for any k-set. The sum
    # of its a-coordinates is integral but k/N of the pool sum is not.
    assert (k*sum(a))%N
    raw,cen = 0,0
    examples = 0
    for i in range(k):
        for j in range(k,N):
            ranks = list(range(N))
            ranks[i],ranks[k-1] = ranks[k-1],ranks[i]
            ranks[k],ranks[j] = ranks[j],ranks[k]
            ranks[i],ranks[j] = ranks[j],ranks[i]
            s = [z for z in range(N) if z<k]
            f = [z for z in range(N) if ranks[z]<k]
            assert set(s)-set(f)=={i} and set(f)-set(s)=={j}
            rows = []
            for z in range(N):
                t = 1<<(N-1-ranks[z])
                body = t-a[z]
                rad = unit**2-eps**2-a[z]**2-body**2
                root = isqrt(rad)
                assert root>0 and root**2<=rad<(root+1)**2
                length = scale((-1)**z,(root,root+1))
                rows.append([box(a[z]),box(eps),box(body),
                             length if z<k else box(0),box(0) if z<k else length])
                assert a[z]+body==t
            pool,x,y = [[plus(*(rows[z][h] for z in ids)) for h in range(5)]
                        for ids in (range(N),s,f)]
            def center(v):
                return [plus(scale(N,p),scale(-k,q)) for p,q in zip(v,pool)]
            raw = max(raw,cosine(x,y))
            cen = max(cen,cosine(center(x),center(y)))
            examples += 1
    print(examples,"strict single-exchange panels, raw and centered upper millionths",raw,cen)


def boundary():
    count = 0
    for k in range(1,19):
        for n in range(1,19):
            for rho in (F(1,100),F(4,5),F(1)):
                d = rho/(4*k)
                A2,B2 = 1-3*d*d,1-d*d
                assert A2>0 and B2>0
                D = F(k*n,k+n)
                if k>=2:
                    assert 3*(k*d)**2 < rho**2*(A2+B2)
                else:
                    assert d**2<rho
                if k>=2 and n>=2:
                    assert D>=1 and 2*((D-1)*d)**2<rho**2*(A2+B2)
                elif k==1 and n==1:
                    assert 2*d**2+A2+B2>0
                elif k==1:
                    assert -n*(2*d**2+A2)/(1+n)**2<0
                else:
                    assert -k*(2*d**2+B2)/(1+k)**2<0
                count += 1
    print(count,"group and threshold checks including singletons")


def tradeoff():
    first = None
    for b in range(65):
        product,s = max((x*(b-x),x) for x in range(17) if 0<=b-x<=48)
        q = 1-F(product,16*48)
        opt = min(1,F(1,20)/q) if q else 1
        if first is None and opt==1:
            first = b
        if b in (32,61,62):
            print("cap",b,"split",s,b-s,"miss risk",q,"optimum",opt)
    assert first==62


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    strict()
    boundary()
    tradeoff()
