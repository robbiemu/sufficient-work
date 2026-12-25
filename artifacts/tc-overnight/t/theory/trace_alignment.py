"""Exact group-trace alignment decision. Polynomials in ascending powers."""
from fractions import Fraction as F


def trim(p):
    p = list(map(F,p))
    while p and p[-1] == 0:
        p.pop()
    return tuple(p)


def subtract(a,b):
    return trim([(a[i] if i<len(a) else 0) - (b[i] if i<len(b) else 0)
                 for i in range(max(len(a),len(b)))])


def times(a,b):
    if not a or not b:
        return ()
    z = [F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            z[i+j] += x*y
    return trim(z)


def derivative(p):
    return trim([i*p[i] for i in range(1,len(p))])


def divide(a,b):
    """Exact Euclidean quotient and remainder, b nonzero."""
    if not b:
        raise ZeroDivisionError
    quot = [F(0)]*max(0,len(a)-len(b)+1)
    while a and len(a)>=len(b):
        i = len(a)-len(b)
        quot[i] = a[-1]/b[-1]
        a = subtract(a,[0]*i+[quot[i]*v for v in b])
    return trim(quot),a


def gcd(a,b):
    while b:
        a,b = b,divide(a,b)[1]
    return trim([x/a[-1] for x in a])


def real_simple(p):
    """Distinct real roots for square-free p via Sturm at both infinities."""
    if len(p)<2:
        return 0
    seq = [p,derivative(p)]
    while len(seq[-1])>1:
        r = divide(seq[-2],seq[-1])[1]
        if not r:
            raise ValueError("need square-free part")
        seq.append(tuple(-x for x in r))
    def variations(negative):
        signs = [(q[-1]<0) ^ bool(negative and len(q)%2==0) for q in seq]
        return sum(a!=b for a,b in zip(signs,signs[1:]))
    return variations(True)-variations(False)


def nonnegative(poly):
    """Positive sign at infinity and no real root of odd multiplicity."""
    p = trim(poly)
    if not p:
        return True
    if len(p)%2==0 or p[-1]<0:
        return False
    count,sign = 0,1
    while len(p)>1:
        g = gcd(p,derivative(p))
        sf,r = divide(p,g)
        assert not r
        # A root of multiplicity m contributes 1-1+... for m rounds.
        count += sign*real_simple(sf)
        p,sign = g,-sign
    assert count >= 0
    return count==0


def cone(a2,ab,b2,blocks,c):
    """Each block is (trace bound, first contrast norm2, cross, second norm2)."""
    if len(blocks)!=2 or not 0<c<1:
        raise ValueError("two blocks and positive threshold below one")
    if a2<=0 or b2<=0 or ab<=0:
        return False
    if ab*ab!=a2*b2 or any(T<0 or u<0 or v<0 or w*w>u*v for T,u,w,v in blocks):
        raise ValueError("inconsistent summary")
    P,R = [(T*u,2*c*T*w,T*v) for T,u,w,v in blocks]
    d = trim([a2-P[0]-R[0],2*c*ab-P[1]-R[1],b2-P[2]-R[2]])
    for i,norm in ((0,a2),(2,b2)):
        rest = norm-P[i]-R[i]
        if rest<=0 or rest*rest<=4*P[i]*R[i]:
            return False
    return nonnegative(d) and nonnegative(subtract(times(d,d),times((4,),times(P,R))))


def assure(N,m,k,s,t,L2,traces,c=F(4,5),overlaps=None):
    """s,t are selection counts in group 1. Supply both overlaps or neither."""
    if not all(type(i) is int for i in (N,m,k,s,t)) or not 0<k<N or not 0<m<N:
        raise ValueError("bad population")
    c,L2 = F(c),F(L2)
    tr = tuple(map(F,traces))
    if L2 < 0 or len(tr)!=2 or min(tr)<0 or not 0<c<1:
        raise ValueError("bad moments or threshold")
    groups = ((m,s,t),(N-m,k-s,k-t))
    if any(not (0<=p<=n and 0<=q<=n) for n,p,q in groups):
        raise ValueError("bad quotas")
    lo = tuple(max(0,p+q-n) for n,p,q in groups)
    hi = tuple(min(p,q) for n,p,q in groups)
    if overlaps is None:
        options = (lo,hi)
    else:
        if len(overlaps)!=2 or any(type(x) is not int or x<l or x>h
                                    for x,l,h in zip(overlaps,lo,hi)):
            raise ValueError("bad intersection sizes")
        options = (overlaps,)
    a,b = F(s,k)-F(m,N), F(t,k)-F(m,N)
    for counts in options:
        blocks = [(T, F(p*(n-p), n*k*k), F(n*l-p*q,n*k*k), F(q*(n-q),n*k*k))
                  for (n,p,q),l,T in zip(groups,counts,tr,strict=True)]
        if not cone(a*a*L2,a*b*L2,b*b*L2,blocks,c):
            return False
    return True
