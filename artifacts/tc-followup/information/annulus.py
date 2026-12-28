"""Exact strict decisions for a common residual sum with a range of possible lengths.

x,y,z are the moments of the two known offsets. p,q,v are the moments
of just their components in the subspace available to the unknown common
vector. All use the same squared units as the two squared radius bounds.
"""
from math import comb, lcm


def scale(a,x):
    return [u*x for u in a]


def add(a,b):
    return [x+y for x,y in zip(a,b,strict=True)]


def mul(a,b):
    c = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y
    return c


def bernstein(p):
    # Coefficients in x^i y^(d-i), x=t, y=1-t. Use one positive scale per polynomial.
    d = len(p)-1
    f = [comb(d,i) for i in range(d+1)]
    n = lcm(*f)
    return tuple(a*(n//v) for a,v in zip(p,f))


def halves(p):
    # Bernstein subdivision avoiding normalization and division.
    if len(p)==3:
        a,b,c = p
        m = a+2*b+c
        return (4*a,2*(a+b),m),(m,2*(b+c),4*c)
    a,b,c,d,e = p
    m = a+4*b+6*c+4*d+e
    return ((16*a,8*(a+b),4*(a+2*b+c),2*(a+3*b+3*c+d),m),
            (m,2*(b+3*c+3*d+e),4*(c+2*d+e),8*(d+e),16*e))


def system(known,lower,upper,orientation):
    """Signed minimization. +1 for the minimum and -1 for minus the maximum."""
    x,y,z,p,q,v = known
    assert min(x-p,y-q)>0 and min(p,q)>=0 and p*q>=v*v
    assert (z-v)**2<=(x-p)*(y-q) and 0<=lower<=upper and orientation in (-1,1)
    a,b = [0,5,-4],[-4,5,0]
    W = add(add(scale(mul(a,a),p),scale(mul(b,b),q)),scale(mul(a,b),2*v))
    A = scale(add(a,b),orientation)
    C = scale([-4*y,10*z,-4*x],orientation)

    def end(t):
        h = add(C,scale(A,t))
        return h,add(mul(h,h),scale(W,-4*t)),add(W,scale(mul(A,A),-t))

    return tuple(map(bernstein,[A,add(mul(A,C),scale(W,-1)),
                                 *end(lower),*end(upper)]))


def cert(polys,positive):
    # Sufficient over the whole current interval, exact for point intervals.
    A,E,l,F,B,h,H,D = polys
    if positive:
        return (min(l)>0 and min(F)>0 and min(h)>0 and min(H)>0
                and (max(A)<=0 or max(B)<=0 or min(D)>=0 or min(E)>0))
    return (max(l)<0 or max(F)<0 or max(h)<0 or max(H)<0
            or (min(A)>0 and min(B)>=0 and max(D)<=0 and max(E)<0))


def query(known,lower,upper,orientation,counter=None,cap=512):
    """Find a strict sign at some lambda, or the strict opposite sign everywhere.

    Positive orientation searches for a uniform pass. Negative orientation searches
    for a possible pass. Return None on a proof limit, including unresolved equality.
    """
    seek = orientation==1
    pending = [(system(known,lower,upper,orientation),0)]
    unsure = False
    nodes = 0
    while pending:
        polys,depth = pending.pop()
        nodes += 1
        if counter is not None:
            counter["nodes"] += 1
            counter["depth"] = max(counter["depth"],depth)
        if cert(polys,not seek):
            continue
        left,right = zip(*(halves(p) for p in polys))
        if cert(tuple((p[-1],) for p in left),seek):
            return True
        if nodes>=cap:
            return None
        if depth>=48:
            unsure = True
        else:
            pending.extend(((right,depth+1),(left,depth+1)))
    return None if unsure else False


def classify(known,inner,outer,counter=None):
    """Classify using inner and outer squared-annulus bounds. No false releases on a cap."""
    i,j = inner
    l,u = outer
    assert 0<=l<=i<=j<=u
    # The attainable set lies in the outer annulus. It contains the inner annulus.
    yes = query(known,l,u,1,counter)
    if yes:
        return "yes"
    can_pass = query(known,l,u,-1,counter)
    if can_pass is False:
        return "no"
    if can_pass and yes is False:
        if inner==outer or (query(known,i,j,1,counter) is False and query(known,i,j,-1,counter)):
            return "both"
    return "unknown"
