"""Exact block-metric certificates. All moment inputs share a positive integer scale."""
from itertools import combinations
from math import isfinite


def integers(rows):
    """A common dyadic unit for all entries. Also return the denominator."""
    assert all(isfinite(v) for r in rows for v in r)
    src=[[v.as_integer_ratio() for v in r] for r in rows]
    d=max(y for r in src for _,y in r)
    return [[x*(d//y) for x,y in r] for r in src],d


def sign(x):
    return (x>0)-(x<0)


def radical(x,y,z):
    """Sign of x+y sqrt(z), with integer inputs, z nonnegative."""
    assert z>=0
    if not y or not z:
        return sign(x)
    if not x or (x>0)==(y>0):
        return sign(y)
    return sign(x)*sign(x*x-y*y*z)


def stationary(a,b,c,d,lower,upper,strict):
    """Given endpoint success, test a+b t+c t²+d t³ between sqrt(lower),sqrt(upper)."""
    # Only an interior local minimum can defeat the endpoints.
    if not d:
        if c<=0:
            return True
        x,y,z,h=-b,0,0,2*c
    else:
        z=c*c-3*d*b
        if z<=0:
            return True
        x,y,h=-c,1,3*d
        if h<0:
            x,y,h=-x,-y,-h
    if radical(x,y,z)<=0:
        return True
    def side(r):
        n,m=r
        return radical((x*x+y*y*z)*m-h*h*n,2*x*y*m,z)
    if side(lower)<=0 or side(upper)>=0:
        return True
    if d:
        # 9d P(t) = 9da-bc-2zt at a stationary point.
        s=sign(d)*radical((9*d*a-b*c)*h-2*z*x,-2*z*y,z)
    else:
        s=sign(4*a*c-b*b)
    return s>=int(strict)


def edge(u,v,strict=False):
    """Comparison on the segment joining two passing vertices."""
    a,b,p,q=u
    c,d,r,s=v
    det=b*c-a*d
    if not det:
        return True
    if det<0:
        a,b,p,q,c,d,r,s=c,d,r,s,a,b,p,q
    return stationary(p*c-r*a,s*a-q*c,r*b-p*d,q*d-s*b,(a,b),(c,d),strict)


def code(p,a):
    """Signed-square comparison key p |p| / a, as a pair."""
    assert a>0
    return p*abs(p),a


def vertex(u,strict=False):
    a,b,p,q=u
    return p*abs(p)*b-q*abs(q)*a>=int(strict)


def reversal(rows,strict=False):
    """None iff the left candidate always outranks the right at the requested tie rule.

    A pair of indices with equal entries is a failing vertex. Otherwise the
    two reported vertices individually pass and some interior mixture fails.
    """
    for i,u in enumerate(rows):
        if not vertex(u,strict):
            return i,i
    if all(p>=0 and q<=0 for a,b,p,q in rows):
        return None
    # Homogenize by the right norm. If all affine signs are good over the full
    # ratio range, no edge tests are necessary.
    lo=hi=rows[0]
    for v in rows[1:]:
        if v[0]*lo[1]<lo[0]*v[1]:
            lo=v
        if v[0]*hi[1]>hi[0]*v[1]:
            hi=v
    for _,_,p,q in rows:
        a,b,*_=hi if q>=0 else lo
        if not vertex((a,b,p,q),strict):
            break
    else:
        return None
    for i,j in combinations(range(len(rows)),2):
        if not edge(rows[i],rows[j],strict):
            return i,j
    return None


def alignment(rows,num=4,den=5):
    """Each row contains two squared norms and one symmetric dot product."""
    assert 0<num<=den and rows
    if any(min(a,b)<=0 for a,b,c in rows):
        return dict(defined=False,passes=False,witness=None)
    # Threshold at every vertex. Then test convex quadratic minima on segments.
    f=[den*den*c*c-num*num*a*b for a,b,c in rows]
    for i,(_,_,c) in enumerate(rows):
        if c<0 or f[i]<0:
            return dict(defined=True,passes=False,witness=[i,i])
    for i,j in combinations(range(len(rows)),2):
        a,b,c=rows[i]
        d,e,g=rows[j]
        # s,t nonnegative. Q=f[i]s²+cross*s*t+f[j]t².
        cross=2*den*den*c*g-num*num*(a*e+b*d)
        if cross<0 and cross*cross>4*f[i]*f[j]:
            return dict(defined=True,passes=False,witness=[i,j])
    return dict(defined=True,passes=True,witness=None)


def schedules(values,mild):
    """Extreme rays of weights at least half their mean, or the orthant."""
    if not mild:
        return values
    total=sum(values)
    n=len(values)
    return [total+n*x for x in values]


def obstruction(neighbors):
    """Largest balanced complete subgraph of possible cross-boundary reversals."""
    bank=sorted(neighbors,key=int.bit_count,reverse=True)
    best=0
    def grow(start,size,mask):
        nonlocal best
        best=max(best,min(size,mask.bit_count()))
        for i in range(start,len(bank)):
            if len(bank)-i+size<=best or bank[i].bit_count()<=best:
                return
            nxt=mask&bank[i]
            if nxt.bit_count()>best:
                grow(i+1,size+1,nxt)
    grow(0,0,~0 if not bank else (1<<max(x.bit_length() for x in bank))-1)
    return best
