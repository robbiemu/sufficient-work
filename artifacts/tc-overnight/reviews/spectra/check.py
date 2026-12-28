"""Independent rational checks for the two-slope reduction and a nonzero pivot correction."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import isqrt


if not __debug__:
    raise RuntimeError("Checks require assertions")

SCALE = 2**54
H, P = F(7, 50), F(31, 100)
ZERO, ONE = F(0), F(1)
counts = Counter()


@cache
def floor_root(t):
    n = isqrt((t.numerator * SCALE**2) // t.denominator)
    return F(n, SCALE)


@cache
def ceil_root(t):
    lo = floor_root(t)
    return lo + F(1, SCALE) if lo*lo < t else lo


D_LO, D_HI = floor_root(2)-1, ceil_root(2)-1


@cache
def control(x, y, a, b):
    """x <= slope <= y and a <= largest slope <= b."""
    cap = min(H, P*y, (1-floor_root(x))**2)
    u = H
    for _ in range(3):
        u = min(u, P*(y+b*u), (1-floor_root(max(ZERO, x-b*u)))**2)
    norm = ceil_root(1 + min(ONE, y+b*u)**2 + u*u)
    w, z = min(a, 1-H), min(b, 1-H)
    m = max(ZERO, x-b*u)
    # m_0 + z U = max(z U, true slope - (max slope - z) U).
    big = ceil_root(1 + u*u + max(y, z*u)**2)
    charge = (1-H-z)/norm + w*m*(1+m)/big**3 - (1-w*w)*u/floor_root(2)
    low = floor_root(1+x*x)
    high = ceil_root(1+y*y)
    # Rationalize G without subtracting 1.
    g = 2*x/(high*(1+y+high))
    return cap, u, norm, max(ZERO, charge), low, high, g


def direct(a, b, c, e, k):
    """a <= biggest slope <= b, c <= second <= e."""
    r, u, v, la, h, j, f = control(a, b, a, b)
    s, t, w, m, n, p, g = control(c, e, a, b)
    common = min(la/(1+b*e), m/(1+b*b))
    if f+g+min(common, D_LO/(v*w))*max(ZERO, a*c-u*t) >= 2*D_HI:
        return "excluded"
    coeff = min(common, floor_root(f*g)/(v*w))
    gain = coeff*max(ZERO, a-u*t/c) if c else ZERO
    ratio = min(P, s/c) if c else P
    second = 2/(p*(1+e+p)) - e*s/(n*(1+n)) - s*ratio/(floor_root(2)*n*n) + gain
    if a >= F(7,10):
        if h*second >= 1:
            return "large"
        return None

    first = 1/j - r/(floor_root(2)*h*h)
    limit = min(first, second)
    zl = k*(1-b)/(1+b*b)
    zh = k*(1-a)/(1+a*a)
    if min(zh*(e+r)-a, zh*(1+P)-1) > 0:
        return None
    cross = e*r/(e+r)

    def test(x, y, depth):
        # Direct bounds for each term on x <= q <= y without using convexity.
        top = ceil_root(1+y*y)
        lhs = (1+y*y)/(1+a*a) + (zh + cross*(b-x)/(1+a*a))**2
        rhs = limit + zl*(1-b + (1+b)*x/(1+top))/(j*top)
        if rhs >= 0 and lhs <= rhs*rhs:
            return 1
        if depth == 0:
            return 0
        mid = (x+y)/2
        left = test(x, mid, depth-1)
        if not left:
            return 0
        right = test(mid, y, depth-1)
        return left+right if right else 0

    pieces = test(zl*c, min(b, zh*(e+r)), 7)
    if pieces:
        counts["q intervals"] += pieces
        return "direct"
    return None


def split(a, b, c, e, k, depth=0):
    if c > b:
        return
    e = min(e, b)
    done = direct(a, b, c, e, k)
    if done:
        counts[done] += 1
        return
    assert depth < 10, (a, b, c, e, k)
    # Trisect both axes at once.
    for i in range(3):
        aa = a+i*(b-a)/3
        for j in range(3 if c < e else 1):
            cc = c+j*(e-c)/3
            split(aa, aa+(b-a)/3, cc, cc+(e-c)/3, k, depth+1)


def verify_boxes():
    for start, end, lo, hi, times in (
        (0, 25, 0, 25, 75), (25, 42, 0, 42, 100), (42, 50, 0, 50, 150),
        (50, 63, 0, 30, 100), (50, 63, 30, 63, 180), (63, 70, 0, 70, 100),
        (70, 100, 0, 100, 100)):
        split(*(F(v, 100) for v in (start, end, lo, hi, times)))
    print("independent scalar check", dict(sorted(counts.items())))


def internal_pivots():
    # Columns (1,-h,m,t),(-h,1,m,-t), scaled by 1/sigma_minus.
    a, r, h = F(6,17), F(100,4999), F(1,50)
    m, t = (1-h)*a, (1+h)*r
    sp, sm = (1-h)*F(19,17), (1+h)*F(5001,4999)
    n2 = 1+h*h+m*m+t*t
    dot = m*m-2*h-t*t
    assert n2+dot == sp*sp and n2-dot == sm*sm and sp > sm > 1
    assert dot/n2 == 1-sm*sm/n2 > 0  # sharp (3)
    cost = (1+h+m+t-(sp+sm)/2)/sm
    tangent = floor_root(n2-1)
    assert cost < tangent-tangent**3/3 < D_LO
    dlo = (1+h+m+t)/ceil_root(n2)-1
    dhi = (1+h+m+t)/floor_root(n2)-1
    assert cost-dhi >= dhi*dot/(2*n2)
    assert h+t <= min(H, P*m, (1-ceil_root(m))**2)
    # The comparison graph has lower rows (a,a),(r,-r).
    assert a-m == a*h and r+h*r == t
    u = H
    for _ in range(3):
        new = P*(a+a*u)
        assert new <= min(u, (1-ceil_root(a-a*u))**2)
        u = new
    assert h+t <= u
    left = a-a*u
    v2 = 1+(a+a*u)**2+u*u
    big = 1+a*a+u*u
    low = ((1-H-a)/ceil_root(v2) + a*left*(1+left)/ceil_root(big)**3
           - (1-a*a)*u/floor_root(2))
    high = ((1-H-a)/floor_root(v2) + a*left*(1+left)/floor_root(big)**3
            - (1-a*a)*u/ceil_root(2))
    graph_lo = (1+a+r)/ceil_root(1+a*a+r*r)-1
    graph_hi = (1+a+r)/floor_root(1+a*a+r*r)-1
    assert low > 0 and dlo >= graph_hi + high*h
    gap = a*a-u*u
    assert 0 < gap <= v2*dot/n2 + 2*(1+a*a)*h
    glo = (1+a)/ceil_root(1+a*a)-1
    ghi = (1+a)/floor_root(1+a*a)-1
    gain = min(low/(1+a*a), glo/v2)*gap
    assert 2*cost >= 2*graph_hi + min(high/(1+a*a), ghi/v2)*gap
    assert 2*D_LO > 2*ghi + min(high/(1+a*a), D_HI/v2)*gap
    # Compute the two-row nuclear charge by Frobenius norm plus determinant.
    q = (1-a)*(a+r)/(1+a*a)
    assert 0 < q < a
    slope = (a-q)/(1+a*q)
    invv2 = (1+slope*slope)/(1+a*slope)**2
    last = a*r*slope/(1+a*slope)
    norm2 = q*q+(a*a+r*r)*invv2+last*last + 2*(q*last+a*r*invv2)
    assert norm2 == (a+r)**2*(1+q*q)/(1+a*a)+(q+a*r*(a-q)/(1+a*a))**2
    price = (1+slope)/floor_root(1+slope*slope)-1
    assert price+ceil_root(norm2)+r <= 2*graph_lo + gain
    print("internal pivots", "effective slopes", a, "residual", r, "cost each", cost)


def other_pivot():
    # Normalize (1,a,u),(b,1,-t) by their common least singular value.
    a, b, u, t = F(1,5), F(1,500), F(1,500), F(9,20)
    x, y, z = 1+a*a+u*u, 1+b*b+t*t, a+b-u*t
    minimum = floor_root((x+y-ceil_root((x-y)**2+4*z*z))/2)
    assert minimum > 0
    # sqrt(Gram) = (Gram + sqrt(det) I) / sqrt(trace + 2 sqrt(det)).
    det = x*y-z*z
    norm = ceil_root(x+y+2*ceil_root(det))
    c1 = (1+a+u-(x+floor_root(det))/norm)/minimum
    c2 = (1+b+t-(y+floor_root(det))/norm)/minimum
    assert c1 < a-a**3/3 < D_LO and c2 < D_LO
    step = (a-u*t)/(1+t*t)
    tangent = ceil_root((a-step)**2 + (u+t*step)**2)/(1-b*step)
    bound = (a*(b+t)+u)/floor_root(1+(b+t)**2)
    assert tangent <= (a*(b+t)+u)/ceil_root(1+(b+t)**2) <= bound
    assert bound < (1+a+u)/ceil_root(x)-1 < F(2,5)
    print("secondary on another pivot", "subtraction", step)


if __name__ == "__main__":
    verify_boxes()
    internal_pivots()
    other_pivot()
