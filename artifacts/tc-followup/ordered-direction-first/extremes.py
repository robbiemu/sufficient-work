"""An exact test for all common or all opposite displacements.

Input Gram quantities are integers in one common unit. P,Q,T contain
the fixed visible parts. For the opposite case scale the second update
by three before use. D is the hidden squared difference (common) or
squared sum (opposite). Both visible vectors must be nonzero.
"""
from math import gcd


def sign(a):
    return int(a > 0) - int(a < 0)


def primitive(poly):
    a = list(poly)
    while a and not a[-1]:
        a.pop()
    if not a:
        return []
    d = gcd(*a)
    return [u//d for u in a]


def remainder(x, y):
    """Euclidean remainder up to a strictly positive factor."""
    a = x[:]
    while len(a) >= len(y):
        lead = a[-1]*sign(y[-1])
        off = len(a)-len(y)
        a = [u*abs(y[-1]) for u in a]
        for i, v in enumerate(y):
            a[i+off] -= lead*v
        a = primitive(a)
    return a


def sturm(x):
    assert len(x) > 1
    a = primitive(x)
    b = primitive(i*v for i, v in enumerate(a) if i)
    seq = [a, b]
    while len(b) > 1:
        c = [-u for u in remainder(a, b)]
        if not c:
            break
        seq.append(c)
        a, b = b, c
    return seq


def endpoint(x, side, square):
    """Sign at side*infinity or side*sqrt(n/d)."""
    if square is None:
        return sign(x[-1])*side**(len(x)-1)
    n, d = square
    assert n > 0 and d > 0
    e = (len(x)-1)//2
    a = sum(x[i]*n**(i//2)*d**(e-i//2) for i in range(0, len(x), 2))
    b = side*sum(x[i]*n**(i//2)*d**(e-i//2) for i in range(1, len(x), 2))
    if a*b >= 0:
        return sign(a+b)
    return sign(a)*sign(a*a*d-b*b*n)


def count(seq, square=None):
    """Count distinct real roots strictly between two non-root endpoints."""
    def changes(side):
        signs = [endpoint(x, side, square) for x in seq]
        assert signs[0] != 0
        signs = [x for x in signs if x]
        return sum(a != b for a, b in zip(signs, signs[1:]))
    return changes(-1) - changes(1)


def odd_roots(poly):
    n = 0
    factor = 1
    while len(poly) > 1:
        seq = sturm(poly)
        n += factor * count(seq)
        poly = seq[-1]
        factor = -factor
    return n


def accepts(a, b, c):
    return a > 0 and b > 0 and c > 0 and 25*c*c >= 16*a*b


def certificate(a, b, c, d, common):
    """True iff every displacement agrees with the proposed verdict common."""
    if (any(type(x) is not int for x in (a, b, c, d))
            or type(common) is not bool or a <= 0 or b <= 0
            or a*b < c*c or d < 0):
        raise ValueError('requires integral nondegenerate prefix Gram and squared gap')
    # Four times the two completed squared lengths and dot at a collinear shift.
    f = 1 if common else -1
    if d:
        ax, by, dot = 4*a+d, 4*b+d, 4*c-f*d
        t, r = d, 2*d
    else:
        ax, by, dot = 4*a, 4*b, 4*c
        t, r = 1, 0
    if common and dot < 0:
        return False
    if not common and dot <= 0:
        return True
    # X=ax+r*s+t*s^2, Y=by-r*s+t*s^2, Z=dot+f*t*s^2.
    poly = [25*dot*dot-16*ax*by, 16*r*(ax-by),
            50*f*dot*t-16*((ax+by)*t-r*r), 0, 9*t*t]
    if common:
        return odd_roots(poly) == 0
    return count(sturm(poly), (dot, t)) == 0
