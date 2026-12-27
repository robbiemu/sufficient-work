"""Independent exact arithmetic for the local ratio review. Run with assertions."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


def turn(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def margin(c, r):
    # Sign of B(c) - u via c = 2u/(1+u**2). Test c > r separately.
    z = (c-r)**2/(2*c*(c+r*r))
    assert 0 <= z < 1
    return 2*z-c*(1+z*z)


def endpoints(lo, hi, R, cut, R0):
    r, r0 = F(1, R), F(1, R0)
    assert r0 < lo
    signs = [margin(c, r0) for c in (lo, hi)]
    failed = margin(hi, F(1, R0-1))
    assert min(signs) > 0 > failed
    print("endpoint margins at", R0, *signs, "upper at", R0-1, failed)
    d = 1-(1-2*r)*(1-cut)
    z = (1-d*d)/2
    assert F(1, 3) < z < 1 and 2*z > hi*(1+z*z)
    D = 1-r-r/cut
    assert D > r*hi
    slope = r*hi+r*r*(1-hi*hi)/(2*D)
    assert slope < r0
    print("R", R, "low coefficient", 2*z, "D", D, "slope", slope, "room", r0-slope)


def gap(squared, target):
    # Return floor(10**15 * (sum of roots - target)) with a checked enclosure.
    scale = 10**32
    lower = -target
    for x in squared:
        k = isqrt(x.numerator*scale**2//x.denominator)
        assert F(k, scale)**2 <= x < F(k+1, scale)**2
        lower += F(k, scale)
    units = 10**15
    result = lower*units//1
    assert (lower+F(len(squared), scale))*units < result+1
    return result


def complete(c, s, C, S, R, other, sign, a=None):
    """Complete the tested row by its orthogonal mate and two complements."""
    assert c*c+s*s == C*C+S*S == 1 and 0 < c < 1 and 0 < C < 1
    f, g = turn(F(1, 10000))
    h = c*f+s*g
    X, Z = turn(other)
    Y = C*X+S*Z
    p = c/(f*h)
    q = 1-p
    assert 0 < p < 1 and f+h > 1+c
    if a is None:
        assert X == 1
        delta = C/R
        a = c*(1+delta)/(c+delta**2)
    b = a/R
    W = a*X*X+b*X*Y+b*S*Z*Z
    Q = p*(f*f+h*h+s*(1+c)+2*f*h)/(1+c+s)
    squares = [p*f*f+q*(a*X)**2, p*h*h+q*(b*Y)**2]
    local = gap(squares, Q+q*W)
    squares.extend([q*f*f+p*(a*X)**2, q*h*h+p*(b*Y)**2])
    complements = abs(g)+abs(s*f-c*g)+a*abs(Z)+b*abs(S*X-C*Z)
    total = gap(squares, 1+c+s+a+b*(C+S)-complements)
    assert sign*local > 0 and total > 0
    print("R", R, "cosines", c, C, "row", local, "sum", total)


def witnesses():
    print("gaps rounded down in units of 1e-15")
    for c, s, R, n in [(F(3, 5), F(4, 5), 7, 16),
                       (F(40664, 57305), F(40377, 57305), 13, 36)]:
        lo, hi = (F(1, 5), F(3, 5)) if R == 7 else (F(1, 10), F(71, 100))
        assert lo <= c <= hi
        for j, sign in ((R-1, -1), (R, 1)):
            complete(c, s, c, s, j, F(1, n), sign, F(21, 20))
        # Free other angle. Use a rational direction close to coincident lines.
        C, S = turn(F(1, 1000))
        complete(c, s, C, S, 9 if R == 7 else 16, F(0), -1)
    c, s = F(40, 401), F(399, 401)
    C, S = F(3, 5), F(4, 5)
    r = c/C
    assert c < r < F(1, 3) and margin(c, r) > 0
    complete(c, s, C, S, 1/r, F(0), -1)
    complete(S, C, C, S, 1000, F(0), -1)


def nonparallel():
    count = 0
    for R, c, s, f, h in [(10, F(20, 101), F(99, 101), F(4, 5), F(7, 10)),
                          (7, F(3, 5), F(4, 5), F(9, 10), F(21, 25)),
                          (13, F(20, 29), F(21, 29), F(9, 10), F(21, 25))]:
        assert c*c+s*s == 1 and 0 < f < 1 and 0 < h < 1
        r0 = F(1, 17 if R == 13 else 10)
        assert c > r0 and margin(c, r0) >= 0
        assert ((c-r0)/(c+r0*r0) < F(1, 2)) == (R == 10)
        # Strict Gram determinant gives a pair of nonparallel coefficient vectors.
        assert abs(f*f+h*h-s*s) < 2*c*f*h and f+h > 1+c
        C, S = turn(F(1, 1000)) if R == 10 else (c, s)
        p0 = c/(f*h)
        assert 0 < p0 < 1
        for p in (p0/2, p0, (1+p0)/2):
            q = 1-p
            Q = (p*(f*f+h*h+s*(1+c))+2*min(c, p*f*h))/(1+c+s)
            for t in (F(10, 11), F(3, 4), F(1, 20)):
                X, Z = turn(t)
                a, b = 1/X, 1/(R*X)
                for Y in (C*X+S*Z, C*X-S*Z):
                    W = a*X*X+b*(X*Y+S*Z*Z)
                    for xi, eta in ((f, h), (h, f)):
                        squares = [p*xi*xi+q*(a*X)**2, p*eta*eta+q*(b*Y)**2]
                        assert gap(squares, Q+q*W) > 0
                        count += 1
    print(count, "strict rows with two nonparallel tied coefficient vectors")


def contacts(R, c, s, C, S):
    """Count priced contacts with two tied planes and both orders outside."""
    r = F(1, R)
    assert c*c+s*s == C*C+S*S == 1
    planes = [(r, r, c, s)]*2 + [(F(1), r, c, s), (r*r/2, r/2, C, S)]
    costs = []
    for choices in product((1, 2), repeat=4):
        losses = []
        for task in (2, 1):
            distortion = floor = F(0)
            for align, plane in zip(choices, planes):
                scale = plane[task-1]
                x, y = plane[2:]
                means = [scale] if task == align else [scale*x, (-1)**task*scale*y]
                # Adjacent signed draws have second moment equal to absolute mean.
                distortion += sum(abs(u)-u*u for u in means)
                floor += scale-scale*scale
            losses.append(distortion-floor)
        costs.append(tuple(losses))
    u, v = r*(c+s-1), r*(C+S-1)/2
    vertices = [(0, (R+2)*u+r*v)] + [(i*u, (3-i)*u+r*v) for i in (1, 2, 3)]
    vertices.append((3*u+v, 0))
    for price, contacts_at_price in [(R, vertices[:2]), (1, vertices[1:4]), (r, vertices[3:])]:
        bound = sum(min(a, price*b)*(x+y-1) for a, b, x, y in planes)
        assert all(y+price*x >= bound for x, y in costs)
        assert sorted({(x, y) for x, y in costs if y+price*x == bound}) == contacts_at_price
    B, E = ((a+b)/2 for a, b in zip(vertices[1], vertices[2]))
    assert E+B == 3*u+r*v and (B, E) not in costs
    print("R", R, "16 assignments, distinct contacts 2 3 2, tied midpoint", B, E)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    endpoints(F(1, 5), F(3, 5), 7, F(2, 5), 10)
    endpoints(F(1, 10), F(71, 100), 13, F(1, 4), 17)
    witnesses()
    nonparallel()
    contacts(7, F(3, 5), F(4, 5), F(7, 25), F(24, 25))
    contacts(13, F(20, 29), F(21, 29), F(11, 61), F(60, 61))
