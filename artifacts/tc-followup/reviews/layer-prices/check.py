"""Independent rational checks of layer pivots, a kernel and tied contacts."""

from fractions import Fraction as F
from itertools import product


def circle(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def pivot(tilt):
    # Coordinates relative to u_i and the perpendiculars in the three planes.
    # On the right the fourth basis vector is in the kernel.
    c = (F(99, 101), F(3, 5), F(7, 25))
    s = (F(20, 101), F(4, 5), F(24, 25))
    w = tuple(x+y-1 for x, y in zip(c, s))
    z = tuple(y-x for x, y in zip(c, s))
    assert all(x*x+y*y == 1 for x, y in zip(c, s))
    u, v = circle(F(1, 2100))
    h, k = circle(F(1, 40000))
    j, l = circle(tilt)
    x, y, r = F(48, 65), F(36, 65), F(5, 13)
    beta = (u*x+v*y, u*y-v*x, r)
    e = (h*x, h*y, h*r, k)
    f = tuple(j*b for b in beta) + (0, l, 0)
    assert dot(e, e) == dot(f, f) == 1
    I = range(3)
    b = tuple(beta[i]/(j*e[i]) for i in I)
    assert b[1] < 1 < b[2] < b[0] <= F(501, 500)*b[1]
    # Both priced lists equal b. The credit vanishes and the duration is one.
    me = tuple(e[i]*b[i] for i in I) + (0, 0, 0)
    mf = tuple(f[i]*b[i] for i in I) + (0,)
    assert dot(f, me) == dot(e, mf) == 1
    ge = tuple((1+w[i])*e[i] for i in I) + tuple(z[i]*e[i] for i in I)
    gf = tuple((1+w[i])*f[i]+z[i]*f[3+i] for i in I) + (0,)
    g = dot(f, ge)
    assert g == dot(e, gf) and g > 1
    t = abs(l/j)
    r_lo, r_hi = F(1758, 10**6), F(1759, 10**6)
    assert t*t == dot(me, me)-1
    assert r_lo**2 < dot(mf, mf)-1 < r_hi**2
    assert (3*t+2*r_hi)/5 < 1-b[1] < F(1, 10)
    p = dot(e[:3], f[:3])
    integral = p-1 + sum(min(1, b[i])*e[i]*(gf[i]-f[i]) for i in I)
    deficit = g-1-integral
    column = F(3, 5)*(t-dot(me, ge)+g)
    row_lower = F(2, 5)*(r_lo-dot(mf, gf)+g)
    assert 0 <= column < F(27, 10**6)
    assert F(155, 10**6) < deficit < F(156, 10**6)
    assert row_lower > F(770, 10**6)
    assert tilt or column == 0


def kernel():
    x, y = F(3, 5), F(4, 5)
    c, s = circle(F(1, 32))
    d = 1/c-1
    q, r = (x*c, y*c, -s), (-y, x, 0)
    assert dot(q, q) == dot(r, r) == 1 and dot(q, r) == 0
    assert 0 < d < F(1, 500)
    rows = [tuple((1+d)*u*h+v*l for h, l in zip(q, r))
            for u, v in [(x, -y), (y, x)]]
    assert rows == [(1, 0, -x*s/c), (0, 1, -y*s/c)]
    assert q[0]*q[1]+r[0]*r[1] == -(2*d+d*d)*q[0]*q[1] != 0
    a, b = (dot(row, row) for row in rows)
    # Bracket sqrt(a)+sqrt(b) by squaring positive quantities twice.
    lo, hi = 2+d, 2+d+F(1, 10**6)
    assert 0 < lo**2-a-b < hi**2-a-b
    assert (lo**2-a-b)**2 < 4*a*b < (hi**2-a-b)**2
    charge = d*(x+y-1)
    excess = sum(abs(t) for row in rows for t in row)-lo
    assert F(1, 10**6) < charge < excess
    print("kernel cancellation, required charge", charge, "entrywise excess", excess)


def contacts():
    a = tuple(F(x, 1000) for x in (750, 501, 501, 500, 250))
    b = tuple(F(x, 1000) for x in (501, 501, 501, 500, 500))
    angles = ((7, 24, 25), (3, 4, 5), (3, 4, 5), (4, 3, 5), (20, 21, 29))
    assert all(x*x+y*y == z*z for x, y, z in angles)
    w = tuple(F(x+y-z, z) for x, y, z in angles)
    prices = {x/y for x, y in zip(a, b)}
    costs = []
    for bits in product((0, 1), repeat=5):
        costs.append((sum(x*y*t for x, y, t in zip(b, w, bits)),
                      sum(x*y*(1-t) for x, y, t in zip(a, w, bits))))
    for p in prices:
        optimum = min(p*x+y for x, y in costs)
        assert optimum == sum(min(x, p*y)*z for x, y, z in zip(a, b, w))
    price = min(x+y for x, y in costs)
    assert sum(x+y == price for x, y in costs) == 8
    spends = sorted({x for x, y in costs if x+y == price})
    assert [x*100000 for x in spends] == [12024, 32024, 32064, 52064, 52104, 72104]
    mid = (spends[1]+spends[2])/2
    assert (mid, price-mid) not in costs
    print("unit price, second excesses", *(str(x) for x in spends))
    print("midpoint", mid, price-mid)


if __name__ == "__main__":
    assert __debug__
    for sign in (-1, 0, 1):
        pivot(F(sign, 50000))
    print("three levels, all three pivots require the row share in (4)")
    kernel()
    contacts()
