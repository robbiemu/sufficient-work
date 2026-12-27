"""Exact tangent, contact and strict mixed-frame checks for README.md."""
from fractions import Fraction as F
from math import isqrt
from random import Random


def circle(n):
    t = F(n, 64)
    return 2*t/(1+t*t), (1-t*t)/(1+t*t)


def tangent():
    count = 0
    for i in range(64):
        x, r = circle(i)
        hp = -1/(2*r*(1+r)**2)
        for j in range(65):
            y, s = circle(j)
            bracket = 1+y*(s/(1+s)-r/(1+r))
            gap = 1+2*x*hp*(y*y-x*x)-bracket**2
            certificate = 2*(s-r)*(x-y)+(s-r)**2*(x/r+(2*y-1+s)/(1+s))
            assert (1+r)**2*gap == certificate >= 0
            assert (gap == 0) == (i == j)
            count += 1
    print("tangent identities and signs", count)


ANGLES = [(F(c, d), F(s, d)) for c, s, d in
          [(3, 4, 5), (3, 4, 5), (5, 12, 13), (7, 24, 25)]]
A = [F(3, 4), F(3, 4), F(1), F(1, 4)]
B = [F(1, 2), F(1, 2), F(1, 4), F(1)]
W = [c+s-1 for c, s in ANGLES]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def basis(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def frame_ok(rows):
    assert [[dot(x, y) for y in rows] for x in rows] == basis(len(rows))


def combine(x, y, c, s):
    return [c*a+s*b for a, b in zip(x, y, strict=True)]


def pairs(axis):
    u, n = axis[:8:2], axis[1:8:2]
    v = [combine(x, y, c, s) for x, y, (c, s) in zip(u, n, ANGLES)]
    m = [combine(x, y, s, -c) for x, y, (c, s) in zip(u, n, ANGLES)]
    frame_ok(u+n)
    frame_ok(v+m)
    return u, n, v, m


def excess(left, scales, right):
    frame_ok(left)
    frame_ok(right)
    assert len(scales) == len(left) == len(right)
    rows = [[dot([a*t for a, t in zip(scales, x)], y)
             for y in zip(*right)] for x in zip(*left)]
    return sum(abs(x) for row in rows for x in row)-sum(scales)


def root(x, upper):
    a, b = isqrt(x.numerator), isqrt(x.denominator)
    if a*a == x.numerator and b*b == x.denominator:
        return F(a, b)
    d = 1 << 96
    k = isqrt(x.numerator*d*d // x.denominator)
    return F(k+int(upper), d)


def charges(u, n, upper):
    result = []
    for x, y in zip(u, n):
        t = [a*a+b*b for a, b in zip(x, y)]
        assert sum(t) == 2
        result.append(sum((abs(a)+abs(b))*root(z, upper)-z
                          for a, b, z in zip(x, y, t))/2)
    return result


def contact():
    u, n, v, m = pairs(basis(8))
    c, s = F(3, 5), F(4, 5)
    axes = [combine(row[0], row[1], c, s) for row in (u, n)]
    axes += [combine(row[0], row[1], -s, c) for row in (v, m)]
    axes += [u[2], n[2], v[3], m[3]]
    frame_ok(axes)
    u, n, v, m = pairs(list(zip(*axes)))
    right = [[c, -s, F(0), F(0)], [s, c, F(0), F(0)]]+basis(4)[2:]
    first, second = excess(u, A, right), excess(v, B, right)
    delta = [sum(a*a for a, b in zip(x, y) if not b) for x, y in zip(u, n)]
    assert delta == [F(9, 25), F(16, 25), 1, 0]
    for upper in (False, True):
        assert charges(u, n, upper) == [(1-t)*w for t, w in zip(delta, W)]
        assert charges(v, m, upper) == [t*w for t, w in zip(delta, W)]
    assert (second, first) == (F(18, 65), F(9, 25))
    print("fractional masses", *delta)
    print("contact in second, first order", second, first)

    costs = []
    for mask in range(16):
        x = sum(b*w for i, (b, w) in enumerate(zip(B, W)) if mask >> i & 1)
        y = sum(a*w for i, (a, w) in enumerate(zip(A, W)) if not mask >> i & 1)
        costs.append((x, y))
    supported = set()
    for price in {a/b for a, b in zip(A, B)}:
        target = dot(W, [min(a, price*b) for a, b in zip(A, B)])
        assert min(y+price*x for x, y in costs) == target
        supported.update((x, y) for x, y in costs if y+price*x == target)
    points = sorted(supported)
    assert points == [(0, F(629, 650)), (F(1, 13), F(33, 50)), (second, first),
                      (F(31, 65), F(3, 50)), (F(233, 325), 0)]
    mid = tuple((x+y)/2 for x, y in zip(points[1], points[2]))
    assert mid == (F(23, 130), F(51, 100)) and mid not in supported
    print("supported", " ".join(f"({x},{y})" for x, y in points))
    print("midpoint outside contacts", *mid)


def reflect(n, rng):
    q = [F(rng.randint(1, 30)) for _ in range(n)]
    return [combine(x, q, 1, -2*t/dot(q, q)) for t, x in zip(q, basis(n))]


def mixed():
    rng = Random(20261226)
    for _ in range(24):
        # Four more common eigenlines, active on both, first, second and neither.
        axis = reflect(12, rng)
        frame_ok(axis)
        u, n, v, m = pairs(axis)
        a, b = [[F(rng.randint(1, 64), 64) for _ in range(6)] for _ in range(2)]
        e1 = excess(u+[axis[8], axis[9]], a, reflect(7, rng)[:6])
        e2 = excess(v+[axis[8], axis[10]], b, reflect(8, rng)[:6])
        # Upper endpoints certify (1), lower endpoints certify (4).
        assert e1 > dot(a[:4], charges(u, n, True))
        assert e2 > dot(b[:4], charges(v, m, True))
        for x, y, w in zip(charges(u, n, False), charges(v, m, False), W):
            assert x+y > w
        assert e1+e2 > dot(W, [min(x, y) for x, y in zip(a[:4], b[:4])])
    print("strict mixed frames with commuting remainder and private widths 7, 8", 24)


if __name__ == "__main__":
    tangent()
    contact()
    mixed()
