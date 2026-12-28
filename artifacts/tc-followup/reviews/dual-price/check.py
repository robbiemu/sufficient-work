"""Deterministic rational checks of the two dual arguments, Python 3.11."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


def root(x, upper=False):
    """Enclose a nonnegative rational, keeping exact roots exact."""
    x = F(x)
    n, d = x.numerator, x.denominator
    a, b = isqrt(n), isqrt(d)
    if a * a == n and b * b == d:
        return F(a, b)
    scale = 2**80
    k = isqrt((n * scale**2) // d)
    assert k * k * d < n * scale**2 < (k + 1)**2 * d
    return F(k + int(upper), scale)


def arc(k, n=8):
    return F(n * n - k * k, n * n + k * k), F(2 * n * k, n * n + k * k)


def scalar_dual():
    tests = []
    for k in range(9):
        c, s = arc(k)
        r = 1 / (c + s)
        z = c * r
        assert r**2 == z**2 + (1-z)**2
        x, y = (c-s)/2, (c+s)/2
        assert x*x + y*y == F(1, 2)
        h = (1-y)/2
        assert (z-F(1, 2))*x + (1-r)/2 == h
        tests.append((z, r, x, h))
        # P projects onto (c,s), X = ((x,y),(y,-x)).
        dual = x*(c*c-s*s) + 2*y*c*s - 2*h
        # Z = diag(z,1-z). Divide the traceless nuclear norm by sqrt(2).
        price = root(2*((c*c-z)**2 + (c*s)**2)) + r - 1
        assert dual == price == c+s-1
    for x in (F(-7, 10), F(7, 10)):
        tests.append((F(x > 0), F(1), x, abs(x)/2))
    for (_, _, x, h), (z, r, _, _) in product(tests, repeat=2):
        assert (z-F(1, 2))*x + (1-r)/2 <= h
    print("Scalar dual comparisons", len(tests)**2, "and exact tilted lines", 9)


def old_examples():
    p, total = F(0), F(0)
    n = 10**14
    scales = (65536, 4096, 256, 16, 1)
    for a, b in zip(scales, scales[1:] + (0,), strict=True):
        p += F(1, 4*n*a*a)
        total += n*(a-b)*(root(p) + root(1-p)-1)/2
    assert n*p < 1
    charge = 5_000_000*root(5, True) + 5*root(sum(a*a for a in scales), True)
    assert total > 11_893_652 > 11_508_662 > charge
    assert sum(scales)/root(2) < 10**7 < 5_000_000*root(5)-sum(scales)
    two = root(2)
    gap = 4*(root(1+two/2)-1) + 2*two - 4
    assert gap > F(54, 1000)
    a, b = root(5), root(5, True)
    old = 4+3*root(71, True)-35*two/2
    new = (a + (root(1+2/b)-1)/2
           + 3*(root((5-b)/10)+root(35+(5+a)/10)-6)
           + 3*(a-1)*(root(35)-5)/2)
    assert new-old > F(1101, 1000)
    z = F(1, 3)
    assert (1+z)*z == (1-z)**2
    k_old = (a-1)/2
    k_new = root((F(5, 4)-1/b)/2, True) + (1/two-1)/2
    gain = b+k_new+(b-1)/(2*two)-two*(1+k_old)
    assert gain < F(872, 1000)
    print("Rank-five separation, triangular overcharge and both append estimates pass")


def frame(rows, cols, rotations):
    out = [[F(i == j) for j in range(cols)] for i in range(rows)]
    for a, b, k in rotations:
        c, s = arc(k)
        first, second = out[a], out[b]
        out[a] = [c*x+s*y for x, y in zip(first, second, strict=True)]
        out[b] = [c*y-s*x for x, y in zip(first, second, strict=True)]
    for j, k in product(range(cols), repeat=2):
        assert sum(row[j]*row[k] for row in out) == (j == k)
    return out


def block_cost(v, rows, upper):
    # F(P,P_J) from the two by two compression V^T P_J V.
    a = sum(v[j][0]**2 for j in rows)
    b = sum(v[j][1]**2 for j in rows)
    c = sum(v[j][0]*v[j][1] for j in rows)
    e = root(a+b+2*root(a*b-c*c, upper), upper)
    f = root(2-a-b+2*root((1-a)*(1-b)-c*c, upper), upper)
    return e+f-2


def matching():
    matched = strict = 0
    pairs = [(F(3, 5), F(4, 5)), (F(12, 13), F(5, 13))]
    a = (F(1), F(1, 4))
    # Rectangular products, including overlap across the two planes.
    for t in range(64):
        out = frame(5, 4, [(0, 2, -t % 9), (1, 3, -(t % 8)),
                           (0, 1, t % 5), (2, 4, t % 4), (0, 3, -(t % 6))])
        v, l = [z[:2] for z in out], [z[2:] for z in out]
        private = frame(3, 2, [(0, 1, t % 7), (0, 2, -(t % 3))])
        m, g = {}, {}
        for i, j in product(range(5), range(3)):
            m[i, j] = sum(a[k]*(c*v[i][k]+s*l[i][k])*private[j][k]
                          for k, (c, s) in enumerate(pairs))
            g[i, j] = sum((v[i][k]+l[i][k])*private[j][k] for k in range(2))
        dual = sum(m[q]*g[q] for q in m)
        assert dual == sum(z*(c+s) for z, (c, s) in zip(a, pairs, strict=True))
        big = [(i, j) for (i, j), x in g.items() if abs(x) > 1]
        indices = {i for i, _ in big}
        assert len(indices) == len(big) == len({j for _, j in big})
        residual = sum(abs(g[q])-1 for q in big)
        gap = dual-sum(map(abs, m.values()))
        assert gap <= max(map(abs, m.values()))*residual
        assert max(map(abs, m.values())) <= max(a)
        assert residual <= block_cost(v, indices, False)
        d = sum(root(sum(x*x for x in row)) for row in v)-2
        for bits in product(range(2), repeat=5):
            rows = [i for i, bit in enumerate(bits) if bit]
            assert block_cost(v, rows, True) <= d
        assert residual <= d
        matched += int(bool(big))
        strict += int(residual < d)
    assert 0 < matched < 64 and strict > 0
    print("Rectangular frames", 64, "with exceptional entries", matched,
          "with strict row bound", strict)
    print("Coordinate splits checked", 64*32)
    # M=(e1,e2/4) and P onto (4e1+3e3)/5.
    assert F(4, 5)+F(3, 5)+F(1, 4)-(1+F(1, 4)) == F(2, 5)


def rounded_loss(entries):
    return sum((1-abs(t))*t**2 + abs(t)*(1-abs(t))**2 for t in entries)


def polygon():
    a = (F(1), F(1), F(3, 4), F(3, 4))
    b = (F(4, 5), F(4, 5), F(1), F(1))
    pairs = [(F(3, 5), F(4, 5)), (F(12, 13), F(5, 13)),
             (F(7, 25), F(24, 25)), (F(20, 29), F(21, 29))]
    assert all(c*c+s*s == 1 for c, s in pairs)
    w = [c+s-1 for c, s in pairs]
    floors = [sum(x-x*x for x in row) for row in (a, b)]
    assert floors == [F(3, 8), F(8, 25)]
    points = set()
    for mask in product(range(2), repeat=4):
        p, q = [], []
        for i, (c, s) in enumerate(pairs):
            p.extend([a[i]] if mask[i] else [c*a[i], s*a[i]])
            q.extend([b[i]*c, b[i]*s] if mask[i] else [b[i]])
        points.add((rounded_loss(q)-floors[1], rounded_loss(p)-floors[0]))
    hull = []
    for x, y in sorted(points):
        while len(hull) >= 2:
            (u, v), (r, s) = hull[-2:]
            if (r-u)*(y-s) > (s-v)*(x-r):
                break
            hull.pop()
        hull.append((x, y))
    u, v = sum(w[:2]), sum(w[2:])
    assert (u, v) == (F(46, 65), F(474, 725))
    assert hull == [(0, u+3*v/4), (4*u/5, 3*v/4), (4*u/5+v, 0)]
    middle = tuple((p+q)/2 for p, q in zip(*hull[:2], strict=True))
    assert middle[0] == 2*u/5 and middle not in points
    for price in (F(5, 4), F(3, 4)):
        target = sum(min(x, price*y)*f for x, y, f in zip(a, b, w, strict=True))
        assert min(y+price*x for x, y in points) == target
        assert sum(y+price*x == target for x, y in points) == 4
    print("Whole-plane points", len(points), "with hull", *[f"({x},{y})" for x, y in hull])
    print("First midpoint outside the assignment set", *middle)


if __name__ == "__main__":
    assert __debug__
    scalar_dual()
    old_examples()
    matching()
    polygon()
