"""Rational checks of the layer inequalities, constants, and a four-plane polygon."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt

THETA = F(3, 5)
DELTA = F(1, 500)
ONE = F(1)
CS = ((F(3, 5), F(4, 5)), (F(7, 25), F(24, 25)),
      (F(4, 5), F(3, 5)), (F(24, 25), F(7, 25)))
W = tuple(c + s - 1 for c, s in CS)
A = (ONE, F(3, 4), F(1, 2), F(1, 4))
B = (F(501, 1000), F(1, 2)) * 2


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def frame(n, rotations, width=4):
    rows = [tuple(F(i == j) for i in range(n)) for j in range(n)]
    for i, j, t in rotations:
        c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        x, y = rows[i], rows[j]
        rows[i] = tuple(c*a+s*b for a, b in zip(x, y))
        rows[j] = tuple(c*b-s*a for a, b in zip(x, y))
    assert all(dot(x, y) == (i == j) for i, x in enumerate(rows)
               for j, y in enumerate(rows))
    return [row[:width] for row in rows]


def form(x, a, y):
    return [tuple(sum(u*t*v for u, t, v in zip(row, a, col, strict=True))
                  for col in y) for row in x]


def absolute_sum(matrix):
    return sum(abs(v) for row in matrix for v in row)


def root_up(x):
    a, b = isqrt(x.numerator), isqrt(x.denominator)
    if a*a == x.numerator and b*b == x.denominator:
        return F(a, b)
    q = 10**16
    k = isqrt(x.numerator*q*q//x.denominator)
    return F(k + (k*k != x*q*q), q)


def exceeds(t2, r2, gap, allow_equal=False):
    """Exact comparison of theta*t + (1-theta)*r with a rational gap."""
    if gap < 0:
        return True
    a, b = THETA**2*t2, (1-THETA)**2*r2
    c = gap**2-a-b
    return c < 0 or 4*a*b > c*c or (allow_equal and 4*a*b == c*c)


def constants():
    u, v, z = map(root_up, (F(2), F(3), F(34)))
    assert THETA*(2-z/3)/10 > F(3, 1000) > u/500
    assert (1-THETA)*(2-v-5*(u-1)/8) > F(3, 1000)
    assert (1-THETA)*(1-5*(u-1)/8-u/4) > THETA/5
    c = (1+DELTA)**2-1
    assert (2/u-1)*(2+DELTA)/(1+DELTA)*(1-4*c)/(1+4*c) > F(4, 5)
    assert 16*u < 23 and u/2 < F(708, 1000)
    assert (1-25*DELTA)*F(4, 5) > F(708, 1000)+23*DELTA
    print("constant margins verified at", DELTA)


def pivots(a, b, left, right, counts):
    u = [row[:4] for row in left]
    d = [tuple(W[i]*row[i]+(c-s)*row[4+i] for i, (c, s) in enumerate(CS))
         for row in left]
    g = form([tuple(x+y for x, y in zip(p, q)) for p, q in zip(u, d)], [ONE]*4, right)
    m = form(u, a, right)
    low, high = min(b), max(b)
    charge = F(0)
    rows, cols = set(), set()
    for j, k in product(range(len(g)), range(len(right))):
        if abs(g[j][k]) <= 1:
            continue
        assert j not in rows and k not in cols
        rows.add(j)
        cols.add(k)
        sign = 1 if g[j][k] > 0 else -1
        pivot = sign*m[j][k]
        alpha = right[k]
        x = [row[k] if i != j else F(0) for i, row in enumerate(m)]
        y = [sign*t if i != k else F(0) for i, t in enumerate(m[j])]
        t2, r2 = dot(x, x), dot(y, y)
        duration = low
        if pivot <= low:
            counts["small"] += 1
        elif not exceeds(t2, r2, pivot-low, allow_equal=True) and (t2 or r2):
            duration = min(pivot, high)
            counts["near" if 10*low > 9*pivot else "far"] += 1
        elif t2 or r2:
            counts["direct"] += 1
        else:
            counts["isolated"] += 1
            duration = min(pivot, high)
        p = sign*dot(u[j], alpha)
        local = duration*(p-1)+sign*sum(min(bi, duration)*ai*di
                                       for ai, bi, di in zip(alpha, b, d[j]))
        charge += local
        if pivot <= low:
            assert local >= abs(g[j][k])*pivot-abs(pivot)
            continue
        credit = sum(ai*ai*max(0, s-h)*w for ai, s, h, w in zip(alpha, a, b, W))
        request = pivot*(abs(g[j][k])-1)-local-credit
        request += THETA*dot(x, [row[k] for row in g])+(1-THETA)*sign*dot(y, g[j])
        assert exceeds(t2, r2, request) if t2 or r2 else request == 0
    assert absolute_sum(m)-sum(a)+charge >= sum(min(s, h)*w for s, h, w in zip(a, b, W))
    counts["matrices"] += 1


def pivot_tests():
    counts = Counter()
    for t, s, r, scales, levels in product(
        (F(0), F(1, 10000), F(1, 10), F(1, 2)),
        (F(0), F(1, 1000), F(-1, 6)),
        (F(0), F(1, 12000), F(1, 6)),
        ((1+DELTA, 1+DELTA/2, F(1, 4), F(6, 5)), (F(7, 4), F(4, 3), ONE, F(4))),
        ((1+DELTA, ONE)*2, (ONE, 1+DELTA/2, 1+DELTA, 1+DELTA/4))):
        left = frame(9, [(0, 1, t), (2, 6, s), (3, 8, t), (0, 5, r)], width=8)
        right = frame(5, [(0, 1, s), (2, 4, r), (0, 3, ONE)])
        pivots(scales, levels, left, right, counts)
    assert all(counts[key] for key in ("small", "direct", "near", "far", "isolated"))
    print(*sorted(counts.items()))


def cut_cost_up(v):
    """Upper bound every coordinate cut on the two high columns."""
    def trace_sqrt(a, b, c):
        return root_up(a+c+2*root_up(a*c-b*b))
    best = F(0)
    for bits in product((0, 1), repeat=len(v)):
        selected = [row for bit, row in zip(bits, v) if bit]
        a = sum((row[0]**2 for row in selected), F(0))
        b = sum((row[0]*row[2] for row in selected), F(0))
        c = sum((row[2]**2 for row in selected), F(0))
        best = max(best, trace_sqrt(a, b, c)+trace_sqrt(1-a, -b, 1-c)-2)
    return best


def omega_up(q):
    """Traceless symmetric blocks of size two and three have nuclear norm twice op."""
    assert all(q[i][j] == 0 for i in (0, 1, 4) for j in (2, 3))
    a, b, c = q[0][1], q[0][4], q[1][4]
    lo, hi = F(0), abs(a)+abs(b)+abs(c)
    for _ in range(48):
        x = (lo+hi)/2
        if x >= max(abs(a), abs(b), abs(c)) and x**3-x*(a*a+b*b+c*c) >= abs(2*a*b*c):
            hi = x  # Both signs pass the principal minor tests.
        else:
            lo = x
    return 2*(hi+abs(q[2][3]))


def partner_tests():
    count = kernels = 0
    choices = (F(0), F(1, 8000), F(1, 3))
    for t, u in product(choices, repeat=2):
        v = frame(6, [(0, 1, t), (0, 4, u), (2, 5, t), (1, 5, t)])
        d = sum(root_up(dot(row, row)) for row in v)-4
        cut = cut_cost_up(v)
        for s, r in product(choices, repeat=2):
            right = frame(5, [(0, 1, s), (1, 4, r), (2, 3, s)])
            q = form(right, (1, 0, 1, 0), right)
            omega = omega_up(q)
            n = form(v, (1+DELTA, ONE)*2, right)
            extra = absolute_sum(n)-sum(root_up(dot(row, row)) for row in n)
            assert extra >= F(4, 5)*DELTA*omega
            assert absolute_sum(n)-(4+2*DELTA) >= d+DELTA*cut
            count += 1
            kernels += int(q[0][4] != 0)
    print("partner matrices", count, "with a nonzero high projection across axes 1 and 5", kernels)


def examples():
    alpha = (F(3, 5), F(4, 5))
    g = dot(alpha, (F(1, 3), F(4, 3)))
    charge = min(g-1, alpha[0]**2*W[0])
    layer = dot(alpha, (F(1, 3), F(2, 3)*sum(CS[0])))
    assert (g, charge, layer) == (F(19, 15), F(18, 125), F(71, 75))
    print("full dual", g, "unpaid pointwise charge", charge, "upper layer entry", layer)

    def cost(bits):
        return (sum(a*w*b for a, w, b in zip(B, W, bits)),
                sum(a*w*(1-b) for a, w, b in zip(A, W, bits)))
    points = [cost(bits) for bits in product((0, 1), repeat=4)]
    vertices = [cost((1,)*k+(0,)*(4-k)) for k in range(5)]
    assert [(10000*x, 10000*y) for x, y in vertices] == [
        (0, 8400), (2004, 4400), (3204, 2600), (5208, 600), (6408, 0)]
    for i, price in enumerate(a/b for a, b in zip(A, B)):
        bound = sum(w*min(a, price*b) for w, a, b in zip(W, A, B))
        assert min(price*x+y for x, y in points) == bound
        assert {(x, y) for x, y in points if price*x+y == bound} == set(vertices[i:i+2])
    midpoint = tuple((a+b)/2 for a, b in zip(*vertices[1:3]))
    assert midpoint == (F(2604, 10000), F(35, 100)) and midpoint not in points
    print("vertices", [(str(x), str(y)) for x, y in vertices])
    print("second midpoint", *midpoint)


if __name__ == "__main__":
    assert __debug__
    constants()
    pivot_tests()
    partner_tests()
    examples()
