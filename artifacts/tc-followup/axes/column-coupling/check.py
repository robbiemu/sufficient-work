"""Rational checks for the two tails, a failed scalar step and three switch prices."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt

THETA = F(3, 5)
SCALES = (F(40, 63), F(1, 2), F(1, 4))
CS = ((F(99, 101), F(20, 101)), (F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)))
CHARGES = tuple(c + s - 1 for c, s in CS)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def add(x, y, multiplier=1):
    return tuple(a + multiplier*b for a, b in zip(x, y, strict=True))


def apply(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def diag_form(left, values, right):
    return tuple(tuple(sum(l * a * r for l, a, r in zip(x, values, y, strict=True))
                       for y in right) for x in left)


def frame(size, rotations):
    rows = [tuple(F(i == j) for i in range(size)) for j in range(size)]
    for i, j, t in rotations:
        c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        old_i, old_j = rows[i], rows[j]
        rows[i] = tuple(c*x+s*y for x, y in zip(old_i, old_j))
        rows[j] = tuple(c*y-s*x for x, y in zip(old_i, old_j))
    assert all(dot(x, y) == (i == j) for i, x in enumerate(rows)
               for j, y in enumerate(rows))
    return rows


def root_lower(v):
    a, b = isqrt(v.numerator), isqrt(v.denominator)
    if a*a == v.numerator and b*b == v.denominator:
        return F(a, b)
    return F(isqrt(v.numerator*10**24//v.denominator), 10**12)


def exceeds(x2, y2, threshold):
    """Test theta sqrt(x2) + (1-theta) sqrt(y2) > threshold exactly."""
    if threshold < 0:
        return True
    a, b = THETA**2*x2, (1-THETA)**2*y2
    c = threshold**2 - a - b
    return c < 0 or 4*a*b > c*c


def run_case(a, left, right, counts, example=False):
    n = len(a)
    u = [row[:n] for row in left]
    r = [row[:n] for row in right]
    v = [tuple(c*row[i]+s*row[n+i] for i, (c, s) in enumerate(CS)) for row in left]
    z = [tuple(s*row[i]-c*row[n+i] for i, (c, s) in enumerate(CS)) for row in left]
    w = CHARGES
    m = diag_form(u, a, r)
    polar = diag_form(u, [F(1)]*n, r)
    dual = diag_form([add(x, y) for x, y in zip(v, z)], [F(1)]*n, r)
    exceptional = [(j, k) for j, row in enumerate(dual)
                   for k, value in enumerate(row) if abs(value) > 1]
    assert all(len({pair[i] for pair in exceptional}) == len(exceptional) for i in (0, 1))
    overflow = sum(abs(dual[j][k])-1 for j, k in exceptional)
    excess = sum(abs(t) for row in m for t in row)-sum(a)
    assert overflow <= sum(root_lower(dot(row, row)) for row in v)-n
    assert excess + overflow >= dot(w, [min(1, t) for t in a])
    counts['matrices'] += 1
    for j, k in exceptional:
        sign = 1 if dual[j][k] > 0 else -1
        pivot = sign*m[j][k]
        if pivot <= 1:
            continue
        g = sign*dual[j][k]
        p = sign*polar[j][k]
        x = tuple(row[k] if i != j else F(0) for i, row in enumerate(m))
        y = tuple(sign*t if i != k else F(0) for i, t in enumerate(m[j]))
        ge = tuple(row[k] for row in dual)
        gt = tuple(sign*t for t in dual[j])
        ye = tuple(row[k] for row in polar)
        alpha2 = tuple(t*t for t in r[k])
        spectral = dot(alpha2, [max(t-1, 0)*h for t, h in zip(a, w)])
        missing = (pivot-1)*(g-1)-spectral
        eta = 1-1/pivot
        rem = tuple((min(t, 1)-t/pivot)*h for t, h in zip(a, w))
        assert missing == (-(pivot-1)*(1-p) + eta*dot(x, add(ye, ge, -1))
                           + dot(alpha2, rem))
        b = tuple(h*(pivot*min(1, t)-t)/(pivot*pivot-t*t) if t < pivot else F(0)
                  for t, h in zip(a, w))
        assert all(0 <= q <= h/(pivot+1) and t*q <= h/2 for t, h, q in zip(a, w, b))
        be = apply(r, tuple(q*t for q, t in zip(b, r[k])))
        mbe = apply(m, be)
        assert pivot*dot(alpha2, rem) <= -pivot*dot(y, be)-dot(x, mbe)
        H = add(add(ge, add(ye, ge, -1), eta/THETA), mbe, -1/(pivot*THETA))
        K = add(gt, be, -1/(1-THETA))
        assert dot(H, H)-H[j]**2 < (2-p)**2
        assert dot(K, K)-K[k]**2 < (2-p)**2
        t2, r2 = dot(x, x), dot(y, y)
        need = missing + THETA*dot(x, ge)+(1-THETA)*dot(y, gt)
        if t2+r2:
            assert exceeds(t2, r2, need)
            branch = 'direct' if exceeds(t2, r2, pivot-1) else 'coupled or boundary'
        else:
            assert need == 0
            branch = 'isolated'
        counts[branch] += 1
        counts['negative pivot signs'] += int(sign < 0)
        if example and k == 0:
            length = F(116, 105)
            assert length**2 == pivot**2+t2
            scalar = (length-1)*(length-dot(alpha2, a))-length*dot(
                alpha2, [(min(t, 1)-t/length)*h for t, h in zip(a, w)])
            assert (pivot, scalar, missing) == (F(192, 175), -F(429532, 27838125), F(4352, 315625))
            assert t2 == r2 == F(68, 525)**2 and branch == 'direct'
            print('first pivot', pivot, 'scalar test', scalar, 'missing', missing)
        if example and k == 1:
            assert pivot == F(1847, 1575) and t2 == r2 == F(68, 525)**2
            assert branch == 'coupled or boundary' and F(68, 525) < pivot-1
            print('second pivot', pivot, 'both tails', F(68, 525))


def tests():
    assert F(1733, 1000)**2 > 3 and F(1415, 1000)**2 > 2
    assert F(1733, 1000)+F(5, 8)*F(415, 1000) < 2 and 34 < 36
    assert all(c*c+s*s == 1 for c, s in CS)
    a = tuple(2*x for x in SCALES)
    counts = Counter()
    pair = [(0, 1, F(1, 2))]
    run_case(a, frame(6, pair), frame(3, pair), counts, True)
    for left_t, right_t, outside_t, scales in product(
            (F(0), F(1, 2), F(1, 9), F(-1, 7)),
            (F(0), F(1, 2), F(1, 10), F(-1, 5)),
            (F(0), F(1, 10), F(-1, 15)),
            (a, (F(3), F(1, 5), F(6, 5)))):
        left = frame(7, [(0, 1, left_t), (0, 3, outside_t), (1, 6, outside_t)])
        right = frame(4, [(0, 1, right_t), (1, 3, outside_t), (0, 2, F(1))])
        run_case(scales, left, right, counts)
    assert all(counts[k] > 0 for k in ('isolated', 'direct', 'coupled or boundary', 'negative pivot signs'))
    print(*sorted(counts.items()))


def polygon():
    def excess(scale, cs, tilted):
        fields = tuple(scale*t for t in cs) if tilted else (scale, F(0))
        assert all(0 <= x <= 1 for x in fields)
        return sum(x*(1-x) for x in fields)-(scale-scale**2)

    def costs(mask):
        first = sum(excess(a, cs, not take) for a, cs, take in zip(SCALES, CS, mask))
        second = sum(excess(F(1, 2), cs, take) for cs, take in zip(CS, mask))
        return second, first

    vertices = [costs([1]*i+[0]*(3-i)) for i in range(4)]
    assert vertices == [(0, F(17926, 45955)), (F(9, 101), F(18, 65)),
                        (F(146, 505), F(1, 13)), (F(2908, 6565), 0)]
    all_costs = [costs(mask) for mask in product((0, 1), repeat=3)]
    for j, a in enumerate(SCALES):
        price = 2*a
        support = dot(CHARGES, [min(t, a) for t in SCALES])
        assert min(x*price+y for x, y in all_costs) == support
        assert {p for p in all_costs if p[0]*price+p[1] == support} == set(vertices[j:j+2])
    midpoint = tuple((x+y)/2 for x, y in zip(*vertices[1:3]))
    assert midpoint not in all_costs
    print('vertices', [(str(x), str(y)) for x, y in vertices])
    print('middle midpoint', *midpoint)


if __name__ == '__main__':
    assert __debug__
    tests()
    polygon()
