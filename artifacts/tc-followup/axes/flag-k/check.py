"""Rational examples for the local flag bound and deterministic split."""

from fractions import Fraction as Q
from itertools import product
from math import isqrt


def gaps(a):
    s = sorted(set(a), reverse=True) + [Q(0)]
    return [x - y for x, y in zip(s, s[1:])]


def threshold(a):
    return min(a) / (10000 * max(a) * sum(1 / d for d in gaps(a)))


def pair(d):
    return Q(d * d - 1, d * d + 1), Q(2 * d, d * d + 1)


def cost(angle):
    c, s = angle
    assert c * c + s * s == 1 and min(c, s) >= 0
    return c + s - 1


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def frame(n, r, rotations):
    rows = [[Q(i == j) for j in range(r)] for i in range(n)]
    for i, j, d in rotations:
        c, s = pair(d)
        x, y = rows[i], rows[j]
        rows[i] = [c * u - s * v for u, v in zip(x, y)]
        rows[j] = [s * u + c * v for u, v in zip(x, y)]
    cols = list(zip(*rows))
    assert all(dot(x, y) == (i == j)
               for i, x in enumerate(cols) for j, y in enumerate(cols))
    return rows


def sqrt_upper(x):
    scale = 1 << 160
    y = x * scale * scale
    t = isqrt(y.numerator // y.denominator)
    if t * t < y:
        t += 1
    return Q(t, scale)


def check_flags(a):
    d = 10**7
    u = frame(6, 4, [(0, 4, d), (1, 4, 2*d), (2, 3, 3*d), (2, 5, 4*d)])
    v = frame(5, 4, [(0, 1, 5*d), (1, 4, 6*d)])
    m = [[dot([z * xi for z, xi in zip(a, x)], y) for y in v] for x in u]
    pivots = {(i, i) for i in range(4)}
    tails = {(4, 0), (5, 2)}
    assert min(m[i][i] for i in range(4)) > Q(49, 100)
    assert abs(m[4][0]) > abs(m[4][1]) > 0
    assert abs(m[5][2]) > abs(m[5][3]) > 0
    assert m[4][2] == m[4][3] == m[5][0] == m[5][1] == 0
    entries = {(i, j): abs(x) for i, row in enumerate(m) for j, x in enumerate(row)}
    e = sum(entries.values()) - sum(a)
    discarded = sum(x for ij, x in entries.items() if ij not in pivots | tails)
    assert 0 < discarded and 0 < e <= threshold(a)
    integral = 0
    for k, (s, t) in enumerate(zip(a, a[1:] + [0]), start=1):
        if s == t:
            continue
        p = [dot(row[:k], row[:k]) for row in u]
        assert sum(p) == k
        integral += (s - t) * sum(sqrt_upper(x) + sqrt_upper(1 - x) - 1 for x in p) / 2
    assert e - integral >= min(a) * discarded / (8 * max(a))
    print("Flag test, in billionths rounded down")
    print("excess, integral upper estimate, discarded",
          *(int(10**9 * x) for x in (e, integral, discarded)))


def check_polygon():
    a = [Q(1), Q(3, 4), Q(3, 4), Q(1, 2)]
    b = [Q(3, 4), Q(1), Q(1, 2), Q(3, 4)]
    w = [cost(pair(i * 10**6)) for i in range(1, 5)]
    assert threshold(a) == threshold(b) == Q(1, 200000)
    assert max(dot(a, w), dot(b, w)) < threshold(a)
    switches = sorted((x / y for x, y in zip(a, b)), reverse=True)
    assert switches == [Q(3, 2), Q(4, 3), Q(3, 4), Q(2, 3)]
    for z in switches:
        values = [sum((x if bit else z*y) * wj for bit, x, y, wj in zip(mask, a, b, w))
                  for mask in product((0, 1), repeat=4)]
        assert min(values) == sum(min(x, z*y) * wj for x, y, wj in zip(a, b, w))
        assert values.count(min(values)) == 2
    print("Randomized threshold", threshold(a), "switches", *switches)
    check_flags(a)


def check_split():
    a = [Q(1), Q(3, 4), Q(1, 2)]
    b = [Q(3, 4), Q(1), Q(1, 2)]
    r = len(a)
    bounds = []
    for i in range(r):
        u, v = [x / a[i] for x in a], [x / b[i] for x in b]
        low, high = min(u + v), max(u + v)
        g = min(gaps(u) + gaps(v))
        gamma = min([Q(1)] + [abs(u[j] - v[j]) for j in range(r) if j != i])
        bound = low * gamma * g / (2**20 * r**2 * high**3)
        assert r * high * bound <= min(threshold(u), threshold(v))
        bounds.append(bound)
    d = 2**32
    assert min(bounds) == Q(1, 2**30) > Q(2, d)
    assert sorted(range(r), key=lambda i: -a[i] / b[i]) == [0, 2, 1]
    c, s = pair(3*d)
    cx, sx = pair(6*d)
    y = (c * cx + s * sx, s * cx - c * sx)
    w1, w2, w3 = [cost(pair(i * d)) for i in range(1, 4)]
    xcost = cost((cx, sx))
    second = b[0] * w1 + b[2] * xcost
    first = a[1] * w2 + a[2] * cost(y)
    chord = a[1] * w2 + a[2] * w3 - (second - b[0] * w1)
    assert 0 < first - chord == a[2] * (xcost + cost(y) - w3)
    print("Deterministic fold tests", *bounds)
    print("Strict gap from chord", first - chord)


if __name__ == "__main__":
    check_polygon()
    check_split()
