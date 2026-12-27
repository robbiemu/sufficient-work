"""Independent rational controls starting from (6) and adjacent rounding."""
from fractions import Fraction as Q
from itertools import product


def margin(a, b, u, v, L):
    """Evaluate (6) on two levels, in decreasing order."""
    assert max(1, b) < L < a
    z = (L**2-b**2)/(a**2-b**2)
    return sum(p*((L-1)*(L-x)+w*(x-L*min(x, 1)))
               for p, x, w in [(z, a, u), (1-z, b, v)])


def sign(a, b, u, v):
    """Return -1 for failure, 0 for interior contact, 1 for strict positivity."""
    def value(t):
        L = (max(Q(1), b)+t*a)/(1+t)
        gap = margin(a, b, u, v, L)
        return (1+t)**2*gap/(a-L)/(L-b if b >= 1 else 1)

    first, second, third = map(value, map(Q, (1, 2, 3)))
    p = (third-2*second+first)/2
    q = second-first-3*p
    r = first-p-q
    assert value(Q(1, 3)) == p/9+q/3+r
    if min(p, r) < 0:
        return -1
    if q >= 0:
        return int(any((p, q, r)))
    return (4*p*r > q*q)-(4*p*r < q*q)


def switches(a, b, w, exchange_tie=False):
    assert all(x == min(a) or y == min(b) for x, y in zip(a, b, strict=True))
    assert all(0 < x <= 1 for x in (*a, *b))
    assert all(0 < x and (1+x)**2 <= 2 for x in w)
    out = {}
    for price in sorted({x/y for x, y in zip(a, b)}, reverse=True):
        m, n = a, [price*y for y in b]
        if min(m) > min(n) or (min(m) == min(n) and exchange_tie):
            m, n = n, m
        levels = [(x/min(n), z) for x, z in zip(m, w, strict=True)] + [(Q(0), Q(0))]
        for x, y, (d, _) in zip(m, n, levels):
            assert min(x, y) == min(d, 1)*min(n)
        out[price] = min((sign(x, y, u, v)
                          for (x, u), (y, v) in product(levels, repeat=2)
                          if x > max(y, 1)), default=1)
    return out


def quick(a, w, skip_min):
    return all(2*y*u >= (x+y)*v
               for (x, u), (y, v) in product(zip(a, w), repeat=2)
               if x > y and (not skip_min or y > min(a)))


def costs(a, b, c, s, aligned):
    """Integrate one uniform threshold, shared by all rounded coordinates."""
    assert c*c+s*s == 1
    coords = (a, 0, b*c, b*s) if aligned else (a*c, -a*s, b, 0)
    means, losses = [0]*4, [0]*2
    lo = 0
    for hi in sorted({1, *map(abs, coords)} - {0}):
        assert hi <= 1
        for i, x in enumerate(coords):
            z = (x >= hi)-(x <= -hi)
            means[i] += (hi-lo)*z
            losses[i//2] += (hi-lo)*(z-x)**2
        lo = hi
    assert tuple(means) == coords
    return losses[1], losses[0]


def physical():
    a = [Q(i, 5) for i in (5, 5, 4, 3, 1, 1, 1, 1)]
    b = a[::-1]
    pairs = [(Q(c, r), Q(s, r)) for c, s, r in
             [(3, 4, 5), (4, 3, 5), (12, 5, 13), (7, 24, 25)]]
    pairs += [(s, c) for c, s in pairs[::-1]]
    w = [c+s-1 for c, s in pairs]
    for seq in (a, b):
        assert not quick(seq, w, False) and quick(seq, w, True)
        assert sorted(set(seq))[1] == 3*min(seq)
    assert all(x > min(a) or y > min(b) for x, y in zip(a, b))
    tests = switches(a, b, w)
    assert len(tests) == 6 and set(tests.values()) == {1}
    choices = [[costs(x, y, *pair, flag) for flag in (False, True)]
               for x, y, pair in zip(a, b, pairs)]
    floor = Q(26, 25)
    points = [tuple(sum(t)-floor for t in zip(*policy)) for policy in product(*choices)]
    assert len(points) == 256 and tuple(map(min, zip(*points))) == (0, 0)
    vertices, contacts = [], set()
    for price in tests:
        target = sum(min(x, price*y)*z for x, y, z in zip(a, b, w))
        assert min(price*x+y for x, y in points) == target
        face = sorted({(x, y) for x, y in points if price*x+y == target})
        contacts.update(face)
        if not vertices:
            assert [x for x, _ in face] == [0, Q(2, 25), Q(4, 25)]
            vertices.append(face[0])
        assert face[0] == vertices[-1]
        vertices.append(face[-1])
    assert [(1625*x, 1625*y) for x, y in vertices] == [
        (0, 2372), (260, 1072), (360, 672), (438, 438),
        (672, 360), (1072, 260), (2372, 0)]
    mixed = tuple((3*x+y)/4 for x, y in zip(*vertices[:2]))
    assert mixed == (Q(1, 25), Q(2047, 1625)) and mixed not in contacts
    assert len(contacts) == 9
    print("Rounded assignments", len(points), "contacts", len(contacts), "mix", *mixed)


def boundary():
    w = [Q(4, 13), Q(6, 25), Q(2, 5)]
    for step in (0, 1):
        r = Q(61, 39)+Q(step, 1000)
        a, b = [r/2, Q(1, 2), Q(1, 8)], [Q(1, 2)]*3
        tests = switches(a, b, w)
        assert list(tests.values()) == [1, 1-2*step, -1]
        assert switches(a, b, w, True)[Q(1, 4)] == 1
        gap = margin(r, Q(1), *w[:2], Q(10001, 10000))
        assert (gap < 0) == bool(step)
        print("Boundary", r, "descending signs", *tests.values(), "middle gap", gap)


def regressions():
    a, b = [Q(2, 3), Q(1, 3), Q(2, 15)], [Q(1, 3), Q(1, 3), Q(1)]
    w = [Q(2, 5), Q(6, 25), Q(2, 5)]
    assert all(quick(seq, w, True) for seq in (a, b))
    assert set(switches(a, b, w).values()) == {1}
    x, y, L = Q(2), Q(2, 5), Q(3, 2)
    assert (L*L-y*y)/(x*x-y*y) == Q(209, 384)
    lhs = w[2]*y*(x+L)
    assert lhs == Q(14, 25) and (1+lhs/(y*(x+1)))**2 > 2
    assert lhs/(L-y) < w[2]*y*(x+1)/(1-y) < x-y
    assert margin(x, y, w[0], w[2], L) > 0
    print("First gap bound fails at", lhs, "corrected quotient", lhs/(L-y))

    a, b = [Q(39, 40), Q(1, 2), Q(9, 20)], [Q(1, 2), Q(1, 2), Q(1)]
    w = [Q(1, 5), Q(1, 10), Q(1, 3)]
    assert list(switches(a, b, w).values()) == [1, 0, 1]
    x, y, L = Q(39, 20), Q(9, 10), Q(6, 5)
    assert (L*L-y*y)/(x*x-y*y) == Q(4, 19)
    assert margin(x, y, w[0], w[2], L) == 0
    print("Interior zero at", L, "upper mass", Q(4, 19))

    a = [Q(11, 20), Q(1, 2), Q(1, 4)]
    w = [Q(1, 400), Q(1, 800), Q(2, 5)]
    assert all(quick(seq, w, True) for seq in (a, b))
    assert list(switches(a, b, w).values()) == [1, -1, 1]
    gap = margin(Q(11, 10), Q(1, 2), w[0], w[2], Q(21, 20))
    assert gap < 0
    print("Separation two fails at middle switch", gap)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    physical()
    boundary()
    regressions()
