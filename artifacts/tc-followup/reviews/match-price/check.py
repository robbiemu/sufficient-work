"""Exact checks of the matching estimate, switch contacts and the shared draw."""

from fractions import Fraction as Q
from itertools import product


def dot(x, y):
    return sum(p*q for p, q in zip(x, y, strict=True))


def split(v, n, x, y, charge):
    # P projects onto v/n. The squared nuclear norm of the second block
    # adds twice its area, the magnitude of the projected cross product.
    a, b, c = v
    d, e, f = x
    g, h, i = y
    det = a*(e*i-f*h) + b*(f*g-d*i) + c*(d*h-e*g)
    first = dot(v, x)**2 + dot(v, y)**2
    second = n*n*(dot(x, x)+dot(y, y)) - first + 2*n*abs(det)
    rhs = n*sum(map(abs, x+y)) + charge*max(map(abs, x+y))
    gap = rhs*rhs-first-second
    assert min(first, second, gap) >= 0 and gap*gap >= 4*first*second
    return gap*gap == 4*first*second


def coordinate_max():
    v = (3, 4, 12)
    assert dot(v, v) == 169
    masses = [dot(bits, (9, 16, 144)) for bits in product((0, 1), repeat=3)]
    # max(sqrt(q)+sqrt(169-q)) = 17, hence 13 C = 4 < 6 = 13 D.
    assert max(4*q*(169-q) for q in masses) == (17**2-169)**2
    assert sum(v)-13 == 6
    contacts = 0
    for entries in product(range(-2, 3), repeat=6):
        if split(v, 13, entries[:3], entries[3:], 4) and any(entries):
            contacts += 1
    assert contacts == 24
    assert split((4, 0, 3), 5, (4, 0, 0), (0, 1, 0), 2)
    print("3 by 2 integer matrices", 5**6, "nonzero contacts", contacts)


def rotated_ties():
    # M = [I, 0]^T and N = [A, B]^T with simultaneous rotation O.
    o = ((Q(3, 5), Q(-4, 5)), (Q(4, 5), Q(3, 5)))

    def block(values):
        return [[sum(x*y*z for x, y, z in zip(u, v, values, strict=True))
                 for v in o] for u in o]

    for mixed in (False, True):
        c = [Q(3, 5), Q(4 if mixed else 3, 5)]
        s = [Q(4, 5), Q(3 if mixed else 4, 5)]
        rows = block(c) + block(s)
        x, y = zip(*rows, strict=True)
        assert dot(x, x) == dot(y, y) == 1 and dot(x, y) == 0
        dual = block([c[j]+s[j] for j in range(2)]) + block([s[j]-c[j] for j in range(2)])
        big = [(i, j) for i, row in enumerate(dual) for j, z in enumerate(row) if abs(z) > 1]
        assert big == [(0, 0), (1, 1)]
        assert sum(dual[i][j]-1 for i, j in big) == Q(4, 5)
        excess = sum(map(abs, x+y))-2
        masses = [625*dot(row, row) for row in rows]
        if mixed:
            assert masses == [337, 288, 288, 337] and excess > Q(4, 5)
            assert 4*337*288 > (35**2-625)**2  # D > 4/5
        else:
            assert masses == [225, 225, 400, 400] and excess == Q(4, 5)
        print("Rotated ties, complementary angles", mixed, "second excess", excess)


def losses(m, n):
    # One uniform variate for all active entries of both input matrices.
    z = m+n
    cuts = sorted({0, 1, *map(abs, z)})
    means, costs = [0]*len(z), [0, 0]
    for lo, hi in zip(cuts[:-1], cuts[1:], strict=True):
        for j, t in enumerate(z):
            value = (t >= hi) - (t <= -hi)
            means[j] += (hi-lo)*value
            costs[j >= len(m)] += (hi-lo)*(value-t)**2
    assert means == z
    return costs


def faces(a, b):
    angles = ((Q(3, 5), Q(4, 5)), (Q(12, 13), Q(5, 13)),
              (Q(7, 25), Q(24, 25)), (Q(20, 29), Q(21, 29)))
    w = [c+s-1 for c, s in angles]
    floors = [sum(t-t*t for t in scales) for scales in (a, b)]
    points = {}
    for mask in product((False, True), repeat=4):
        m, n = [], []
        for i, (c, s) in enumerate(angles):
            line, axis = (c, s), (1, 0)
            u, v = (axis, line) if mask[i] else (line, axis)
            sign = (-1)**i
            g = [sign*(y+(x-c*y)/s) for x, y in zip(u, v, strict=True)]
            assert sum(abs(t) > 1 for t in g) == mask[i]
            assert sum(abs(t) == 1 for t in g) == 2*(1-mask[i])
            m.extend(sign*a[i]*t for t in u)
            n.extend(sign*b[i]*t for t in v)
        d1, d2 = losses(m, n)
        points[mask] = d2-floors[1], d1-floors[0]
    switches = [x/y for x, y in zip(a, b, strict=True)]
    for price in set(switches) | {0, Q(1, 2), 1, 2}:
        values = {mask: y+price*x for mask, (x, y) in points.items()}
        target = sum(min(a[j], price*b[j])*w[j] for j in range(4))
        assert min(values.values()) == target
        for mask, value in values.items():
            assert (value == target) == all(price == r or flag == (price < r)
                                            for flag, r in zip(mask, switches, strict=True))
    return floors, points


def example():
    high = [Q(1)]*4
    a, b = high[:2]+[Q(3, 4)]*2, [Q(4, 5)]*2+high[2:]
    for x, y in ((a, high), (high, b), (high, high)):
        faces(x, y)
    floors, points = faces(a, b)
    assert floors == [Q(3, 8), Q(8, 25)]
    first = sorted((x, y) for key, (x, y) in points.items() if not any(key[2:]))
    assert [x for x, _ in first] == [Q(v, 325) for v in (0, 80, 104, 184)]
    assert first[0][1] == Q(22583, 18850) and first[-1][1] == Q(711, 1450)
    assert points[(True,)*4] == (Q(11498, 9425), 0)
    middle = tuple((x+y)/2 for x, y in zip(first[0], first[-1], strict=True))
    assert middle == (Q(92, 325), Q(15913, 18850)) and middle not in points.values()
    print("Four scale lists with 16 assignments each, first face midpoint", *middle)


if __name__ == "__main__":
    assert __debug__
    coordinate_max()
    rotated_ties()
    example()
