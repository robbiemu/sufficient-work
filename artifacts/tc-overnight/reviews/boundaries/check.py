"""Exact small examples. No imports from the source notes or their reviews."""
from fractions import Fraction as Q
from itertools import combinations, product


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def dist(a, b):
    return sum((x-y)**2 for x, y in zip(a, b, strict=True))


def scale(k, v):
    return tuple(k*x for x in v)


def mv(a, v):
    return tuple(dot(row, v) for row in a)


def transpose(a):
    return tuple(zip(*a, strict=True))


def mm(a, b):
    return tuple(mv(transpose(b), row) for row in a)


def det(a):
    (p, q), (r, s) = a
    return p*s-q*r


def solve(a, b):
    (p, q), (r, s) = a
    return scale(Q(1, det(a)), mv(((s, -q), (-r, p)), b))


def nearest(costs):
    return tuple(i for i, c in enumerate(costs) if c == min(costs))


def corners(book, center):
    """All feasible intersections of pairs of perpendicular bisectors."""
    ref = book[center]
    lines = [(tuple(2*(x-y) for x, y in zip(v, ref)), dot(v, v)-dot(ref, ref))
             for v in book if v != ref]
    pts = set()
    for (a, c), (b, d) in combinations(lines, 2):
        if det((a, b)):
            v = solve((a, b), (c, d))
            if center in nearest([dist(v, w) for w in book]):
                pts.add(v)
    return pts


def planar():
    e, zero = (1, 0), (0, 0)
    rows = ((Q(11, 10), 0), e, (Q(9, 10), 0), (1, Q(9, 10)), (1, -Q(9, 10)))
    weights = tuple((row, (0, 120)) for row in rows)
    private = (e,) + tuple((1+i*t, t) for i, t in product((0, 1), (Q(1, 12), -Q(1, 12))))
    books = tuple((private, (zero,)) if i == 1 else ((e,), ((0, 1),)) for i in range(5))
    bits = (len(weights)-1).bit_length() + sum((max(map(len, col))-1).bit_length()
                                               for col in transpose(books))
    assert bits == 6
    for i, (w, (left, right)) in enumerate(zip(weights, books)):
        z = mv(w, right[0])
        if i != 1:
            assert dot(z, z) >= 120**2
        else:
            assert z == zero
            for v in left[1:]:
                z = mv(w, v)
                assert dot(z, z) >= 10**2

    xs, ys = corners(rows, 1), corners(private, 0)
    assert len(xs) == len(ys) == 4
    maxima = [(x, y) for x, y in product(xs, ys) if dot(x, y) >= Q(6, 5)]
    assert maxima == [((Q(21, 20), -Q(9, 20)), (Q(9, 8), -Q(1, 24)))]
    x0, y0 = maxima[0]
    assert dot(x0, y0) == Q(6, 5)
    print(f"Planar indices {bits} bits plus free axes. Unique maximum {dot(x0, y0)} on 16 corner pairs")

    def witness(t, shrink):
        r = Q(1, 2)+t
        c, s = (1-r*r)/(1+r*r), 2*r/(1+r*r)
        l = ((c, -s), (s, c))
        assert mm(transpose(l), l) == ((1, 0), (0, 1))
        y = (1+(1-shrink)*(y0[0]-1), (1-shrink)*y0[1])
        b = (1-shrink)*x0[1]
        x = (((2*c-b*y[1])/y[0], b), (0, 2*s/y[1]))
        g = mm(transpose(l), x)
        assert det(g) and mm(l, g) == x
        picks = nearest([sum(dist(u, v) for u, v in zip(x, w)) for w in weights])
        assert picks == ((1,) if shrink else ((1, 4) if t else (0, 1, 4)))
        assert (picks[0] == 1) == bool(t)
        costs = []
        for i, source in enumerate(((2, 0), (0, 1))):
            pre = solve(g, source)
            if i == 0:
                assert pre == y
            assert mv(x, pre) == mv(l, source)
            words = books[1][i]
            selected = nearest([dist(pre, v) for v in words])
            assert selected[0] == 0 and (not shrink or len(selected) == 1)
            out = mv(transpose(l), mv(weights[1], words[selected[0]]))
            costs.append(dist(source, out))
        assert costs[1] == 1
        assert costs[0]-Q(13, 5) == 8*(4*r*r-1)/(5*(1+r*r))
        return costs[0]

    limit = witness(Q(0), Q(0))
    ts = [Q(1, 2**j) for j in range(5, 21)]
    path = [witness(t, 0) for t in ts]
    assert path == [witness(t, t) for t in ts]
    assert all(a > b for a, b in zip(path, path[1:]+[limit]))
    print(f"Endpoint ({limit}, 1) has weight tie indices 0, 1, 4. Priority selects 0")
    print(f"Verified {len(path)} priority and {len(path)} strict approach witnesses through G and both decoders")


def encode(v, divisor, limit):
    """All scales in these examples lie in [1,4), away from saturation."""
    raw = Q(max(map(abs, v)), divisor)
    assert 1 <= raw < 4
    step = Q(1 if raw < 2 else 2, 1024)
    k = min(range(1024, 2049), key=lambda n: (abs(n*step-raw), n % 2))
    s = k*step
    codes = tuple(min(range(-limit, limit+1), key=lambda n: (abs(n*s-x), n % 2)) for x in v)
    return s, codes, scale(s, codes)


def shear():
    a = ((8, 1, 1, -1), (16, 4, 4, -4))
    cols = ((127, 0, 1, 1), (0, 127, 2, 2))
    assert all(type(x) is int and abs(x) <= 127 for row in a+cols for x in row)
    acts = tuple(encode(v, 127, 127) for v in cols)
    assert all(s == 1 and codes == z == v for (s, codes, z), v in zip(acts, cols))
    books = []
    for i, row in enumerate(a, 1):
        words = [encode(row, d, 7) for d in (7, 8)]
        assert [s for s, _, _ in words] == [Q(585*i, 512), i]
        assert all(codes == (7, i, i, -i) for _, codes, _ in words)
        books.append(tuple(z for _, _, z in words))
    bits = tuple(sum(width*len(v)+16 for v in block) for width, block in ((4, a), (8, cols)))
    assert bits == (64, 96)
    print(f"W4A8 bits {bits[0]} + {bits[1]} = {sum(bits)}. Both recipes give identical codes per row")

    def margins(point):
        x, y = point
        g = ((1, 0, x, -x), (0, 1, y, -y), (0, 0, 1, 0), (0, 0, 0, 1))
        inv = ((1, 0, -x, x), (0, 1, -y, y), g[2], g[3])
        assert mm(g, inv) == tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
        assert all(mv(inv, v) == v for v in cols)
        transformed = mm(a, g)
        assert mm(transformed, transpose(cols)) == mm(a, transpose(cols))
        return tuple(Q(dist(row, u)-dist(row, v), 2)
                     for row, (u, v) in zip(transformed, books))

    def mask(u):
        return sum(1 << i for i, v in enumerate(u) if v > 0)

    def radius2(z):
        return 2*dot(z, z)

    zero = (0, 0)
    d = scale(-1, margins(zero))
    t = transpose(tuple(tuple(gap+c for gap, c in zip(margins(e), d)) for e in ((1, 0), (0, 1))))
    assert t == ((-Q(73, 32), -Q(73, 256)), (-Q(73, 4), -Q(73, 16)))
    assert d == (Q(61539, 131072), Q(198195, 131072))
    joint = solve(t, d)
    h = solve(transpose(t), scale(2, joint))
    assert det(t) == Q(5329, 1024) and joint == (-Q(10773, 32768), Q(4029, 4096))
    assert h == (Q(139701, 18688), -Q(268629, 299008))
    assert margins(joint) == zero and radius2(joint) == dot(h, d) == Q(1154959353, 536870912)
    print(f"T determinant {det(t)}, joint point ({joint[0]}, {joint[1]}), h ({h[0]}, {h[1]})")

    # Project onto every possible active set of the two weak comparisons.
    feet = tuple(scale(b/dot(row, row), row) for row, b in zip(t, d))
    points = (zero, *feet, joint)
    thresholds = {}
    tests = ((0, 0), (-Q(3, 8), Q(5, 4)), (-Q(1, 8), 0), (-Q(1, 4), 0))
    assert tuple(map(radius2, tests)) == (0, Q(109, 32), Q(1, 32), Q(1, 8))
    costs = []
    for m, test in enumerate(tests):
        u = margins(test)
        assert all(u) and mask(u) == m
        assert mv(t, test) == tuple(x+y for x, y in zip(u, d))
        feasible = [p for p in points if all(v >= 0 if (m >> i) & 1 else v <= 0
                                             for i, v in enumerate(margins(p)))]
        z = min(feasible, key=radius2)
        assert z == (zero, joint, feet[1], feet[0])[m]
        thresholds[m] = radius2(z)
        assert (mask(margins(z)) == m) == (m == 0)
        near = tuple(x+(y-x)/2**20 for x, y in zip(map(Q, z), test))
        assert all(margins(near)) and mask(margins(near)) == m
        w = tuple(book[(m >> i) & 1] for i, book in enumerate(books))
        costs.append(tuple(dist(mv(a, v), mv(w, decoded))/Q(127**2, 512**2)
                           for v, (_, _, decoded) in zip(cols, acts)))
    assert thresholds[2] == Q(7371225, 570425344) and thresholds[3] == Q(710649, 8519680)
    assert 0 == thresholds[0] < thresholds[2] < thresholds[3] < 1 < thresholds[1] < 4
    assert costs == [(5, 90593), (262148, 85264), (1048577, 5329), (1310720, 0)]
    for m in (2, 3, 1):
        print(f"Mask {m} requires R^2 > {thresholds[m]}")
    print("Losses in mask order", *(f"({x}, {y})" for x, y in costs))
    for cap in (1, thresholds[1], 4):
        allowed = [m for m in range(4) if m == 0 or cap > thresholds[m]]
        best = min((costs[m][0], m) for m in allowed if costs[m][1] <= 85264)
        assert best == ((262148, 1) if cap == 4 else (1048577, 2))
        print(f"R squared {cap}, masks {allowed}, best first loss at 85264 is {best[0]}")
    support = [85264*x+1048572*y for x, y in costs]
    assert support == [94993709516, 111757230080]*2
    mean = tuple((15*x+y)/16 for x, y in zip(costs[0], costs[2]))
    assert mean == (Q(262163, 4), 85264) and costs[0][1] > mean[1]
    print(f"Mean ({mean[0]}, {mean[1]}), support minimum {min(support)}, over-budget probability 15/16")


def pruning():
    books = (((1, -1), (2, 0)), ((3, 0), (1, 2)))
    for z in (-1, 0, 1):
        gaps = tuple(dist((1, z), u)-dist((1, z), v) for u, v in books)
        assert gaps == (2*z, 4*z)
    row_costs = [[(1-word[0])**2 for word in book] for book in books]
    assert row_costs == [[0, 1], [4, 0]]
    total = [sum(row[(m >> i) & 1] for i, row in enumerate(row_costs)) for m in range(4)]
    assert total == [4, 5, 0, 1]
    assert [m for m in (0, 3) if total[m] <= 1] == [3]
    print("Pruning example losses per task", total, "reachable masks [0, 3], only 3 meets budget 1")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    planar()
    shear()
    pruning()
