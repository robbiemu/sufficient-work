"""Exact word projections, cycle covers, constructions and terminal paths."""

from fractions import Fraction as F
from itertools import combinations, product
from math import floor, prod

if not __debug__:
    raise RuntimeError("Assertions required")

WORDS = tuple(product((0, 1), repeat=4))
WINGS = ((0, 2), (1, 2), (0, 3), (1, 3))
PAIRS = ((0, 1),) + WINGS


def solve(matrix, rhs):
    """Solve several right hand sides at once. Skip singular bases."""
    a = [list(r) + list(b) for r, b in zip(matrix, rhs, strict=True)]
    n = len(a)
    for j in range(n):
        k = next((i for i in range(j, n) if a[i][j]), None)
        if k is None:
            return None
        a[k], a[j] = a[j], a[k]
        for i, r in enumerate(a):
            if i != j and r[j]:
                a[i] = [a[j][j]*x - r[j]*y for x, y in zip(r, a[j], strict=True)]
    return [tuple(F(x, r[i]) for x in r[n:]) for i, r in enumerate(a)]


def means(x):
    return tuple(v - floor(v) for v in x)


def basic_laws(columns, targets):
    """Enumerate bases of the normalization and mean equations."""
    laws = {x: set() for x in targets}
    rhs = list(zip(*targets.values(), strict=True))
    for support in combinations(range(len(columns)), len(rhs)):
        a = zip(*(columns[i] for i in support), strict=True)
        u = solve(a, rhs)
        if u is None:
            continue
        for x, mass in zip(targets, zip(*u, strict=True), strict=True):
            if min(mass) >= 0:
                laws[x].add(tuple((i, v) for i, v in zip(support, mass) if v))
    return laws


def hull(points):
    """Lower boundary in order of increasing second loss."""
    out = []
    for x, y in sorted(set(points)):
        if out and y >= out[-1][1]:
            continue
        while len(out) >= 2:
            (u, v), (r, s) = out[-2:]
            if (r-u)*(y-s) > (s-v)*(x-r):
                break
            out.pop()
        out.append((x, y))
    assert out
    return out


def direct(x, edges, laws, words=WORDS):
    # Each deterministic column has entries 1 and -s at i and j.
    costs = []
    for bits in words:
        w = tuple(floor(v) + b for v, b in zip(x, bits, strict=True))
        pair = [0, 0]
        for i, j, s, task, weight in edges:
            pair[2-task] += weight*((w[i]-s*w[j]) - (x[i]-s*x[j]))**2
        costs.append(pair)
    return hull(tuple(sum(m*costs[i][t] for i, m in law) for t in (0, 1))
                for law in laws)


def charge(edges, values):
    return tuple(sum(e[4]*v for e, v in zip(edges, values, strict=True) if e[3] == t)
                 for t in (2, 1))


def lower(p, edges):
    d = [abs(p[i] - (p[j] if s == 1 else 1-p[j])) for i, j, s, _, _ in edges]
    return d, charge(edges, [z*(1-z) for z in d])


def cycles(edges):
    for k in range(2, 5):
        for c in combinations(range(len(edges)), k):
            if prod(edges[i][2] for i in c) == 1:
                continue
            degree = [0]*4
            for i in c:
                u, v = edges[i][:2]
                degree[u] += 1
                degree[v] += 1
            if degree.count(2) == k:
                # Only a pair of disjoint double edges could be disconnected.
                if k < 4 or len({edges[i][:2] for i in c}) == 4:
                    yield c


def covers(edges, d):
    """Choose positive coordinates and the same number of tight cycle rows."""
    rows = [(c, 1-sum(d[e] for e in c)) for c in cycles(edges)]
    rows = [(c, r) for c, r in rows if r > 0]
    vertices = set()
    for k in range(min(len(rows), len(edges)) + 1):
        for used in combinations(range(len(edges)), k):
            for tight in combinations(rows, k):
                a = [[int(i in c) for i in used] for c, _ in tight]
                sol = solve(a, [(r,) for _, r in tight])
                if sol is None:
                    continue
                z = [0]*len(edges)
                for i, (v,) in zip(used, sol, strict=True):
                    z[i] = v
                if min(z) >= 0 and all(sum(z[e] for e in c) >= r for c, r in rows):
                    vertices.add(tuple(z))
    return vertices


def realize(p, edges, caps):
    """Complete pairs, then glue bags 012 and 013 on their common pair 01."""
    arcs = [(e[0], e[1], e[2], y) for e, y in zip(edges, caps, strict=True)]
    for i, v in enumerate(p):
        arcs.extend(((4, i, 1, v), (4, i, -1, 1-v)))
    m = {}
    for i, j in PAIRS:
        dist = {(u, s): 1 for u in range(5) for s in (-1, 1)}
        dist[i, 1] = 0
        for _ in range(9):
            for u, v, s, w in arcs:
                for b in (-1, 1):
                    dist[v, b*s] = min(dist[v, b*s], dist[u, b]+w)
                    dist[u, b] = min(dist[u, b], dist[v, b*s]+w)
        z = 1-dist[j, -1]
        assert 0 <= z <= dist[j, 1]
        arcs.extend(((i, j, 1, z), (i, j, -1, 1-z)))
        m[i, j] = (p[i]+p[j]-z)/2

    def triple(k):
        a, b, c = p[0], p[1], p[k]
        u, v, w = m[0, 1], m[0, k], m[1, k]
        r = max(F(0), u+v-a, u+w-b, v+w-c)
        table = (1-a-b-c+u+v+w-r, c-v-w+r, b-u-w+r, w-r,
                 a-u-v+r, v-r, u-r, r)
        assert min(table) >= 0
        return table

    a, b = triple(2), triple(3)
    law = []
    for i in range(0, 8, 2):
        x, y = a[i:i+2], b[i:i+2]
        mass = sum(x)
        assert mass == sum(y)
        law.extend(u*v/mass if mass else F(0) for u in x for v in y)
    assert sum(law) == 1
    assert all(sum(t for t, w in zip(law, WORDS) if w[i]) == p[i] for i in range(4))
    q = [sum(t for t, w in zip(law, WORDS) if (w[i] == w[j]) != (s == 1))
         for i, j, s, _, _ in edges]
    assert all(t <= y for t, y in zip(q, caps, strict=True))
    return q


def paths(p, edges, d):
    lo, hi = abs(p[0]-p[1]), 1-abs(p[0]+p[1]-1)
    knots = {lo, hi}
    terms = []
    for path in [(0, 1), (2, 3)] + [(i,) for i in range(4, len(edges))]:
        s = prod(edges[i][2] for i in path)
        length = sum(d[i] for i in path)
        knot = length if s == 1 else 1-length
        if lo <= knot <= hi:
            knots.add(knot)
        a, b = (min((edges[i][4] for i in path if edges[i][3] == t), default=None)
                for t in (1, 2))
        terms.append((s, length, a, b))
    for q in knots:
        x = y = 0
        transfers = []
        for s, length, a, b in terms:
            r = max(0, (q if s == 1 else 1-q)-length)
            if 0 in (a, b):
                continue
            if a is None:
                x += r*b
            else:
                y += r*a
                if b is not None:
                    transfers.append((F(a, b), r*b, r*a))
        yield x, y
        for _, dx, dy in sorted(transfers, reverse=True):
            x, y = x+dx, y-dy
            yield x, y


def excess(x, edges, laws, words=WORDS):
    floor2, floor1 = lower(means(x), edges)[1]
    return [(u-floor2, v-floor1) for u, v in direct(x, edges, laws[x], words)]


def chain():
    # Averaging over reversal preserves both costs. A word orbit supplies one
    # center mean and the sums of the two reflected pairs of means.
    words = [w for w in product((0, 1), repeat=5) if w <= w[::-1]]
    assert len(words) == 20
    columns = [(1, w[0]+w[4], w[1]+w[3], w[2]) for w in words]
    ps = (F(1, 3), F(3, 8), F(2, 5), F(9, 20), F(1, 2))
    laws = basic_laws(columns, {(p,)*5: (1, 2*p, 2*p, p) for p in ps})
    edges = [(i, j, -1, 1 if (i, j) in ((1, 2), (2, 3)) else 2, 1)
             for i, j in combinations(range(5), 2) if j-i <= 2]
    for p in ps:
        r, s = max(0, 6*p-2), max(0, 10*p-4)
        curve = excess((p,)*5, edges, laws, words)
        assert curve == hull([(s, 2*r-s), (r, r), (3*r, 0)])
        if p == F(9, 20):
            print("chain excess vertices at", p, [(str(u), str(v)) for u, v in curve])
    print(len(ps), "chain hulls checked by projecting 20 word orbits")


def run():
    biased = (F(2, 5), F(-1, 2), F(1, 3), F(-1, 4))
    fixed = (F(1), F(-1, 4), F(-4, 5), F(-1, 2))
    common = [(t,)*4 for t in (F(1, 4), F(5, 16), F(1, 3), F(17, 48), F(1, 2))]
    laws = basic_laws([(1,) + w for w in WORDS],
                      {x: (1,) + means(x) for x in common + [biased, fixed]})
    print("distinct basic laws per row", [len(v) for v in laws.values()])
    tests = constructed = 0

    def check(x, edges):
        nonlocal tests, constructed
        p = means(x)
        d, _ = lower(p, edges)
        direct_curve = excess(x, edges, laws)
        vertices = covers(edges, d)
        assert direct_curve == hull(charge(edges, z) for z in vertices)
        assert direct_curve == hull(paths(p, edges, d))
        for z in vertices:
            caps = [u+v for u, v in zip(d, z, strict=True)]
            assert realize(p, edges, caps) == caps
        realize(p, edges, [1]*len(edges))
        tests += 1
        constructed += len(vertices)
        return direct_curve

    diamond = [(i, j, -1, 2, 1) for i, j in WINGS] + [(0, 1, -1, 1, 1)]
    for x in common:
        p = x[0]
        r = max(0, 6*p-2)
        curve = check(x, diamond)
        assert curve == hull([(0, r), (2*r, 0)])
        if p < F(1, 3):
            mass = (p, p, p, 1-3*p)
            supports = [(0b1000, 0b0100, 0b0011, 0b0000)]
        else:
            mass = (3*p-1, 1-2*p, 1-2*p, p)
            supports = [(0b1100, 0b1000, 0b0100, 0b0011),
                        (0b1011, 0b1000, 0b0011, 0b0100)]
        proposed = [tuple(zip(s, mass, strict=True)) for s in supports]
        for law in proposed:
            assert sum(mass) == 1 and min(mass) >= 0
            assert all(sum(v*WORDS[i][j] for i, v in law) == p for j in range(4))
        assert excess(x, diamond, {x: proposed}) == curve
    weighted = [e[:4] + (w,) for e, w in zip(diamond, (3, 6, 1, 4, 3), strict=True)]
    curve = check(biased, weighted)
    assert lower(means(biased), weighted)[1] == (F(919, 400), F(27, 100))
    assert curve == [(0, F(3, 2)), (F(1, 30), F(7, 5)), (F(19, 10), 0)]
    print("weighted diamond excess vertices", [(str(u), str(v)) for u, v in curve])
    for price, a, b, (u, v) in zip((3, F(3, 4), 0), (0, F(9, 4), 0),
                                   (3, F(3, 4), 0), curve, strict=True):
        assert a+b <= 3 and a <= 3*price and b <= price
        assert a*F(7, 15)+b*F(1, 2) == v+price*u
    assert check(biased, weighted[:-1] + [(0, 1, -1, 1, 0)]) == [(0, 0)]
    for n in (4, 5, 6):
        pairs = (WINGS + ((0, 1), (0, 1)))[:n]
        for signs in product((-1, 1), repeat=n):
            edges = [(i, j, signs[k], 1+k%2, 1+(3*k)%5)
                     for k, (i, j) in enumerate(pairs)]
            for x in (biased, fixed, common[-1]):
                check(x, edges)
    print(tests, "full hull comparisons", constructed, "cover vertices realized",
          tests, "loose cap systems realized")
    chain()

    for x in common[:3]:
        gap = 2*(4*x[0]-1)
        for tasks in product((1, 2), repeat=6):
            if len(set(tasks)) == 1:
                continue
            edges = [(i, j, -1, t, 1) for (i, j), t in zip(combinations(range(4), 2), tasks)]
            assert covers(edges, lower(means(x), edges)[0]) == {(0,)*6}
            assert excess(x, edges, laws) == hull([(0, gap), (gap, 0)])
        print("K4", x[0], "all 62 task splits, cycle excess 0, actual total excess", gap)


if __name__ == "__main__":
    run()
