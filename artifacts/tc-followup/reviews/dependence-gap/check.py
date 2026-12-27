"""Independent exact controls for the width-14 endpoint."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt, lcm


V = range(1, 6)
edges = list(combinations(V, 2))
a, b = Q(1, 2), Q(1, 128)


def prices():
    # Compute each cost directly from its ten differences.
    rows = [[1]*j + [-j] + [0]*(4-j) for j in range(1, 5)]
    norms2 = [sum(x*x for x in r) for r in rows]
    for u, v in product(range(5), repeat=2):
        gram = sum(Q(r[u]*r[v], n) for r, n in zip(rows, norms2))
        assert gram == int(u == v)-Q(1, 5)
    scale, cost, energy = 10**10, 0, 0
    for r, n in zip(rows, norms2):
        diffs = [abs(r[i-1]-r[j-1]) for i, j in edges]
        assert max(diffs)**2 * b*b <= n
        energy += Q(sum(x*x for x in diffs), n)
        cost += isqrt((sum(diffs)*scale)**2 // n)
    assert energy == 20
    lo, hi = [b*(Q(z, scale)-20) for z in (cost, cost+4)]
    assert b/64 < lo < hi < Q(813, 100000)
    assert 10*a*(1-a)+20*b*(1-b) == Q(10875, 4096)
    assert sum(Q(j*(16-j), 256) for j in range(1, 11)) == Q(495, 256)
    assert 2*14*(15+20) == 980
    print("upper construction gap enclosed by", lo, hi)


def triangles():
    ordinary = exceptional = 0
    for i, (h, choices, M) in enumerate([
            (4, (2, 3), 3), (1, (3, 4), 15), (1, (2, 4), 15),
            (1, (2, 3), 3), (1, (2, 3), 63)], 1):
        others = set(V)-{i}
        denominators = {}
        for t in others-{h}:
            cycle = [(i, h), (h, t), (t, i)]
            signs = [int(e in cycle)-int(e[::-1] in cycle) for e in edges]
            assert sum(abs(z) for z in signs) == 3
            for k in V:
                assert sum(z*((k == u)-(k == v)) for z, (u, v) in zip(signs, edges)) == 0
            denominators[t] = lcm(*(Q(8*z, j).denominator
                                     for j, z in enumerate(signs, 1)))
        for u in others:
            assert any(t != u and M % denominators[t] == 0 for t in choices)
            ordinary += 1
        for p, q in product(others, repeat=2):
            assert any(t != p and t != q for t in denominators)
            exceptional += 1
        assert b < Q(1, 2*M)
    wide = lcm(*denominators.values())  # vertex 5 with all three choices
    assert wide == 315 and b-Q(2, wide) == Q(59, 40320) < b
    print("triangle exclusions", ordinary, exceptional, "wide denominator", wide)


def bounds():
    # Test local covariance estimates using magnitudes, including both cutoffs.
    grid = [Q(0), b, Q(1, 5), Q(1, 4), Q(1, 3), a, Q(3, 5), Q(4, 5), 1-b, Q(1)]
    count = 0
    for x, y in product(grid, repeat=2):
        dist = min(x*y, 1-x*y)
        assert dist <= 6*max(y*x*(1-x), x*y*(1-y))
        for w in grid:
            if x <= 5*w:
                assert dist <= 8*max(y*x*(1-x), y*w*(1-w), w*y*(1-y))
                count += 1
    assert Q(5, 2)*Q(32, 15)*Q(2, 3)**2 + Q(9, 2)*Q(5, 4) == Q(1727, 216) < 8
    assert Q(24, 7)**2 < 12
    for k in range(5):
        charge = 8*k + 2*(14-k)
        assert max(56+16*b*(1+charge), 2+Q(8, 7)*charge, charge) < 64
    print("local tests", count, "exception counts 0 through 4, gap", b/64)


if __name__ == "__main__":
    assert __debug__
    prices()
    triangles()
    bounds()
