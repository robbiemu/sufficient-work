"""Exact small tests for signed changes around the Walsh matrix."""

from collections import Counter
from itertools import combinations, permutations, product


def dot(x, y):
    return (x & y).bit_count() & 1


def walsh(d):
    return [[1 - 2 * dot(i, j) for j in range(d)] for i in range(d)]


def transpose(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    cols = transpose(b)
    return [[sum(x * y for x, y in zip(r, c)) for c in cols] for r in a]


def inner(a, b):
    return sum(x * y for r, c in zip(a, b) for x, y in zip(r, c))


def rank2(a):
    pivots = {}
    for row in a:
        v = sum((x & 1) << j for j, x in enumerate(row))
        while v:
            p = v.bit_length()
            if p not in pivots:
                pivots[p] = v
                break
            v ^= pivots[p]
    return len(pivots)


def indep(a):
    """Integer elimination, small fixtures."""
    rows = [list(row) for row in a]
    t = 0
    for j in range(len(rows[0])):
        p = next((i for i in range(t, len(rows)) if rows[i][j]), None)
        if p is None:
            continue
        rows[p], rows[t] = rows[t], rows[p]
        for i in range(t + 1, len(rows)):
            v = rows[i][j]
            if v:
                rows[i] = [rows[t][j] * x - v * y for x, y in zip(rows[i], rows[t])]
        t += 1
    return t


def flat_tests():
    d = 4
    w = walsh(d)
    spaces = {frozenset([0])}
    for _ in range(4):
        spaces |= {u | frozenset(x ^ y for y in u) for u in spaces for x in range(16)}
    flats = {frozenset(x ^ y for y in u) for u in spaces for x in range(16)}
    assert len(flats) == 307
    ranks = {}
    for f in flats:
        a = [[int(4 * i + j in f) for j in range(d)] for i in range(d)]
        r = ranks[f] = indep(a)
        assert rank2(a) == r
        cube = mul(mul(a, transpose(a)), a)
        assert all(
            r * x == len(f) * y for ro, ra in zip(cube, a) for x, y in zip(ro, ra)
        )
        h = mul(w, mul(transpose(a), w))
        assert Counter(abs(x) for row in h for x in row if x) == {len(f): 16 // len(f)}
        assert inner(w, h) == d * inner(w, a)
    for a, b in product(flats, repeat=2):
        # Bound by the operator norm of a times the nuclear norm of b.
        assert len(a & b) ** 2 * ranks[a] <= len(a) * len(b) * ranks[b]
    print("flats", len(flats), "ordered intersections", len(flats) ** 2)


def is_hadamard(b):
    return all(sum(x * y for x, y in zip(r, s)) == 0 for r, s in combinations(b, 2))


def small_tables():
    w = walsh(4)
    words = list(product((-1, 1), repeat=4))
    total, histogram = 0, Counter()
    for b in permutations(words, 4):
        if not is_hadamard(b):
            continue
        total += 1
        z = [[(x - y) // 2 for x, y in zip(r, s)] for r, s in zip(w, b)]
        area = inner(z, z)
        assert not area or area >= 4
        t = mul(w, mul(transpose(z), w))
        other = mul(mul(z, transpose(z)), w)
        assert all(
            a == -4 * x + 2 * y
            for r, s, u in zip(t, z, other)
            for a, x, y in zip(r, s, u)
        )
        assert sum(abs(v) for row in t for v in row) <= 4 * area + 2 * area**2
        if area != 4:
            continue
        cells = [(i, j) for i, j in product(range(4), repeat=2) if z[i][j]]
        for (x, y), (u, v) in product(cells, repeat=2):
            assert dot(x ^ u, y ^ v) == int((x, v) not in cells)
            assert ((x, v) in cells) == ((u, y) in cells)
        xs = {tuple(j for j in range(4) if row[j]) for row in z if any(row)}
        assert len(xs) == indep(z) == rank2(z)
        histogram[len(xs)] += 1
    assert total == 768 and set(histogram) == {1, 2, 4}
    print("Hadamards", total, "minimum ranks", sorted(histogram.items()))


def check_minima():
    for r, count in enumerate([1, 1, 2, 8]):
        h = 1 << r
        good = [
            p
            for p in ((0,) + tail for tail in permutations(range(1, h)))
            if all(dot(i ^ j, p[i] ^ p[j]) for i, j in combinations(range(h), 2))
        ]
        assert len(good) == count
        for p in good:
            for s in range(3):
                d = h * 4
                w = walsh(d)
                # Low r bits are the quotient. U and V split the last two bits.
                z = [
                    [
                        w[i][j]
                        if i < h * (1 << s) and j % (h * (1 << s)) == p[i % h]
                        else 0
                        for j in range(d)
                    ]
                    for i in range(d)
                ]
                b = [
                    [v - 2 * e for v, e in zip(row, delta)] for row, delta in zip(w, z)
                ]
                assert inner(z, z) == d and is_hadamard(b)
                assert indep(z) == rank2(z) == h
        print("quotient", r, "anchored permutations", len(good), "rank", h)


def skew():
    a = [[1]]
    for _ in range(7):
        d = len(a)
        assert is_hadamard(a)
        assert all(
            a[i][j] + a[j][i] == 2 * int(i == j) for i, j in product(range(d), repeat=2)
        )
        a = [row + row for row in a] + [[-v for v in col] + col for col in transpose(a)]
    print("skew centers through", d)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    flat_tests()
    small_tables()
    check_minima()
    skew()
