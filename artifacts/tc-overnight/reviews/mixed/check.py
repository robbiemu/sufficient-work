"""Independent exact checks for the four-draw fixed-point transition."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil

X = ((1, 1), (2, 2), (4, 7), (11, 20))
Z = ((2, 4), (2, 4), (3, 6), (3, 6))
C = F(1565, 7252)
MIXED = (0, 3, 2, 1)
PICKS = (0, 1, 0, 1)
PURE = (0, 1, 2, 3)
LOCAL = (0, 0, 1, 1)
IDENTITY = ((1, 0), (0, 1))


def dot(a, b):
    return sum(i * j for i, j in zip(a, b, strict=True))


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def blocks(table):
    return tuple(tuple(zip(X[table[i]], X[table[i + 1]])) for i in (0, 2))


def least(table, picks):
    """Sum the least residuals using the normal equations for each used word."""
    matrices = blocks(table)
    total = F(sum(dot(t, t) for t in Z))
    fits = []
    for j in sorted(set(picks)):
        rows = [(r, t) for cell, i in enumerate(table) if picks[i] == j
                for r, t in zip(matrices[cell // 2], Z[i])]
        x, y = zip(*(r for r, _ in rows))
        z = [t for _, t in rows]
        a, b, c = dot(x, x), dot(x, y), dot(y, y)
        e, f = dot(x, z), dot(y, z)
        D = a * c - b * b
        assert D > 0
        w = F(c * e - b * f, D), F(a * f - b * e, D)
        total -= dot(w, (e, f))
        fits.append((w, D, a + c))
    return total / 4, fits


def tables():
    assert min(sum((i - j)**2 for i, j in zip(u, v))
               for u, v in permutations(X, 2)) == 2
    counts = Counter()
    minors = set()
    max_weight = 0
    for table in permutations(range(4)):
        P = blocks(table)
        for x, y in P:
            q = abs(det(x, y))
            if q:
                minors.add(q)
                for r in P[0] + P[1]:
                    max_weight = max(max_weight, q + abs(det(r, y)) + abs(det(x, r)))
        if table.index(0) // 2 == table.index(1) // 2:
            assert sum(bool(det(*A)) for A in P) == 1
            continue
        for picks in product(range(2), repeat=4):
            cost, fits = least(table, picks)
            counts[cost] += 1
            if cost == C:
                assert picks in (PICKS, (1, 0, 1, 0))
                assert table in (MIXED, (1, 2, 3, 0), (2, 1, 0, 3), (3, 0, 1, 2))
                assert len(fits) == 2
                for w, D, tr in fits:
                    assert (D, tr) == (32634, 596)
                    assert all((5439 * x).denominator == 1 for x in w)
    assert minors == {3, 6, 9, 18} and max_weight == 231
    assert 4 * 11 * max_weight < 12000
    assert sum(counts.values()) == 256 and counts[C] == 8
    assert sorted(counts)[:2] == [C, C + F(15, 1813)]
    cost, fits = least(MIXED, PICKS)
    words = tuple(w for w, _, _ in fits)
    assert cost == C and words == ((F(1410, 1813), F(270, 1813)),
                                  (F(2510, 5439), F(1445, 5439)))
    print("24 first tables, nonzero absolute block determinants", sorted(minors))
    print("maximum relation weight", max_weight)
    print(sum(counts.values()), "mixed choices,", counts[C], "at", C,
          "next gap", sorted(counts)[1] - C)
    return words


def scaled(words, n):
    assert all((i * n).denominator == 1 for v in words for i in v)
    return tuple(tuple(int(i * n) for i in v) for v in words)


def losses(table, picks, U, V, W, T, K):
    """Check all sixteen registers and return per-draw squared residuals."""
    entries = [x for row in U[0] + U[1] + V + W for x in row]
    assert len(entries) == 16 and all(type(x) is int and abs(x) < K for x in entries)
    first, second = {}, {}
    for slot, i in enumerate(table):
        def err(word, target):
            return F(sum((dot(r, word) - T * z)**2
                         for r, z in zip(U[slot // 2], target)), T**2)
        first[i] = err(V[slot % 2], X[i])
        second[i] = err(W[picks[i]], Z[i])
    return first, second


def mean(values):
    return sum(values.values()) / 4


def splits():
    assert C < F(7, 15)**2
    odd, even = [F(18, 5) * a**2 * F(8, 15)**2 for a in (4, 2)]
    assert odd > 10 and even > 4 and F(18, 5) * 4 > 8
    for d in range(3, 25):
        T = 4**d
        u = T // 4
        U = (((u - 1, 2 - u), (u + 1, -2 - u)),
             scaled(((7, 5), (10, 14)), T // 16))
        V = ((7, 3), (18, 10))
        W = ((24 - T, 12 - T), (4, 4))
        for K in (T, 2*T):
            a, b = losses(PURE, LOCAL, U, V, W, T, K)
            assert mean(a) * 4 * T**2 == 10 and mean(b) == 0
    print("smaller split comparison bounds", odd, even)
    print("44 balanced zero-second witnesses with strict register cap")


def exact(words, d):
    R = 2**d
    T, K = R**2, 32*R
    V = scaled(IDENTITY, R)
    for table, picks, W in (
            (PURE, LOCAL, scaled(((3, 0), (-2, 1)), R)),
            (MIXED, PICKS, tuple(tuple(round(R*x) for x in v) for v in words))):
        U = tuple(scaled(A, R) for A in blocks(table))
        a, b = losses(table, picks, U, V, W, T, K)
        assert mean(a) == 0
        if table == PURE:
            assert mean(b) == 1
        else:
            gap = mean(b) - C
            assert F(32634, 16 * 596 * 5439**2 * K**2) <= gap <= F(149, T)


def saving(s):
    return s * (472000*s - 362600) / 3286969


def switch(words, d):
    R = 2**d
    T, K, k = R**2, 32*R, R % 5439
    U = tuple(scaled(A, R+k) for A in blocks(MIXED))
    V = scaled(IDENTITY, R-k)
    W = scaled(words, R-k)
    a, b = losses(MIXED, PICKS, U, V, W, T, K)
    s = 1 - F(k*k, T)
    assert mean(a) == 149 * (1-s)**2
    assert mean(b) == C + F(234125, 7252) * (1-s)**2
    gain = b[0] - b[1]
    extra = sum((F(dot(r, V[1]), T) - x)**2 for r, x in zip(U[1], X[0])) - a[0]
    assert gain == saving(s) > 0 and extra == 2*s*(3*s - 2) > 0
    if d == 13:
        p = 4 * (mean(b) - C) / gain
        assert 108 < p < 109
        print("d=13 switch at C requires infeasible p =", p)
        return 0
    tests = 0
    for gap in (0, F(1, K**4), F(1, K**3), F(1, K**2)):
        budget = C - gap
        p = 4 * (mean(b) - budget) / gain
        assert 0 < p < 1 and mean(b) - p*gain/4 == budget
        for bits in (0, 1, 2*(d+5), 3*(d+5), 4*(d+5), 4*(d+5)+3):
            unit = F(1, 2**bits)
            rounded = ceil(p / unit) * unit
            assert 0 <= rounded - unit < p <= rounded <= 1
            assert mean(b) - rounded * gain / 4 <= budget
            assert mean(b) - (rounded - unit) * gain / 4 > budget
            first = mean(a) + rounded * extra / 4
            assert first >= max(unit / 4, gap + F(1, 7252*T*T))
            assert first <= mean(a) + (p + unit)/2
            tests += 1
    return tests


if __name__ == "__main__":
    words = tables()
    splits()
    assert saving(F(1)) == F(109400, 3286969)
    assert F(5438**2, 4**16) < F(1, 100)
    assert saving(F(99, 100)) > F(1, 32)
    assert 128 * (F(234125, 7252*10000) + F(1, (32*2**16)**2)) < 1
    for d in range(41):
        exact(words, d)
    print("41 widths each for exact-first local and rounded joint codes")
    sizes = (*range(13, 41), 50, 252)
    count = sum(switch(words, d) for d in sizes)
    print(count, "fair-bit checks at d=14..40,50,252 with four gaps and six bit caps")
