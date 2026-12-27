"""Independent split-bin count and finite dyadic order check."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, isqrt
from operator import mul


LAW = ((10, 53, 300), (11, 46, 50), (12, 40, 14),
       (13, 33, 5), (14, 27, 1))
RANKS = range(1, 65)


def half_counts(probes):
    # Bins 0..3. Reflect bins 7..4 to reuse this same table.
    counts = {(0, 0): 1}
    for j, n in enumerate(probes):
        result = Counter()
        for m in range(9 - n):
            factor = comb(8 - n, m)
            for (a, b), count in counts.items():
                if a + m <= 14:
                    result[a + m, b + j * m] += factor * count
        counts = result
    return counts


def census():
    free = half_counts((0,) * 4)
    keys = list(free)

    def completion(a, b, t, s):
        # Right side needs t-a marks at actual sum s-b.
        return t - a, 7 * (t - a) - (s - b)

    sizes = tuple(sum(free[a, b] * free[completion(a, b, t, s)] for a, b in keys)
                  for t, s, _ in LAW)
    assert sizes == (229303488, 24149773448, 172868284744, 175816756504, 35852375168)
    total = sum(w * count for (_, _, w), count in zip(LAW, sizes))
    assert total == 4611371862904
    # For each left state, precompute all possible weighted right completions.
    needs = [[(k, w) for t, s, w in LAW if (k := completion(a, b, t, s)) in free]
             for a, b in keys]
    groups = [[] for _ in range(14)]
    for p in product(range(9), repeat=4):
        if sum(p) <= 13:
            c = half_counts(p)
            left = [c[k] for k in keys]
            right = [sum(w * c[k] for k, w in row) for row in needs]
            groups[sum(p)].append((p, left, right))
    best, histograms, winners = total, 0, []
    for i in range(14):
        for p, left, _ in groups[i]:
            for q, _, right in groups[13 - i]:
                histograms += 1
                value = sum(map(mul, left, right))
                if value < best:
                    best, winners = value, []
                if value == best:
                    winners.append(p + q[::-1])
    assert histograms == 74880 and winners == [(5, 0, 0, 0, 0, 0, 0, 8)]
    assert best == 231449819300 and 20 * best > total
    assert 10**11 * best // total == 5019109848
    mean = sum(Fraction(w * count * comb(50, t), total * comb(64, t))
               for (t, _, w), count in zip(LAW, sizes))
    assert mean < Fraction(1, 20) and 10**8 * mean // 1 == 3886718
    print("Subset counts", sizes)
    print("Histograms", histograms, "minimizers", winners)
    print("Minimum avoidance", best, "/", total, "excess", Fraction(best, total) - Fraction(1, 20))
    print("Uniform fourteen mean", mean)


def level(r, marks):
    if r not in marks:
        return 81 - r
    return (0 if r <= 32 else 80) + sum((i <= 32) == (r <= 32) and i <= r for i in marks)


def inversions(order):
    return sum(i > j for i, j in combinations(order, 2))


def check_orders():
    assert inversions((7, 1, 4, 5, 6, 8, 3, 2)) == 15
    assert 1 - 2 * Fraction(504, 2016) == Fraction(1, 2)
    for i, j in combinations(RANKS, 2):
        for subset in ((), (i,), (j,), (i, j)):
            flip = (i in subset and i <= 32) or (j in subset and j > 32)
            assert (level(i, subset) < level(j, subset)) == flip
    # Minimize distance sum by size and bin sum on one side of the midpoint.
    # Reflection pairs ranks r and 65-r, with identical distances and bins.
    half = {(0, 0): (0, ())}
    for r in range(1, 33):
        distance = 64 - r
        for (t, s), (cost, rows) in list(half.items()):
            if t < 14:
                key = t + 1, s + (distance - 32) // 4
                half[key] = min(half.get(key, (10**6, ())), (cost + distance, rows + (r,)))
    bounds = [32*t + 4*s - t*t//4 for t, s, _ in LAW]
    assert bounds == [507, 506, 508, 506, 507]
    for (t, s, _), bound in zip(LAW, bounds):
        cost, marks = min(
            (c + d - a * (t - a), x + tuple(65 - r for r in y))
            for (a, b), (c, x) in half.items() if (t - a, s - b) in half
            for d, y in [half[t - a, s - b]]
        )
        levels = [level(r, marks) for r in RANKS]
        assert len(set(levels)) == 64 and 1 <= min(levels) <= max(levels) <= 96
        assert {r for r in RANKS if level(r, marks) != level(r, ())} == set(marks)
        order = sorted(RANKS, key=lambda r: -level(r, marks))
        assert inversions(order) == cost >= bound >= 505
        print("Marks", t, "bound", bound, "minimum", cost, "at", sorted(marks))


def squares(n):
    # Split each set bit into one or two integer squares. Omit zero entries.
    return [1 << (i // 2) for i in range(n.bit_length()) if n & (1 << i)
            for _ in range(1 + i % 2)]


def check_classifier():
    # Units 2^-34 throughout, including the query dot. The variable block
    # has squared length 4096^2 in these units.
    unit = 1 << 34
    delta, ell = unit // 128, unit // 64
    head = {i: delta * (i <= 16) + i * (1 << 13) for i in RANKS}
    assert sorted(RANKS, key=head.get, reverse=True) == [*range(16, 0, -1), *range(64, 16, -1)]
    assert (unit // 2)**2 + 2 * unit**2 == (3 * unit // 2)**2
    for i, a in head.items():
        fixed = (a, delta, -a // 2, ell, delta, ell)
        # A theta selects the star entry, and the matrix gradient has
        # a single nonzero entry ell at (i, star).
        residual, remainder = divmod(unit**2 - sum(x*x for x in fixed), 4096**2)
        assert remainder == 0
        h = isqrt(residual - 1)
        z = squares(residual - 1 - h*h)
        common = (*fixed, (-1)**i * h * 4096, *(x * 4096 for x in z))
        norm2 = sum(x*x for x in common)
        assert all(abs(x) % 4096 == 0 and abs(x) < 4096 * 2**24 for x in common)
        for k in range(1, 97):
            j = 8*k
            v = [3*j, *squares(4096**2 - (3*j)**2)]
            assert max(v) <= 4096 and norm2 + sum(x*x for x in v) == unit**2
            terms = (a // 2, -a // 2, v[0])
            assert 2 * sum(terms) == 3 * (2*j)
            assert all(x % 8 == 0 for x in terms)
            for n in range(1, 4):
                assert all(abs(sum(group)) < 8 * 2**24 for group in combinations(terms, n))
    assert 2 * 8 * 4096 * 2**12 == ell
    print("Head order and query norm checked. Exact units for 6144 candidate-level pairs.")


if __name__ == "__main__":
    assert __debug__
    census()
    check_orders()
    check_classifier()
