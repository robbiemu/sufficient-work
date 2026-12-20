"""Exact order-four greedy paths, shell counts and the suffix weight inequality."""

from collections import Counter
from fractions import Fraction
from itertools import product

from check_cofactors import CELLS, D, extend


def bit_table(table):
    return sum(1 << (i * D + j) for i, j in CELLS if table[i][j] < 0)


def walk(tables, depths, depth=0):
    n = len(tables)
    if n == 1:
        depths[depth] += 1
        return
    ones = [sum((v >> i) & 1 for v in tables) for i in range(D * D)]
    minorities = [min(count, n - count) for count in ones]
    most = max(minorities)
    pivot = minorities.index(most)
    assert 4 * D * most >= n
    center = sum(1 << i for i, count in enumerate(ones) if 2 * count > n)
    inside = sum((v ^ center).bit_count() * n <= 2 * most * D * D for v in tables)
    assert 2 * inside >= n
    for bit in (0, 1):
        child = [v for v in tables if (v >> pivot) & 1 == bit]
        assert 0 < len(child) <= n - most
        walk(child, depths, depth + 1)


def suffix_test():
    # beta is the maximum of |S intersect suffix|/suffix length.
    # The inequality is linear in the weights, so testing the suffix basis suffices.
    for chosen in product((0, 1), repeat=D):
        hits = [sum(chosen[-s:]) for s in range(1, D + 1)]
        den, num = max(enumerate(hits, 1), key=lambda pair: Fraction(pair[1], pair[0]))
        for s, actual in enumerate(hits, 1):
            assert actual * den <= num * s
        for weights in product(range(D + 1), repeat=D):
            if any(x > y for x, y in zip(weights, weights[1:])):
                continue
            assert den * sum(x * z for x, z in zip(weights, chosen)) <= num * sum(weights)
    # Without sorting a single early row can carry all of the cost.
    unsorted = (4, 0, 0, 0)
    assert 4 * unsorted[0] > sum(unsorted)


def main():
    tables = tuple(map(bit_table, extend((), tuple(product((-1, 1), repeat=D)))))
    assert len(set(tables)) == len(tables) == 768
    center = 0x6CA0
    assert center in tables
    counts = [
        sum(r * D < 2 * (v ^ center).bit_count() <= 2 * r * D for v in tables) for r in (4, 2, 1)
    ]
    assert counts == [213, 502, 52]
    boundary = sum((v ^ 0x6CA3).bit_count() <= D // 2 for v in tables)
    assert boundary == 4
    depths = Counter()
    walk(tables, depths)
    assert depths == {9: 256, 10: 512}
    suffix_test()
    print("shells", counts, "boundary", boundary, "greedy leaves", sorted(depths.items()))


if __name__ == "__main__":
    main()
