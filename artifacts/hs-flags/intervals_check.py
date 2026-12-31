"""Exact finite checks of the transitions in intervals.md."""

from collections import Counter
from itertools import combinations, permutations


def subsets(word, size):
    for indices in combinations((i for i in range(word.bit_length()) if word >> i & 1), size):
        yield sum(1 << i for i in indices)


def parts(word):
    item = word
    while True:
        yield item
        if not item:
            return
        item = (item - 1) & word


def law(m, t, edge=False):
    full = (1 << m) - 1
    return Counter((x, x ^ change) for x in range(1 << m)
                   for chosen in subsets(full, t)
                   for change in ([chosen] if edge else parts(chosen)))


def same(got, expected):
    assert got.keys() == expected.keys()
    a, b = sum(got.values()), sum(expected.values())
    assert all(got[p] * b == expected[p] * a for p in got)
    return a


def controls():
    # Four axes in ordered pairs and a leftover. Ignore order inside pairs.
    # Each such partition has the same number of permutations.
    m, t = 5, 2
    full = (1 << m) - 1
    counts = Counter()
    for first in subsets(full, t):
        for second in subsets(full ^ first, t):
            for marks in range(1 << m):
                for baseline in range(1 << m):
                    for multiplier in (0, first, second, first | second):
                        x = baseline ^ (marks & multiplier)
                        for block in (first, second):
                            counts[x, x ^ (marks & block)] += 1
    return same(counts, law(m, t))


def nested():
    # Use permutations to select the nested free sets. Each chain occurs twice.
    counts, edges = Counter(), Counter()
    for a, b, c, _ in permutations((1, 2, 4, 8)):
        for s1 in range(16):
            for draw2 in parts(a | b | c):
                s2 = s1 ^ draw2
                for draw3 in parts(a | b):
                    s3 = s2 ^ draw3
                    counts[s2, s3] += 1
                    for flip in (a, b):
                        edges[s3, s3 ^ flip] += 1
    target = law(4, 1, edge=True)
    assert len(target) == 64 and set(target.values()) == {1}
    return same(counts, law(4, 2)), same(edges, target)


def walsh():
    for d in (4, 8, 16, 32):
        sums = [sum((-1 if j == 0 else 1) * (-1) ** ((i & j).bit_count())
                    for j in range(d)) for i in range(d)]
        assert sums == [d - 2] + [-2] * (d - 1)


if __name__ == "__main__":
    walsh()
    print("ordered partitions with controls", controls())
    print("nested resampling and edge", *nested())
