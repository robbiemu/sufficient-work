"""Exact paired-column replay for the changed diagonal and its control."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def basis(n, j):
    return [int(i == j) for i in range(n)]


def scale(c, row):
    return [c * x for x in row]


def rank(rows):
    pivots = {}
    for row in rows:
        r = list(map(Q, row))
        for i in range(len(r)):
            if not r[i]:
                continue
            if i not in pivots:
                pivots[i] = scale(1 / r[i], r)
                break
            r = [x - r[i] * y for x, y in zip(r, pivots[i])]
    return len(pivots)


n, s, m, h = 5, 10, 15, 7  # h indexes the eighth edge
a, b = Q(1, 2), Q(1, 128)
edges = list(combinations(range(n), 2))
D = [[int(i == u) - int(i == v) for i in range(n)] for u, v in edges]
assert D[h] == [y - x for x, y in zip(D[1], D[2])]


def factors(c, merge):
    """Each channel is one weight column and one concatenated private row."""
    for j in range(s):
        e = basis(s, j)
        if merge and j == h:
            yield scale(c[h], e) + scale(-1, D[h]), scale(1 - b, e) + e
            continue
        yield e + [0] * n, scale(a, e) + scale(c[j], e)
        correction = {1: -1, 2: 1, h: -1}.get(j, 0)
        shift = scale(correction, basis(s, h))
        yield [0] * s + D[j], [b * x + y for x, y in zip(e, shift)] + shift


def draws(row):
    def letters(x):
        if x in (-1, 0, 1):
            return [(x, Q(1))]
        return [(0, 1 - abs(x)), (1 if x > 0 else -1, abs(x))]

    for atom in product(*(letters(x) for x in row)):
        values, masses = zip(*atom)
        yield values, prod(masses)


def decode(rows):
    # Use the same weight letters in both products.
    return [sum(r[i] * r[m + t] for r in rows) for t in range(2) for i in range(m)]


def replay(c, merge, expected_rank, expected_n2):
    channels = list(factors(c, merge))
    k = len(channels)
    assert k == 20 - int(merge)
    assert all(len(x) == m and len(y) == 2 * s for x, y in channels)
    assert all(abs(v) <= 1 for x, y in channels for v in x + y)
    assert sorted(set(c)) == c and 0 < c[0] and c[-1] < 1
    assert a * a + n * b * b < 1
    X, Y = zip(*channels)
    assert rank(X) == 14 and rank(Y) == expected_rank
    projected = [[y[j] - a * y[s + j] / c[j] for j in range(s)] for y in Y]
    assert rank(projected) == expected_rank - s
    assert rank([r[:h] + r[h + 1:] for r in projected]) == 9
    bits = 2 * sum(len(x) + len(y) for x, y in channels)
    assert bits == (1330 if merge else 1400)
    losses = [Q(0), Q(0)]
    atoms = 0
    for j in range(s):
        rows = [x + [y[j], y[s + j]] for x, y in channels if y[j] or y[s + j]]
        e = basis(s, j)
        target = scale(a, e) + scale(b, D[j]) + scale(c[j], e) + [0] * n
        assert decode(rows) == target
        means = [Q(0)] * (2 * m)
        total = Q(0)
        for atom in product(*(draws(r) for r in rows)):
            samples, masses = zip(*atom)
            p = prod(masses)
            total += p
            atoms += 1
            for i, (z, t) in enumerate(zip(decode(samples), target)):
                assert z == 0 or (abs(z) == 1 and z * t > 0)
                means[i] += p * z
                losses[i // m] += p * (z - t) ** 2
        assert total == 1 and means == target
    assert sum(x * (1 - x) for x in c) == expected_n2
    assert losses == [Q(10875, 4096), expected_n2]
    print(c[h], k, bits, rank(X), rank(Y), atoms, *losses)


print("c8 width bits rankX rankY paired-column-atoms D1 D2")
diagonal = [Q(j, 16) for j in range(1, s + 1)]
replay(diagonal, False, 20, Q(495, 256))
assert diagonal[h] * (1 - b) == a - Q(1, 256)
diagonal[h] = Q(64, 127)
for merged in (False, True):
    replay(diagonal, merged, 19, Q(7983791, 4129024))
