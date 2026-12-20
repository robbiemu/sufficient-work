"""Small exact checks for spread.md. Uses only Python's standard library."""

from collections import Counter
from itertools import combinations, product
from math import prod
from random import Random


def field_lines(q, modulus):
    def mul(x, y):
        z = 0
        while y:
            if y & 1:
                z ^= x
            y >>= 1
            x <<= 1
            if x >= q:
                x ^= modulus
        return z

    labels = [-1] * (q * q)
    for slope in range(q + 1):
        for t in range(1, q):
            point = t if slope == q else t * q + mul(t, slope)
            assert labels[point] == -1
            labels[point] = slope
    assert labels[0] == -1 and min(labels[1:]) == 0
    return labels


def check(q, modulus):
    d = q * q
    labels = field_lines(q, modulus)
    rng = Random(q)
    signs = [1] * (1 + q // 2) + [-1] * (q // 2)
    rng.shuffle(signs)
    assert sum(signs) == 1
    f = [1] + [signs[y] for y in labels[1:]]
    for y in range(d):
        assert sum(f[x] * f[x ^ y] for x in range(d)) == d * (y == 0)

    def corr(key):
        return sum(prod(f[x ^ y] for y in key) for x in range(d))

    cases = list(combinations(range(1, d), 3)) if q == 4 else [
        sorted(rng.sample(range(1, d), 3)) for _ in range(500)
    ]
    largest = 0
    for key in cases:
        quad = [0, *key]
        terms = Counter()
        removed = []
        for x in range(d):
            lines = tuple(sorted(labels[x ^ y] for y in quad))
            if -1 in lines or len(set(lines)) < 4:
                removed.append(prod(f[x ^ y] for y in quad))
            else:
                terms[lines] += 1
        assert len(removed) <= 4 + 6 * q
        assert max(terms.values(), default=0) <= 24
        assert sum(v * v for v in terms.values()) <= 24 * d
        kept = sum(v * prod(signs[j] for j in k) for k, v in terms.items())
        assert kept + sum(removed) == corr(quad)
        largest = max(largest, abs(corr(quad)))

    columns = rng.sample(range(d), 6)
    for coeff in product((-1, 0, 2), repeat=6):
        data = dict(zip(columns, coeff))
        exact = sum(sum(c * f[x ^ j] for j, c in data.items()) ** 4 for x in range(d))
        paired = d * (3 * sum(c**2 for c in coeff) ** 2 - 2 * sum(c**4 for c in coeff))
        distinct = sum(24 * prod(data[j] for j in key) * corr(key)
                       for key in combinations(columns, 4))
        assert exact == paired + distinct
    walsh = [sum((-1) ** bin(x & y).count("1") for y in range(8)) for x in range(d)]
    assert sum(bool(v) for v in walsh) == d // 8
    print(d, len(cases), "quadruples, max absolute sum", largest, "729 expansions passed")


if __name__ == "__main__":
    check(4, 0b111)
    check(8, 0b1011)
