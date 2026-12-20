"""Small finite checks for entropy.md. Standard library only."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, lcm
from random import Random


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def transpose(a):
    return list(zip(*a))


def walsh(n):
    return [[1 - 2 * ((x & y).bit_count() & 1) for y in range(n)] for x in range(n)]


def skew(n):
    if n == 1:
        return [[1]]
    a = skew(n // 2)
    b = [list(x) for x in zip(*a)]
    return [x + x for x in a] + [[-u for u in x] + x for x in b]


def independent(rows, binary):
    basis = {}
    positions = []
    for i, row in enumerate(rows):
        x = list((v % 2 if binary else Fraction(v)) for v in row)
        for j, u in enumerate(x):
            if not u:
                continue
            if j not in basis:
                basis[j] = x if binary else [v / u for v in x]
                positions.append(i)
                break
            x[:] = [(v ^ b) if binary else v - u * b for v, b in zip(x, basis[j])]
    return positions


def expand_binary(rowvectors, n):
    span = {tuple([0] * n): 0}
    for j, row in enumerate(rowvectors):
        span.update(
            {
                tuple(a ^ b for a, b in zip(x, row)): m + (1 << j)
                for x, m in span.items()
            }
        )
    return span


def replay_words(a, dlt, ii, scale, rng):
    """Use 32 L² ceil(log₂(4d)) samples, a little more than the proof."""
    d = len(a)
    draws = 32 * scale * scale * (4 * d - 1).bit_length()
    decoded = []
    for i in ii:
        choices = []
        for row in a:
            coef = dot(dlt[i], row)
            choices.extend([row if coef >= 0 else [-x for x in row]] * abs(coef))
        choices += [[0] * d] * (scale * d - len(choices))
        assert len(choices) == scale * d
        tally = [0] * d
        for _ in range(draws):
            sampled = rng.choice(choices)
            for j, x in enumerate(sampled):
                tally[j] += x
        rec = [round(Fraction(scale * x, draws)) for x in tally]
        assert rec == list(dlt[i])
        decoded.append([x % 2 for x in rec])
    return decoded


def check(a, b, exhaustive, rng=None):
    d = len(a)
    for matrix in (a, b):
        assert all(
            dot(x, y) == d * (i == j)
            for i, x in enumerate(matrix)
            for j, y in enumerate(matrix)
        )
    dlt = [[(x - y) // 2 for x, y in zip(row, alt)] for row, alt in zip(a, b)]
    e = [[x % 2 for x in row] for row in dlt]
    ii = independent(e, True)
    jj = independent(transpose(e), True)
    t = len(ii)
    real = len(independent(dlt, False))
    k_times_d = sum(map(sum, e))
    assert len(jj) == t <= real and real * d <= 4 * k_times_d * t
    assert not t or k_times_d >= d
    for mat, target, diff in (
        (a, b, dlt),
        (transpose(a), transpose(b), transpose(dlt)),
    ):
        w = [sum(map(abs, row)) for row in diff]
        u = [min((r for r, x in zip(w, col) if x), default=0) for col in zip(*diff)]
        den = lcm(*(x for x in w if x))
        sigma = sum(den // x for x in u if x)
        assert sigma <= den * t
        inputs = product((-1, 1), repeat=d) if exhaustive else target
        for z in inputs:
            c = [dot(row, z) for row in diff]
            assert sum((den // r) * v * v for r, v in zip(w, c) if r) <= d * sigma
        for x, y in zip(diff, target):
            coef = [dot(x, row) for row in mat]
            assert coef == [-dot(y, row) for row in diff]
            assert sum(map(abs, coef)) ** 2 <= d * k_times_d * t
    if rng and t:
        scale = isqrt((k_times_d * t - 1) // d) + 1
        rows = replay_words(a, dlt, ii, scale, rng)
        cols = replay_words(transpose(a), transpose(dlt), jj, scale, rng)
        span = expand_binary([[row[j] for j in jj] for row in rows], t)
        full = expand_binary(rows, d)
        inverse = {m: row for row, m in full.items()}
        assert [list(inverse[span[x]]) for x in zip(*cols)] == e
    return (k_times_d, t, real)


def hadamards4():
    rows = list(product((-1, 1), repeat=4))

    def visit(a):
        if len(a) == 4:
            yield a
        else:
            for row in rows:
                if not any(dot(x, row) for x in a):
                    yield from visit(a + [row])

    return visit([])


def main():
    for center in (walsh, skew):
        a = center(4)
        totals = Counter(check(a, b, True) for b in hadamards4())
        print(
            center.__name__,
            "order 4 alternatives",
            sum(totals.values()),
            "minimum nonzero",
            sorted((t, r, v) for (s, t, r), v in totals.items() if s == 4),
        )
    rng = Random(20261220)
    n = 16
    a = walsh(n)
    b = [row[:] for row in a]
    # Nested row cosets paired with disjoint column cosets.
    for i in range(1, 5):
        for x in range(1 << i):
            for y in range(1 << (i - 1), n, 1 << i):
                b[x][y] *= -1
        print("switch", i, check(a, b, False, rng))
    z = skew(n)
    alt = [[-v for v in row] for row in zip(*z)]
    print("skew diagonal", check(z, alt, False, rng))


if __name__ == "__main__":
    main()
