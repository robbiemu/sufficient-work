"""Small exact checks for verification.md and pairs.md. Python 3.12+."""

from itertools import combinations, product
from math import sumprod


def bit(x, y):
    return (x & y).bit_count() % 2


def walsh(n):
    return [[1-2*bit(x, y) for y in range(n)] for x in range(n)]


def gram(A):
    assert {abs(x) for row in A for x in row} == {1}
    assert all(sumprod(r, s) == len(A) * (i == j)
               for i, r in enumerate(A) for j, s in enumerate(A))


def lift(public, tables):
    n = len(public)
    L = range(n)
    D = [[public[(i+j) % n][r] * tables[j][(i+j) % n][s]
          for j in L for s in L] for i in L for r in L]
    gram(D)
    assert all(sum(row) == n for row in D) == all(
        list(map(sum, C)) == list(map(sum, public)) for C in tables)
    return D


def lifted_changes():
    for n in (2, 4, 8):
        base = walsh(n)
        inputs = [base]*n
        D = lift(base, inputs)
        for j in range(n):
            inputs[j] = [[v * (-1)**(k == j) for k, v in enumerate(row)] for row in base]
            other = lift(base, inputs)
            diff = {(i, k) for i, row in enumerate(D)
                    for k, v in enumerate(row) if v != other[i][k]}
            assert diff == {(i, n*j+j) for i in range(n*n)}
            inputs[j] = base
        if n == 4:
            inputs[1] = [base[i] for i in (0, 2, 1, 3)]
            other = lift(base, inputs)
            diff = {(i, k) for i, row in enumerate(D)
                    for k, v in enumerate(row) if v != other[i][k]}
            assert diff == set(product(range(8), (5, 6)))
            assert all(sum(row) == 4 for row in other)


def span(basis):
    space = {0}
    for x in basis:
        space |= {x ^ y for y in space}
    return space


def encode(p, b):
    return sum(p << (3*i) for i in range(3) if b >> i & 1)


def labels(g, x):
    return [bit(x, y) ^ (g >> y & 1) for y in range(4)]


def pair_schedules():
    # One observed frequency at each included row. b(y)=(1,y0,y1).
    b = [1+2*y for y in range(4)]
    rejected = predicted = 0
    for g, x in product(range(16), range(4)):
        h = labels(g, x)
        for freq in product(range(-1, 4), repeat=4):
            rows = [i for i, v in enumerate(freq) if v != -1]
            p = {i: 2*freq[i] + 1 - bit(i, freq[i]) for i in rows}
            assert all(bit(p[i], b[i]) for i in rows)
            swaps = {(i, j) for i, j in combinations(rows, 2)
                     if h[i] != h[j] and bit(p[i], b[j]) and bit(p[j], b[i])}
            literal = {(i, j) for i, j in combinations(rows, 2)
                       if h[i] != h[j] and all(
                           h[i] ^ h[j] ^ bit(i ^ j, v) for v in (freq[i], freq[j]))}
            assert swaps == literal
            if swaps:
                rejected += 1
                continue
            spaces = [span(encode(p[i], b[i]) for i in rows if h[i] == t) for t in range(2)]
            for i in rows:
                possible = {t for t, space in enumerate(spaces)
                            if any(bit(v, b[i]) and encode(v, b[i]) in space for v in range(8))}
                assert possible == {h[i]}
                predicted += 1
    assert (rejected, predicted) == (15208, 74080)
    print("opposite switches found, predicted labels", rejected, predicted)


def quadratic(n):
    rows = list(product(range(n), repeat=2))
    def A(r, c):
        x, y = r
        u, v = c
        return (-1)**(bit(x, y) ^ bit(x, u) ^ bit(y, v) ^ bit(u, v))

    for x, y in rows:
        assert sum(A((x, y), c) for c in rows) == n
    probes = {r: {(0, 0), (0, x) if bit(x, y) else (y, 0)} for r in rows for x, y in [r]}
    for r, t in combinations(rows, 2):
        assert any(A(r, c) == A(t, c) for c in probes[r] | probes[t])


if __name__ == "__main__":
    lifted_changes()
    pair_schedules()
    for width in (2, 4, 8, 16):
        quadratic(width)
    print("lifts through 64, quadratic exchanges through 256 passed")
