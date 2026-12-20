"""Exact contraction loss at the nonzero stacked-determinant boundary."""

from collections import Counter
from itertools import product


def multiply(x, y, q, g):
    z = 0
    while y:
        if y & 1:
            z ^= x
        x <<= 1
        if x & q:
            x ^= g
        y >>= 1
    return z


def rank(vs):
    pivots = {}
    for x in vs:
        while x:
            i = x.bit_length()
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


for m, g in ((2, 7), (3, 11), (4, 19), (5, 37)):
    q = 1 << m
    mul = [[multiply(x, y, q, g) for y in range(q)] for x in range(q)]
    assert all(sorted(row) == list(range(q)) for row in mul[1:])
    b = q // 2
    spaces = []
    for j in range(b):
        space = []
        for i in range(m):
            x = 1 << i
            y = mul[x][x]
            space.append((x ^ y, mul[2 * j][x] ^ mul[2 * j + 1][y]))
        assert rank([a | (c << m) for a, c in space]) == m
        spaces.append(space)
    # Last coefficient of every block is zero. All q choices for t3 agree.
    losses = Counter()
    for t1, t2 in product(range(q), repeat=2):
        loss = sum(m - rank([mul[t1][a] ^ mul[t2][c] for a, c in space]) for space in spaces)
        losses[loss] += q
    assert min(losses) == b - 1
    print(f"m={m} q={q} b={b} r={m * b} loss_counts={dict(sorted(losses.items()))}")
