"""Independent integer frame count and a rectangular rational lift."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def tr(M):
    return list(zip(*M, strict=True))


def mul(A, B):
    cols = tr(B)
    return [[dot(x, y) for y in cols] for x in A]


def sub(A, B):
    return [[a - b for a, b in zip(x, y, strict=True)] for x, y in zip(A, B, strict=True)]


def square(M):
    return sum(dot(row, row) for row in M)


def census():
    axes = [[int(i == j) for j in range(4)] for i in range(4)]
    lines = axes + [[a + s * b for a, b in zip(x, y)]
                    for x, y in combinations(axes, 2) for s in (-1, 1)]
    frames = []
    for x, y in combinations(lines, 2):
        if dot(x, y):
            continue
        # Twice the Gram of the normalized pair and the number of tilted columns.
        P = [[sum(2 * z[i] * z[j] // dot(z, z) for z in (x, y))
              for j in range(4)] for i in range(4)]
        frames.append((P, dot(x, x) + dot(y, y) - 2))
    counts = Counter()
    for (P, a), (Q, b) in product(frames, repeat=2):
        C = sub(mul(P, Q), mul(Q, P))  # 4K
        f = square(C)
        if not f:
            continue
        G = mul(C, tr(C))
        q = square(G)
        # ||C||_*^2 = 2f + sqrt(8(f^2 - 2q)).
        gap = 16 * (a + b) ** 2 - 2 * f
        assert gap >= 0 and gap**2 >= 8 * (f**2 - 2 * q)
        contact = gap**2 == 8 * (f**2 - 2 * q)
        maximal = mul(G, C) == [[4 * v for v in row] for row in C]
        assert not contact or maximal
        assert not maximal or f in (8, 16)
        p = f // 8 if maximal else 0
        assert (gap == 0) == (contact and p == 1)
        counts[p, contact] += 1
    print("frames", len(frames), "noncommuting ordered pairs", sum(counts.values()))
    print("failed spectral test", counts[0, False])
    for p in (1, 2):
        print("p", p, "passed", counts[p, True] + counts[p, False],
              "displayed contacts", counts[p, True])


def lift():
    L = [[F(v, 2) for v in row] for row in
         [[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]]]
    R = [[1, 0, 0], [0, F(3, 5), F(4, 5)], [0, F(-4, 5), F(3, 5)]]
    G = [[1, 0, -8], [0, 1, -8], [0, 0, 8]]
    inv = [[1, 0, 1], [0, 1, 1], [0, 0, F(1, 8)]]
    for M, N in [(L, tr(L)), (R, tr(R)), (G, inv)]:
        assert mul(M, N) == [[int(i == j) for j in range(len(M))] for i in range(len(M))]
    A = [[F(1, 2), F(s, 2), (1 + s) // 2] for s in (1, -1, 1, -1)]
    B = [[F(-15, 2), F(109, 25), F(62, 25)], [F(-15, 2), 4, 2], [8, -4, -2]]
    X = mul(mul(L, A), G)
    Y = mul(mul(inv, B), tr(R))
    assert X == [[1, 0, 0], [0, 1, 0], [0, 0, 0], [0, 0, 0]]
    assert Y == [[F(1, 2), F(3, 5), 0], [F(1, 2), 0, 0], [1, F(-1, 2), F(1, 4)]]
    target = tr(mul(A, B))
    means = [[0] * 4 for _ in range(3)]
    losses = [0, 0]
    cells = [(i, j, y) for i, row in enumerate(Y) for j, y in enumerate(row) if 0 < abs(y) < 1]
    for bits in product((0, 1), repeat=len(cells)):
        V = [row[:] for row in Y]
        mass = prod(abs(y) if b else 1 - abs(y) for b, (_, _, y) in zip(bits, cells))
        for b, (i, j, y) in zip(bits, cells):
            V[i][j] = b if y > 0 else -b
        decoded = tr(mul(mul(tr(L), mul(X, V)), R))
        for j, row in enumerate(decoded):
            for i, z in enumerate(row):
                means[j][i] += mass * z
                losses[int(j > 0)] += mass * (z - target[j][i]) ** 2
    assert means == [list(row) for row in target]
    assert losses == [F(1, 2), F(6, 25)]
    print("rectangular lift", 2 ** len(cells), "draws, restored means exact, losses", *losses)


if __name__ == "__main__":
    assert __debug__
    census()
    lift()
