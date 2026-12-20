"""Sign after recovering both axes, then check every partial transform.

Exact replay with supplied signed labels and exceptional lines. Dense checks
are test oracles. Integer units represent fifths at temperature 5 log 2.
"""

from itertools import combinations
from math import isqrt, prod

from compact_check import Node, bound, ch, cost, dense

d = 64
J = range(d)
x = [(13 * r + 7) % d for r in J]
y = [(29 * j + 2) % d for j in J]
a = [(-1) ** (r % 3) for r in J]
b = [(-1) ** (j % 5) for j in J]


def walsh():
    # compact_check splits the high input bit against the low output bit.
    H = tree = Node()
    for _ in range(4):
        tree = Node(H, [tree, tree])
    return Node(H, [tree, tree], rp=[int(f"{r:06b}"[::-1], 2) for r in J])


def fixture(offset):
    # offset=0 has the two order-64 switches from separation.py.
    # offset=3 puts all exceptional columns inside the first switch.
    R = [r for r in J if 20 <= x[r] < 24]
    C = [j for j in J if y[j] in range(48 + offset, 64, 4)]
    A = [[a[r] * b[j] * (-1) ** bin(x[r] & y[j]).count("1") for j in J] for r in J]
    base = [row[:] for row in A]
    for r in R:
        for j in J:
            if y[j] & 3 == 3:
                A[r][j] *= -1
    for j in C:
        for r in J:
            if x[r] & 12 == 12:
                A[r][j] *= -1
    assert sum(A[r][j] != base[r][j] for r in R for j in C) == (16 if offset else 0)
    assert all(sum(u * v for u, v in zip(p, q)) == 0 for p, q in combinations(A, 2))
    rows = {tuple(s * v for v in row) for row in A for s in (-1, 1)}
    assert any(tuple(map(prod, zip(*t))) not in rows for t in combinations(A, 3))
    return A, R, C


def replay(H, offset):
    A, R, C = fixture(offset)
    raw = [
        [2 * b[j] if (7 * j + 3) % d < 25 else 0 for j in J],
        [3 * a[j] if (j + 31) % d < 25 else 0 for j in J],
        [4 if j == C[0] else -3 if j == C[1] else 0 for j in J],
        [7 if j == C[2] else 0 for j in J],
        [0] * d,
    ]
    norms = [isqrt(sum(v * v for v in row)) for row in raw]
    V = [[5 * v // (n or 1) for v in row] for row, n in zip(raw, norms)]
    assert all(n * n == sum(v * v for v in row) for row, n in zip(raw, norms))
    assert all(sum(v * v for v in row) == (25 if n else 0) for row, n in zip(V, norms))

    def reserve(row, cols):
        return prod(ch(row[j]) for j in cols)

    ordinary = [x[t] for t in J if t not in R]
    U, W = [], []
    for row in V:
        weight = reserve(row, C)
        for r in [None] + R:
            u, w = [0] * d, [0] * d
            for j in J:
                if j not in C:
                    u[y[j]] = row[j] * (b[j] if r is None else A[r][j])
            for t in ordinary if r is None else [0]:
                w[t] = weight
            U.append(u)
            W.append(w)
    budget = d * sum(prod(map(ch, row)) for row in V)
    assert bound(W, U) == budget
    signs, out = H.select(U, W)
    mask = [0 if j in C else signs[y[j]] for j in J]
    Z = []
    for i in range(len(V)):
        k = i * (1 + len(R))
        Z.append(
            [out[k + 1 + R.index(r)][0] if r in R else a[r] * out[k][x[r]] for r in J]
        )
    assert Z == dense(A, V, mask)
    energy = cost(W, out)
    assert (
        energy
        == sum(reserve(row, C) * sum(map(ch, z)) for row, z in zip(V, Z))
        <= budget
    )
    for h, j in enumerate(C):

        def trial(s):
            T = [[z[r] + s * row[j] * A[r][j] for r in J] for row, z in zip(V, Z)]
            e = sum(reserve(row, C[h + 1 :]) * sum(map(ch, t)) for row, t in zip(V, T))
            return e, s, T

        plus, minus = trial(1), trial(-1)
        assert plus[0] + minus[0] == 2 * energy
        energy, mask[j], Z = min(plus, minus, key=lambda t: t[0])
        assert Z == dense(A, V, mask)

    assert all(s in (-1, 1) for s in mask)
    assert [[z * n for z in row] for row, n in zip(Z, norms)] == [
        [5 * v for v in row] for row in dense(A, raw, mask)
    ]
    # cosh(18 log 2) excludes 18. Since log 2 >= 2/3 and 2md >= 512,
    # (17/5)^2 < 12 <= 2 log(2md). Divide by sqrt(d) for normalized H.
    assert energy == sum(sum(map(ch, row)) for row in Z) <= budget < ch(18)
    peaks = [max(map(abs, row)) for row in Z]
    assert max(peaks) <= 17 and peaks[-1] == 0
    print("offset", offset, "inserted", [mask[j] for j in C], "peaks /5", peaks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    H = walsh()
    for offset in (0, 3):
        replay(H, offset)
