"""Exact cosh comparisons at temperature 4 ln 2 on norm-four rows."""

from fractions import Fraction as F
from itertools import product
from math import prod


def chi(a, b):
    return 1 - 2 * ((a & b).bit_count() & 1)


def C(z):
    return F((1 << (2 * abs(z))) + 1, 1 << (abs(z) + 1))


def mean(xs):
    xs = list(xs)
    return sum(xs, F(0)) / len(xs)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def walsh(x):
    return [dot(x, [chi(a, b) for b in range(len(x))]) for a in range(len(x))]


def transpose(x):
    return list(map(list, zip(*x)))


def colsign(X, s):
    return [[x * y for x, y in zip(row, s)] for row in X]


def tocode(row):
    return sum((v < 0) << j for j, v in enumerate(row))


def basis(rows):
    pivots = {}
    for x in rows:
        while x and x.bit_length() in pivots:
            x ^= pivots[x.bit_length()]
        if x:
            pivots[x.bit_length()] = x
    return sorted(pivots.values())


def matrices(H):
    n = len(H)
    V = [tocode([a * r[0] * b * H[0][0] for a, b in zip(r, H[0])]) for r in H]
    assert all(dot(x, y) == n * (i == j) for i, x in enumerate(H) for j, y in enumerate(H))
    print("order, dephased rank", n, len(basis(V)))
    print(
        "first triple closure failure",
        next(
            ((i, j, k) for i, j, k in product(range(n), repeat=3) if V[i] ^ V[j] ^ V[k] not in V),
            None,
        ),
    )
    return V


def shift(A, B, w):
    global comparisons
    n = len(A[0])
    scores = [
        sum(wi * sum(a[t] * b[t ^ u] for t in range(n)) for wi, a, b in zip(w, A, B))
        for u in range(n)
    ]
    u = 0
    for p in range(n.bit_length() - 2, -1, -1):

        def cell(a, j):
            return mean(a[j << p : (j + 1) << p])

        def score(v):
            return sum(
                wi * sum(cell(a, t) * cell(b, t ^ v) for t in range(n >> p))
                for wi, a, b in zip(w, A, B)
            ) * (1 << p)

        s = [score((u >> p) + bit) for bit in (0, 1)]
        for bit in (0, 1):
            v = u + (bit << p)
            assert isinstance(s[bit], F)
            assert s[bit] == mean(scores[v : v + (1 << p)])
            comparisons += 1
        u += int(s[1] < s[0]) << p
    assert scores[u] <= mean(scores)
    return u


def raw(X, w):
    if len(X[0]) == 1:
        return [1], X
    h = len(X[0]) // 2
    L = [x[:h] for x in X]
    R = [x[h:] for x in X]
    left_signs, P = raw(L, [wi * prod(map(C, x)) for wi, x in zip(w, R)])
    r, Q = raw(R, [wi * mean(map(C, x)) for wi, x in zip(w, P)])
    u = shift([list(map(C, x)) for x in P], [list(map(C, x)) for x in Q], w)
    s = left_signs + [v * chi(u, t) for t, v in enumerate(r)]
    Y = [walsh(x) for x in colsign(X, s)]
    assert sum(wi * mean(map(C, y)) for wi, y in zip(w, Y)) <= sum(
        wi * prod(map(C, x)) for wi, x in zip(w, X)
    )
    return s, Y


def run(X, H, groups):
    global comparisons
    comparisons = 0
    n = len(H)
    assert all(dot(x, x) in (0, 16) for x in X)
    total = sum(prod(map(C, x)) for x in X)
    accum = [[0] * n for _ in X]
    mask = [None] * n
    done = set()
    for cols, labels, signs, nw in groups:
        done.update(cols)
        new = [[0] * nw for _ in X]
        for xx, x in zip(new, X):
            for j, k in cols.items():
                xx[k] = x[j]
        W = [prod(C(x[j]) for j in range(n) if j not in done) for x in X]
        ms, Q = raw(new, [w * mean(map(C, z)) for w, z in zip(W, accum)])
        A = [[sum(C(v) for v, a in zip(z, labels) if a == b) for b in range(nw)] for z in accum]
        B = [list(map(C, y)) for y in Q]
        shiftid = shift(A, B, W)

        def update(g):
            return [
                [z[t] + g * signs[t] * q[labels[t] ^ shiftid] for t in range(n)]
                for z, q in zip(accum, Q)
            ]

        def loss(Z):
            return sum(w * mean(map(C, z)) for w, z in zip(W, Z))

        cost = [loss(update(g)) for g in (1, -1)]
        assert mean(cost) <= total
        sign = 1 if cost[0] <= cost[1] else -1
        accum = update(sign)
        total = min(cost)
        for j, k in cols.items():
            mask[j] = ms[k] * sign * chi(k, shiftid)
        print("shift sign + -", shiftid, sign, *cost)
    assert accum == [[dot(row, x) for row in H] for x in colsign(X, mask)]
    print("mask", mask)
    print("peaks", [max(map(abs, x)) for x in accum], "scores checked", comparisons)


N = 8
P = [0, 2, 1, 3, 4, 5, 6, 7]
H = [
    [chi(t, j) for j in range(N)] + [g * chi(P[t], j) for j in range(N)]
    for g in [1, -1]
    for t in range(N)
]
V = matrices(H)
groups = [
    ({j: j for j in range(N)}, list(range(N)) * 2, [1] * (2 * N), N),
    ({j + N: j for j in range(N)}, P * 2, [1] * N + [-1] * N, N),
]
X = [
    [1] * 16,
    [1 - 2 * ((0x37D2 >> j) & 1) for j in range(16)],
    [2 if j in {1, 4, 8, 14} else 0 for j in range(16)],
    [0] * 16,
]
run(X, H, groups)


def embed(H):
    n = len(H)
    T = transpose(H)
    U = basis(tocode(x) for x in T)
    D = {0: 0}
    for i, x in enumerate(U):
        D.update({t ^ x: y + (1 << i) for t, y in D.items()})
    groups = [
        (
            {j: D[tocode(x)] for j, x in enumerate(T)},
            [sum(((x >> j) & 1) << i for i, x in enumerate(U)) for j in range(n)],
            [1] * n,
            1 << len(U),
        )
    ]
    return groups


run(X, H, embed(H))
g = embed(H)
D, L, T, nw = g[0]
parts = [({0: 0}, [0] * 16, [1] * 16, 1), ({j: k for j, k in D.items() if j != 0}, L, T, nw)]
run(colsign(X, [-1] + [1] * 15), H, parts)
