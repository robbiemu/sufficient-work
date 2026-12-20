"""Small exact checks for parallel.md with bit 1 denoting a negative sign.

Run python3 -B parallel_check.py alongside the other checks in this folder.
The replay uses Python sets and dictionaries for small binary tries.
Dense comparisons run separately after each reconstruction.
"""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import prod
from random import Random

from compact_check import Node, bound, ch, cost, dense
from fingerprint_check import canonical, dot, refine, span


def rem(u, v):
    while u.bit_length() >= v.bit_length():
        u ^= v << (u.bit_length() - v.bit_length())
    return u


@lru_cache(None)
def hit(p, k, ell):
    if not p:
        return (0,)
    m = (2 * k * ell - 1).bit_length()
    q = 1 << m
    modulus = next(
        u for u in range(q, 2 * q) if all(rem(u, v) for v in range(2, 1 << (m // 2 + 1)))
    )

    def times(u, v):
        z = 0
        while u:
            if u & 1:
                z ^= v
            u >>= 1
            v <<= 1
        return rem(z, modulus)

    out = set()
    for x in range(q):
        for y in range(q):
            word = 0
            for j in range(p):
                word |= (y & 1) << j
                y = times(y, x)
            out.add(word)
    return tuple(sorted(out))


def attempt(n, read, L, stats):
    k = max(1, (n - 1).bit_length())
    z = [0] * n
    for w in range(k + L):
        where = {}
        for i, label in enumerate(z):
            if label in where:
                break
            where[label] = i
        if len(where) == n:
            break
        if w == k + L - 1:
            return None
        other = where[z[i]]
        j = next(y for y in range(n) if read(i, y) != read(other, y))
        z = [label | (read(t, j) << w) for t, label in enumerate(z)]
    assert z[0] == 0
    _, _, basis = canonical(z, w)
    G = span(basis)

    def pi(g, i):
        return where[g ^ z[i]]

    def origins(group):
        seen = set()
        reps = []
        for i in range(n):
            if i not in seen:
                reps.append(i)
                seen.update(pi(g, i) for g in group)
        return reps

    initial = origins(G)
    if len(initial) > L:
        return None
    probes = [pi(G[x], i) for i in initial for x in hit(len(basis), k, L // len(initial))]
    while True:
        if n > L * (1 << len(basis)):
            return None
        bad = next(
            (
                (i, j)
                for g in basis
                for i in probes
                for j in range(n)
                if read(pi(g, i), j) ^ read(i, j) ^ read(pi(g, 0), j)
            ),
            None,
        )
        if bad is None:
            break
        basis = refine(basis, pi, read, *bad)
        stats["cuts"] += 1
    group = span(basis)
    reps = origins(group)
    marked = [pi(g, i) for i in reps for g in [0] + basis]
    lookup = {pi(g, i): (u, h) for u, i in enumerate(reps) for h, g in enumerate(group)}
    labels = [sum(read(pi(g, 0), y) << j for j, g in enumerate(basis)) for y in range(n)]
    counts = Counter(labels)
    if any(counts[c] != len(reps) for c in range(len(group))):
        return None
    base = [[read(i, j) for j in range(n)] for i in reps]

    def predict(i, j):
        u, h = lookup[i]
        return base[u][j] ^ dot(h, labels[j])

    return predict, marked, len(reps)


def check_learning(matrix, L):
    n = len(matrix)
    stats = Counter()

    def raw(i, j):
        stats["reads"] += 1
        return matrix[i][j]

    left = [raw(i, 0) for i in range(n)]
    top = [raw(0, j) ^ left[0] for j in range(n)]

    def read(i, j):
        return raw(i, j) ^ left[i] ^ top[j]

    row = attempt(n, read, L, stats)
    col = attempt(n, lambda i, j: read(j, i), L, stats)
    assert row or col
    collect = []
    if row:
        collect.append(row[0])
    if col:
        collect.append(lambda i, j: col[0](j, i))
    if row and col:
        for i in row[1]:
            for j in range(n):
                bit = read(i, j)
                collect = [f for f in collect if f(i, j) == bit]
        for j in col[1]:
            for i in range(n):
                bit = read(i, j)
                collect = [f for f in collect if f(i, j) == bit]
        stats["cross"] += 1
    assert collect
    # Independent dense check of every remaining candidate and both group indices.
    B = [[v ^ left[i] ^ top[j] for j, v in enumerate(r)] for i, r in enumerate(matrix)]
    assert all(f(i, j) == B[i][j] for f in collect for i in range(n) for j in range(n))
    for proposal, data in ((row, B), (col, zip(*B))):
        words = {sum(v << j for j, v in enumerate(r)) for r in data}
        assert len(words) == n
        index = n // sum(all(g ^ x in words for x in words) for g in words)
        if index <= L:
            assert proposal and proposal[2] == index
            stats["true_axes"] += 1
    stats["cells"] += n * n
    stats["cases"] += 1
    return stats


def transpose(A):
    return list(map(list, zip(*A)))


def parent(blocks):
    b, t = len(blocks[0]), len(blocks)
    return [
        [dot(h, c) ^ blocks[c][u][j] for c in range(t) for j in range(b)]
        for u in range(b)
        for h in range(t)
    ]


def decorate(A, rng):
    n = len(A)
    rows, cols = (rng.sample(range(n), n) for _ in range(2))
    rs, cs = ([rng.randrange(2) for _ in range(n)] for _ in range(2))
    return [[A[i][j] ^ rs[i] ^ cs[j] for j in cols] for i in rows]


def cases():
    rng = Random(20261219)
    stats = Counter()
    for k in range(6):
        n = 1 << k
        W = [[dot(i, j) for j in range(n)] for i in range(n)]
        stats.update(check_learning(decorate(W, rng), 1))
    # Two independent root witness cuts even though four labels separate perfectly.
    switch = [[dot(i, j) ^ int(i & 3 == 3 and j & 12 == 12) for j in range(16)] for i in range(16)]
    cut = check_learning(switch, 4)
    assert cut["cuts"] >= 2
    print("switched Walsh", dict(cut))
    stats.update(cut)
    squares = {x * x % 11 for x in range(1, 11)}
    paley = [[0] * 12] + [
        [0] + [int((j - i) % 11 not in squares) for j in range(11)] for i in range(11)
    ]
    blocks = [decorate(paley, rng) for _ in range(2)]
    for b, t, A in [(12, 2, parent(blocks))] + [
        (
            size,
            width,
            parent(
                [
                    decorate([[dot(i, j) for j in range(size)] for i in range(size)], rng)
                    for _ in range(width)
                ]
            ),
        )
        for size, width in ((4, 8), (8, 8), (8, 16))
    ]:
        assert len(A) == b * t
        for C in (A, transpose(A)):
            stats.update(check_learning(decorate(C, rng), b))
    print("all raw checks, including order 24", dict(stats))
    return blocks


def weighted_transpose(blocks):
    b, t = len(blocks[0]), len(blocks)
    assert t == 2
    A = [[1 - 2 * v for v in row] for row in transpose(parent(blocks))]
    n = b * t
    m = 3
    x = [[(7 * j + 2 * i) % 5 - 2 for j in range(n)] for i in range(m - 1)] + [[0] * n]
    W = [[Fraction((j + i) % 7, 1 + (2 * i + j) % 3) for j in range(n)] for i in range(m)]
    y = [[[0] * b for _ in range(t)] for _ in range(m)]
    signs = []
    for u in range(b):
        weights = [
            [
                sum(W[i][c * b : c * b + b])
                * prod(ch(v) for v in y[i][c][:u])
                * prod(ch(v) for v in x[i][(u + 1) * t :])
                for c in range(t)
            ]
            for i in range(m)
        ]
        mask, values = Node().select([r[u * t : u * t + t] for r in x], weights)
        signs.extend(mask)
        for i in range(m):
            for c in range(t):
                y[i][c][u] = values[i][c]
    out = [[0] * n for _ in range(m)]
    for u in range(b):

        def trial(s):
            cand = [
                [
                    out[i][c * b + j] + s * y[i][c][u] * (1 - 2 * blocks[c][u][j])
                    for c in range(t)
                    for j in range(b)
                ]
                for i in range(m)
            ]
            val = sum(
                W[i][c * b + j] * ch(cand[i][c * b + j]) * prod(map(ch, y[i][c][u + 1 :]))
                for i in range(m)
                for c in range(t)
                for j in range(b)
            )
            return val, cand

        plus, minus = trial(1), trial(-1)
        tau = 1 if plus[0] <= minus[0] else -1
        out = (plus if tau == 1 else minus)[1]
        for h in range(t):
            signs[u * t + h] *= tau
    assert dense(A, x, signs) == out
    assert cost(W, out) <= bound(W, x)
    print("weighted transpose exact outputs", n * m)


def test_cosets():
    p = 10
    points = hit(p, p, 4)
    assert len(points) < (1 << p)
    full = (1 << len(points)) - 1
    # An intersection of two independent binary equations has index four.
    masks = [sum(dot(x, g) << j for j, x in enumerate(points)) for g in range(1, 1 << p)]
    for first, second in combinations(masks, 2):
        assert (first & second) and (first & ~second) and (second & ~first)
        assert (first | second) != full
    print(
        "codimension-two lists",
        len(points),
        "of",
        1 << p,
        "points and",
        len(masks) * (len(masks) - 1) // 2,
        "independent equation pairs",
    )


def high_rank():
    # Restrict to the zero-Walsh row block and the h outer basis rows at u=0.
    # For j=e_1 choose a permutation fixing zero by mapping each prescribed
    # subset bijectively to odd labels and the remainder to even labels.
    h, b = 7, 64
    cols = [1 << (b + i) for i in range(h)]
    for i in range(1, b - 1):
        common = [j for j in range(1, b - 1) if j != i][: b // 2 - 1]
        for flag, last in enumerate((i, b - 1)):
            c = 2 * (i - 1) + flag
            assert c < 1 << h
            odd = set(common + [last])
            assert len(odd) == b // 2 and 0 not in odd
            perm = {u: 2 * j + 1 for j, u in enumerate(sorted(odd))}
            perm.update({u: 2 * j for j, u in enumerate(sorted(set(range(b)) - odd))})
            cols.append(sum((perm[u] & 1) << u for u in range(b)) | (c << b))
    echelon = {}
    for col in cols:
        while col and col.bit_length() in echelon:
            col ^= echelon[col.bit_length()]
        if col:
            echelon[col.bit_length()] = col
    assert len(echelon) == h + b - 2
    print("parallel family restricted binary rank", len(echelon), "order", (1 << h) * b)


def separation():
    h = 6
    n = 1 << h
    fixed = {0} | {1 << i for i in range(h)}
    P = list(range(n))
    for i in range(h):
        u = next(x for x in range(n) if x not in fixed and x ^ (1 << i) not in fixed)
        v = u ^ (1 << i)
        P[u], P[v] = v, u
        fixed.update((u, v))
    A = [
        [e * c ^ dot(P[u] if c else u, j) for c in (0, 1) for j in range(n)]
        for u in range(n)
        for e in (0, 1)
    ]
    groups = []
    for data in (A, transpose(A)):
        words = {sum(x << j for j, x in enumerate(row)) for row in data}
        groups.append(sum(all(g ^ x in words for x in words) for g in words))
    assert groups == [2, 1]
    print("two nonparallel flats, translation group orders", groups)


if __name__ == "__main__":
    test_cosets()
    weighted_transpose(cases())
    high_rank()
    separation()
