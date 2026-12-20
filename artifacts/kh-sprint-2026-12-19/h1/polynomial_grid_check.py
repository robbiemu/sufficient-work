"""Projection, affine fibers and degree boundaries for polynomial-grid.md."""

from collections import Counter
from itertools import combinations
from random import Random

from tensor_check import basis, dot, features, labels, misses


def check_grid(p, q, rng):
    # Independent triangular quadratic permutations of u, with sigma_0 = id.
    P, Q = 1 << p, 1 << q
    n = P * Q
    pairs = [(1 << a) + (1 << b) for a, b in combinations(range(q), 2)]

    def random_polynomial(values):
        keep = [v for v in values if rng.randrange(2)]
        return lambda u: sum(u & v == v for v in keep) & 1

    sigmas, fs = [], []
    for c in range(P):
        offsets = [
            random_polynomial([v for v in pairs if v < 1 << i]) for i in range(q)
        ]
        s = [
            u ^ sum(f(u) << i for i, f in enumerate(offsets)) if c else u
            for u in range(Q)
        ]
        assert sorted(s) == list(range(Q))
        sigmas.append(s)
        fs.append(random_polynomial(pairs))
    rows, cols = [rng.sample(range(n), n) for _ in range(2)]
    sr, sc = [[rng.randrange(2) for _ in range(n)] for _ in range(2)]

    def raw(i, j):
        a, u = divmod(rows[i], Q)
        c, v = divmod(cols[j], Q)
        return sr[i] ^ sc[j] ^ dot(a, c) ^ fs[c](u) ^ dot(sigmas[c][u], v)

    anchor_r = [raw(i, 0) for i in range(n)]
    anchor_c = [raw(0, j) ^ anchor_r[0] for j in range(n)]

    def bit(i, j):
        return raw(i, j) ^ anchor_r[i] ^ anchor_c[j]

    X, Y, r = labels(n, bit, 2, Counter())
    assert r <= p + q + len(pairs)
    assert all(dot(x, y) == bit(i, j) for i, x in enumerate(X) for j, y in enumerate(Y))
    K = [v for v, count in misses(X, r, 2).items() if count == 0]
    assert len(K) >= P
    reps = {}
    for x in X:
        reps.setdefault(min(x ^ g for g in K), x)
    G = [K[i] for i in basis(K)[0]]
    bins = {}
    for j, y in enumerate(Y):
        bins.setdefault(tuple(dot(y, g) for g in G), []).append(j)
    assert len(bins) == len(K)
    for cell in bins.values():
        assert len(cell) == len(reps)
        assert len({cols[j] // Q for j in cell}) == 1
        W = [Y[j] ^ Y[cell[0]] for j in cell]
        gen = [W[i] for i in basis(W)[0]]
        assert 1 << len(gen) == len(W)
        assert len({tuple(dot(x, v) for v in gen) for x in reps.values()}) == len(W)
    return n, r, len(bins)


def redundant():
    # Six unit pivots. The whole degree-two test misses a cubic switch.
    def g(x):
        return int(x & 7 == 7)

    X = [x | (g(x) << 6) for x in range(64)]
    Y = [y | (g(y >> 3) << 6) for y in range(64)]
    A = [sum(dot(x, y) << i for i, y in enumerate(Y)) for x in X]
    assert len(basis(A)[0]) == 7
    assert all((a ^ b).bit_count() == 32 for a, b in combinations(A, 2))
    addresses = [i for i in range(64) if i.bit_count() <= 2]
    assert len(basis(features(addresses, 6, 2))[0]) == len(addresses) == 22
    missing = [
        (i, j)
        for i, x in enumerate(X)
        for j, y in enumerate(Y)
        if dot(x, y) != dot(i, j)
    ]
    assert len(missing) == 64 and (7, 56) in missing
    assert not any(i in addresses or j in addresses for i, j in missing)

    def closure(points, r):
        _, reduce = basis(features(points, r, 2))
        return [
            x for x, z in enumerate(features(range(1 << r), r, 2)) if not reduce(z)[0]
        ]

    for pts in (X, Y):
        full = closure(pts, 7)
        assert len(full) == 72 and set(range(64)) <= set(full)
    redundant_rows = [x | (int(x & 3 == 3) << 7) for x in X]
    assert set(closure(redundant_rows, 8)) == set(redundant_rows)
    assert all(dot(rx, y) == dot(x, y) for x, rx in zip(X, redundant_rows) for y in Y)
    print(
        "redundant coordinate permits degree two, minimal closure 72, missed cells 64"
    )


if __name__ == "__main__":
    rng = Random(1619)
    for p, q in ((0, 3), (3, 0), (2, 4), (3, 3), (3, 5)):
        print("grid, rank, groups", check_grid(p, q, rng))
    redundant()
