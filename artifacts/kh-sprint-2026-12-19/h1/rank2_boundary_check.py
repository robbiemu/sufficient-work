"""Actual final pivots and a rank-three boundary for rank2.md."""

from collections import Counter
from itertools import combinations, product
from rank2_check import dot, hits


def lin(rows, x):
    return sum(dot(x, u) << i for i, u in enumerate(rows))


def span(L):
    S = {0: 0}
    basis = []
    for x in L:
        if x not in S:
            bit = 1 << len(basis)
            S.update({u ^ x: v ^ bit for u, v in S.items()})
            basis.append(x)
    return basis, S


def rank(L):
    return len(span(L)[0])


def verify(F, G, c, lift=False):
    n = len(F)
    k = n.bit_length() - 1
    assert len(F) == len(G) == 1 << k
    assert rank(F) == rank(G) == c
    if lift:
        F = [int(bool(x & n)) * F[x % n] for x in range(n * 4)]
        G = [int(bool(x & (2 * n))) * G[x % n] for x in range(n * 4)]
        k += 2
        n *= 4
    bases = [sum(((y >> i) & 1) << y for y in range(n)) for i in range(k)]

    def W(x):
        z = 0
        for i, B in enumerate(bases):
            if x >> i & 1:
                z ^= B
        return z

    lookup = {u: sum(dot(u, v) << y for y, v in enumerate(G)) for u in set(F)}
    E = [lookup[u] for u in F]
    M = [W(x) ^ E[x] for x in range(n)]
    assert not M[0] and not any(row & 1 for row in M)
    assert rank(E) == c
    assert all((x ^ y).bit_count() * 2 == n for x, y in combinations(M, 2))
    if lift:
        assert all(F[1 << j] == G[1 << j] == 0 for j in range(k))
        assert rank(M) == k + c
        assert all(M[1 << j] == bases[j] for j in range(k))
        assert all(lin([1 << (1 << j) for j in range(k)], M[x]) == x for x in range(n))
    print(
        "rank c, dimension k, lifted, matrix rank, changes",
        c,
        k,
        lift,
        rank(M),
        sum(x.bit_count() for x in E),
    )


def support(S, n):
    return {z for z in range(n) if sum((-1) ** dot(z, x) for x in S) != 0}


def check_lifts():
    n = 256
    F = [(x >> 7) + 2 * int((x & 127) == 127) for x in range(n)]
    G = [
        int((x & 127) == 127) + 2 * ((x >> 7) ^ int((x & 127) == 127)) for x in range(n)
    ]
    verify(F, G, 2)
    verify(F, G, 2, True)
    F = [0, 1, 0, 1, 0, 2, 4, 6]
    G = [0, 6, 2, 4, 0, 6, 7, 1]
    X = [0, 1, 2, 3, 4, 6, 7, 5]
    Y = [0, 1, 2, 3, 4, 5, 7, 6]
    n = 8
    assert all(
        dot(F[x], G[y]) ^ dot(x, y) == dot(X[x], Y[y])
        for x, y in product(range(n), repeat=2)
    )
    assert all(
        any(f[x ^ t] != f[x] for x in range(n)) for t in range(1, n) for f in (F, G)
    )
    t = 5
    assert rank(F[x] ^ F[x ^ t] for x in range(n)) == 3
    assert [
        sum(dot(u, G[y]) * (-1) ** dot(t, y) for y in range(n)) for u in (3, 4)
    ] == [2, -2]
    print("rank three t=5 differences", sorted({F[x] ^ F[x ^ t] for x in range(n)}))
    verify(F, G, 3)
    verify(F, G, 3, True)


def last_pivot():
    q = p = 3
    k = p + q
    n = 1 << k
    low = 7

    def a(x):
        return x & low

    def b(x):
        return x >> p

    c = a
    d = b

    def f(x):
        return int((a(x) & 3) == 3)

    def g(y):
        return int(d(y) == 7)

    A = {x for x in range(n) if (a(x) & 1) and ((a(x) ^ b(x)) & 4)}
    B = {y for y in range(n) if (d(y) & 1) and ((c(y) ^ d(y)) & 4)}
    X = [x + (f(x) << k) for x in range(n)]
    Y = [y + (g(y) << k) for y in range(n)]
    P = [sum(dot(u, v) << y for y, v in enumerate(Y)) for u in X]
    M = [row ^ (sum(1 << y for y in B) if x in A else 0) for x, row in enumerate(P)]
    assert rank(P) == k + 1 and rank(M) == k + 2
    assert all(
        (x ^ y).bit_count() == n // 2 for Z in [P, M] for x, y in combinations(Z, 2)
    )
    rows_used = [1 << j for j in range(k)] + [3]
    J = rows_used[:-1] + [(7 << p) + 4]
    assert not A.intersection(rows_used) and not B.intersection(J)
    assert (
        rank([sum(((M[x] >> y) & 1) << j for j, y in enumerate(J)) for x in rows_used])
        == k + 1
    )
    seen = Counter()
    for h in support(Y, 2 * n) - {0}:
        assert not set(X) & {x ^ h for x in X}
        for t in support(X, 2 * n):
            if not dot(h, t):
                continue
            assert not set(Y) & {y ^ t for y in Y}
            R, rows = span(x ^ h if dot(x, t) else x for x in X)
            U = [rows[x ^ h if dot(x, t) else x] for x in X]
            V = [lin(R, y) for y in Y]
            assert len(set(U)) == len(set(V)) == n
            assert all(
                dot(U[x], V[y]) ^ (dot(X[x], t) & dot(Y[y], h)) == dot(X[x], Y[y])
                for x, y in product(range(n), repeat=2)
            )
            vfreq = support([V[y] for y in range(n) if dot(Y[y], h)], n)
            suffix, S = span(vfreq)
            newbasis, _ = span(suffix + list(range(n)))
            q1 = len(suffix)
            p1 = k - q1
            R = newbasis[q1:] + suffix
            _, T = span(R)
            labels1 = [T[u] for u in U]
            labels2 = [lin(R, v) for v in V]
            mask = (1 << p1) - 1
            assert (
                len({(x & mask, dot(X[i], t)) for i, x in enumerate(labels1)})
                == 1 << p1
            )
            assert (
                len({(y >> p1, dot(Y[i], h)) for i, y in enumerate(labels2)}) == 1 << q1
            )
            A1 = {labels1[i] for i in A}
            B1 = {labels2[i] for i in B}
            AF = [{x >> p1 for x in A1 if (x & mask) == u} for u in range(1 << p1)]
            BF = [{x & mask for x in B1 if (x >> p1) == v} for v in range(1 << q1)]
            Hr, H = span(z for fibers in BF for z in support(fibers, 1 << p1))
            Kr, K = span(z for fibers in AF for z in support(fibers, 1 << q1))
            rH, rK = len(Hr), len(Kr)
            for GF, Q, C, n0 in [(AF, H, K, 1 << q1), (BF, K, H, 1 << p1)]:
                for i, S in enumerate(GF):
                    assert all(
                        any({x ^ w for x in S} == GF[i ^ z] for w in range(n0))
                        for z in Q
                    )
                    assert all(
                        {x ^ w for x in S} == S
                        for w in range(n0)
                        if all(not dot(w, z) for z in C)
                    )
            assert any(
                b0 in AF[a0] and c0 in BF[d0]
                for a0, d0, b0, c0 in product(
                    hits(p1, p1 - rH), hits(q1, q1 - rK), hits(q1, rK), hits(p1, rH)
                )
            )
            seen[p1, q1, rH, rK] += 1
    assert seen == {(3, 3, 1, 1): 32}
    assert M[0] == 0 and all(row & 1 == 0 for row in M)

    def gap(a, b):
        z = M[a] ^ M[b] ^ M[0]
        return min(min(d, n - d) for row in M for d in [(row ^ z).bit_count()])

    largest, i, j = max((gap(a, b), a, b) for a, b in combinations(range(n), 2))
    assert (largest, i, j) == (16, 59, 63)
    print(
        "order 64, prediction/actual ranks",
        rank(P),
        rank(M),
        "switch cells",
        len(A) * len(B),
        "tested projection pairs",
        sum(seen.values()),
        "triple and gap",
        (i, j, 0),
        largest,
    )


if __name__ == "__main__":
    check_lifts()
    last_pivot()
