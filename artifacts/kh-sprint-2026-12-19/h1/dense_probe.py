"""Recover hidden affine pieces from individual dense sign probes.

The final dense equality and Hadamard checks have full access to the fixture.
The setup probe count includes only cells accessed via entry in dense_recover.
"""

from itertools import combinations
from random import Random


def chi(a, b):
    return 1 - 2 * ((a & b).bit_count() & 1)


def xor(X):
    v = 0
    for a in X:
        v ^= a
    return v


def insert(pivots, x, coeff=0):
    while x and (t := x.bit_length()) in pivots:
        y, i = pivots[t]
        x ^= y
        coeff ^= i
    if x:
        pivots[x.bit_length()] = (x, coeff)
    return x, coeff


def reduce(pivots, x):
    for t in sorted(pivots, reverse=True):
        if x >> (t - 1) & 1:
            x ^= pivots[t][0]
    return x


def rank(X):
    P = {}
    for x in X:
        insert(P, x)
    return len(P)


def evalbasis(X, q):
    r = max(X).bit_length()
    M = [sum(1 << t for t in J) for i in range(q + 1) for J in combinations(range(r), i)]
    P = {}
    T = []
    coord = []
    for j, x in enumerate(X):
        t = sum(((x & v) == v) << i for i, v in enumerate(M))
        e = 1 << len(T)
        y, c = insert(P, t, e)
        if y:
            T.append(j)
            coord.append(e)
        else:
            coord.append(c ^ e)
    return T, coord


def dense_recover(H, q):
    n = len(H)
    read = set()

    def entry(i, j):
        read.add((i, j))
        return H[i][j]

    u = [entry(0, j) for j in range(n)]
    v = [entry(i, 0) * u[0] for i in range(n)]

    def M(i, j):
        return int(entry(i, j) * u[j] * v[i] < 0)

    X = [0] * n
    rows = 0
    while len(set(X)) < n:
        first = {}
        for j, x in enumerate(X):
            if x in first:
                a = first[x]
                b = j
                break
            first[x] = j
        r = next(i for i in range(n) if M(i, a) != M(i, b))
        for j in range(n):
            X[j] |= M(r, j) << rows
        rows += 1
    T, c = evalbasis(X, q)
    R = [sum(M(i, j) << bit for bit, j in enumerate(T)) for i in range(n)]
    P = {}
    D = []
    J = []
    for i, t in enumerate(R):
        e = 1 << len(J)
        res, a = insert(P, t, e)
        if res:
            D.append(e)
            J.append(i)
        else:
            D.append(a ^ e)
    S = [sum(((a & R[i]).bit_count() & 1) << j for j, i in enumerate(J)) for a in c]
    assert len(set(S)) == n
    assert all(v[i] * u[j] * chi(D[i], S[j]) == H[i][j] for i in range(n) for j in range(n))
    assert rows <= len(J) <= q * (1 + n.bit_length() - 1)
    return S, (n, q, rows, len(J), len(T), len(read), n * n)


def simple(S):
    n = len(S)
    k = n.bit_length() - 1
    if rank(S) <= k + 1:
        return [S]
    A = set(S)
    P = {}
    for s in S:
        if insert(P, s)[0]:
            G = {t for t in S if t ^ s in A}
            if len(G) == n // 2:
                U = A - G
                assert rank(G) == k - 1 and rank(x ^ min(U) for x in U) == k - 1
                return [G, U]
    raise ValueError


def generic(S, q):
    k = len(S).bit_length() - 1
    J, _ = evalbasis(S, q)
    D = {S[i] ^ S[j] for i in J for j in J}
    K = k + q * ((2 * q * len(D) - 1).bit_length() + q)
    A = set(S)
    covered = set()
    chosen = []
    for s in S:
        if s in covered:
            continue
        P = {}
        for d in D:
            if s ^ d in A:
                insert(P, d)
        if len(P) <= K:
            G = {x for x in S if not reduce(P, x ^ s)}
            covered.update(G)
            chosen.append(P)
    assert len(chosen) <= q
    C = set()
    for P in chosen:
        G = {}
        for t in S:
            G.setdefault(reduce(P, t), []).append(t)
        for block in G.values():
            if len(block) * q * 2**q >= len(S):
                C.update(block)
    assert A == C
    return len(chosen)


def perms(h, q):
    n = 2**h
    U = [list(range(n)) for _ in range(q)]
    if h < 5:
        U[1][1], U[1][2] = 2, 1
    else:
        used = {0} | {1 << j for j in range(h)}
        for j in range(h):
            t = next(a for a in range(n) if a not in used and (a ^ (1 << j)) not in used)
            r = t ^ (1 << j)
            used.update({t, r})
            U[1][t], U[1][r] = r, t
    for j in range(2, q):
        R.shuffle(U[j])
    return U


def fixture(h, q):
    n = 2**h
    P = perms(h, q)
    H = [
        [chi(i, j) * chi(p[t], v) for j, p in enumerate(P) for v in range(n)]
        for i in range(q)
        for t in range(n)
    ]
    X = list(range(n * q))
    R.shuffle(X)
    R.shuffle(H)
    a = [R.choice([1, -1]) for _ in X]
    b = [R.choice([1, -1]) for _ in X]
    H = [[a[i] * b[j] * H[i][x] for j, x in enumerate(X)] for i in range(n * q)]
    assert all(
        sum(u * v for u, v in zip(row, col)) == n * q * (i == j)
        for i, row in enumerate(H)
        for j, col in enumerate(H)
    )
    S, stats = dense_recover(H, q)
    if q == 2:
        if h >= 5:
            assert rank(S) == 2 * h + 1
        assert len(simple(S)) == 1 + (h >= 5)
    print(stats, generic(S, q))


R = Random(137)
print("(d,q,collision rows,rank,monomial basis,distinct probes,d²) generic count")
for h, q in [(3, 2), (5, 2), (6, 2), (7, 2), (3, 4), (4, 4), (5, 4)]:
    fixture(h, q)
