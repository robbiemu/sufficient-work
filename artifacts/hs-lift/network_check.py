"""Exact finite example for network.md. Run with Python 3.15.

Check the switches, selector routing, all-ones products and common kernel.
The asymptotic bounds and the physical packet are outside this replay.
"""
from collections import Counter
from itertools import combinations, product
from math import sumprod


def walsh(i, j):
    return (-1)**(i & j).bit_count()


def check(A, n):
    assert len(A) == n and all(len(row) == n for row in A)
    assert all(x in (-1, 1) for row in A for x in row)
    for rows in (A, zip(*A)):
        assert all(sumprod(u, v) == 0 for u, v in combinations(rows, 2))


def products(A):
    return tuple(map(sum, A)), tuple(map(sum, zip(*A)))


def difference(A, B):
    return tuple(tuple(x-y for x, y in zip(u, v)) for u, v in zip(A, B))


def rank(A):
    # Integer elimination. Each pivot step scales by a nonzero integer.
    pivots = {}
    for row in A:
        for j in range(len(row)):
            if not row[j]:
                continue
            if j not in pivots:
                pivots[j] = row
                break
            p = pivots[j]
            row = tuple(p[j]*x-row[j]*y for x, y in zip(row, p))
    return len(pivots)


def embed(U):
    # Mixed-radix indices 4i+2a+p and 4j+2b+q.
    axes = list(product(range(4), range(2), range(2)))
    return tuple(tuple(walsh(a, b)*walsh(p, q)*
                       (U[i][j] if p == b == 0 else walsh(i, j))
                       for j, b, q in axes) for i, a, p in axes)


def lift(P, Q):
    R = [Q[i] if P[i ^ 8][1][0] == 1 else Q[i ^ 8] for i in range(16)]
    return tuple(tuple(walsh(h, i)*x for i in range(16) for x in R[i][r])
                 for h, r in product(range(16), repeat=2))


def replay(mixed):
    T = tuple(tuple(walsh(i, j)*(-1)**((i == 2)+(j == 1)) for j in range(4))
              for i in range(4))
    U = tuple(tuple(-x if i in (0, 2) and j < 2 else x for j, x in enumerate(row))
              for i, row in enumerate(T))
    check(T, 4)
    check(U, 4)

    # Swap columns 0 and 1 on odd indices for both partners. This reverses
    # the selector on both ends of each odd edge without moving the switch.
    def sources(A):
        S = embed(A)
        swapped = tuple((r[1], r[0], *r[2:]) for r in S)
        return [swapped if mixed and i % 2 else S for i in range(16)]

    P, switched = sources(T), sources(U)
    for i, (A, B) in enumerate(zip(P, switched)):
        check(A, 16)
        check(B, 16)
        assert A[1][0] == B[1][0] == (-1)**(mixed*i)
        assert products(A) == products(B)
        D = difference(A, B)
        cells = {(r, c) for r, c in product(range(16), repeat=2) if D[r][c]}
        assert cells == set(product((0, 2, 8, 10), (0, 1, 4, 5)))
        assert rank(D) == 1

    M = lift(P, P)
    check(M, 256)
    for vector in products(M):
        assert Counter(vector) == {-64: 1, 0: 248, 64: 6, 192: 1}
    changes = []
    for start in (0, 8):
        Q = P.copy()
        Q[start:start+4] = switched[start:start+4]
        N = lift(P, Q)
        check(N, 256)
        assert products(N) == products(M)
        D = difference(N, M)
        blocks = {j//16 for j, col in enumerate(zip(*D)) if any(col)}
        expected = {0, 2, 9, 11} if mixed else {0, 1, 2, 3}
        assert blocks == {i ^ start for i in expected}
        changes.append(D)
    X, Y = changes
    ranks = rank(X), rank(Y), rank(X+Y), rank(difference(X, Y))
    assert ranks == (4, 4, 8, 8)
    print("Mixed selectors" if mixed else "Positive selectors", "ranks", ranks)
    return products(M)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    assert replay(False) == replay(True)
