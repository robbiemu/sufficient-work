"""Independent integer checks. Run with python3.11 -B and assertions enabled."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Assertions required")


def words(n):
    return tuple(product((-1, 1), repeat=n))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def sources(M, N=()):
    # Twice each row of A and twice each column of B, with optional padding.
    I = tuple(tuple(int(i == j) for i in range(len(M))) for j in range(len(M)))
    Z = (0,) * len(N)
    D = N or ((),) * len(M)
    A = tuple(e + tuple(-2 * abs(v) for v in r + d) + Z for e, r, d in zip(I, M, D))
    B = tuple(tuple(2 * v for v in c) + e + Z + tuple(2 * v for v in h)
              for e, c, h in zip(I, zip(*M), zip(*N) if N else D))
    return A, B


def append(A, B):
    return tuple(v + (0,) * len(B[0]) for v in A) + tuple((0,) * len(A[0]) + v for v in B)


def gram(src, bits):
    R = src[0] + src[1]
    assert 2 * sum(map(len, R)) == bits
    assert all(set(v) <= {-2, 0, 1, 2} and v.count(1) == 1 for v in R)
    return tuple(tuple(dot(u, v) for u in R) for v in R)


def rounded(U, x):
    return tuple(tuple(1 + s if v == 1 else v for v in u) for s, u in zip(x, U, strict=True))


def draws(M, src=None):
    edges = tuple(tuple((i, v) for i, v in enumerate(c) if v) for c in zip(*M))
    if src:
        A, B = src
        target = tuple(tuple(dot(u, v) for v in B) for u in A)
        assert target == tuple(tuple(-4 * (r < 0) for r in row) for row in M)
        columns = {y: rounded(B, y) for y in words(len(B))}
    for x in words(len(M)):
        if src:
            U = rounded(A, x)
        for y in words(len(edges)):
            counts = tuple(sum(x[i] * s != t for i, s in c) for c, t in zip(edges, y))
            if src:
                for j, v in enumerate(columns[y]):
                    errors = [dot(u, v) - target[i][j] for i, u in enumerate(U)]
                    assert dot(errors, errors) == 16 * counts[j]
                    assert errors == [2 * (x[i] * r[j] - abs(r[j]) * y[j]) for i, r in enumerate(M)]
            yield x, y, counts


def frontier(M, split, lower, src=None, parity=False):
    # Enumerate entire row words. Dropping row fairness gives a lower bound.
    a, b, r = lower
    cells = defaultdict(set)
    for _, y, counts in draws(M, src):
        u, v = [tuple(t for j, t in enumerate(y) if split[j] == k) for k in (0, 1)]
        if parity and (prod(u), prod(v)) != (1, -1):
            continue
        second = dot(counts, split)
        cells[u, v].add((sum(counts) - second, second))
    L, R = [sorted({z[k] for z in cells}) for k in (0, 1)]
    n = max(len(L), len(R))
    L, R = [side * (n // len(side)) for side in (L, R)]
    assert len(L) == len(R) == n
    for p, q in ((1, 0), (0, 1), (1, 1), (1, 2), (2, 1)):
        C = {key: min(p * i + q * j for i, j in vals) for key, vals in cells.items()}

        @cache
        def best(mask):
            if mask == 0:
                return 0
            left = L[mask.bit_count() - 1]
            return min(C[left, v] + best(mask ^ (1 << j))
                       for j, v in enumerate(R) if (mask >> j) & 1)

        assert F(best((1 << n) - 1), n) == p * a + q * b + min(p, q) * r


def same_gram():
    P = ((-1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, 1))
    Q = ((-1, 0, 0, 1), (0, -1, 1, 0), (0, 1, 1, 0), (1, 0, 0, 1))
    C = ((1, 1), (1, -1))
    G, H = sources(P, Q), sources(Q, P)
    assert gram(G, 256) == gram(H, 256)
    K = sources(C)
    G1, H1 = [tuple(map(append, src, K)) for src in (G, H)]
    assert gram(G1, 480) == gram(H1, 480)
    for M, src, plus, gap in ((P, G, G1, 0), (Q, H, H1, 2)):
        frontier(M, (0, 1) * 2, (0, 0, gap), src)
        frontier(append(M, C), (0, 1) * 3, (0, 0, gap + 1), plus)
        # If the entire weight word is iid, optimize each task for each fixed word.
        first = [next((i, s) for i, s in enumerate(c) if s) for c in zip(*M)]
        Y = {x: tuple(x[i] * s for i, s in first) for x in words(4)}
        outcomes = list(draws(M))
        for k in (0, 1):
            assert Counter(y[k::2] for y in Y.values()) == Counter({w: 4 for w in words(2)})
            assert sum(sum(c[k::2]) for x, y, c in outcomes if Y[x] == y) == 16
            assert sum(min(sum(c[k::2]) for u, _, c in outcomes if u == x) for x in Y) == 16
    print("Stacked Grams and products agree at 256 and 480 bits. Gaps 0 vs 2 and 1 vs 3.")
    print("With iid weight signs the 256-bit instances both attain simultaneous minima (1, 1).")


def cactus():
    for s, t, u in words(3):
        M = ((s, 1, 0, 0, 0), (1, 1, t, 1, 0), (0, 0, 1, 1, 0),
             (0, 0, 0, u, 1), (0, 0, 0, 1, 1))
        patterns = {v for _, _, v in draws(M)}
        for split in tuple(product((0, 1), repeat=5))[1:-1]:
            kinds = Counter(split[i] + split[j] for i, j, z in ((0, 1, s), (2, 3, t), (3, 4, u))
                            if z < 0)
            a, b, r = kinds[0], kinds[2], kinds[1]
            pairs = {(sum(v) - dot(v, split), dot(v, split)) for v in patterns}
            assert all(i >= a and j >= b and i + j >= a + b + r for i, j in pairs)
            assert {(a + r, b), (a, b + r)} <= pairs
    shared = ((-1, 1, 1), (1, 1, 1))
    assert min(v[0] for _, _, v in draws(shared) if sum(v[1:]) == 0) == 1
    print("240 cactus cases with shared row and column. Sharing an edge can cost one for two cycles.")


def graphs():
    def rows(n, E):
        return tuple(tuple((j == u) + s * (j == v) for j in range(n)) for u, v, s in E)

    for cycle, lengths in ((False, range(1, 6)), (True, (2, 4, 6))):
        for ell in lengths:
            n = ell if cycle else ell + 1
            for signs in words(ell):
                M = rows(n, [(i, (i + 1) % n, s) for i, s in enumerate(signs)])
                r = int(signs[0] != signs[1]) if n == ell == 2 else F(ell // 2, 2)
                frontier(M, tuple(j % 2 for j in range(n)), (0, 0, r))
    E = [(0, 1, 1), (1, 2, -1), (2, 3, 1), (0, 2, 1), (0, 2, -1), (1, 3, -1)]
    frontier(rows(4, E) + ((0, 1, 0, 0), (0,) * 4), (0, 1, 0, 1), (1, F(1, 2), F(1, 2)))
    M = rows(6, [(i, i + 3, 1) for i in range(3)])
    for parity in (False, True):
        frontier(M, (0,) * 3 + (1,) * 3, (0, 0, int(parity)), parity=parity)
    # Sign symmetry fails for the parity-conditioned words. Verify explicit endpoints.
    for k in (0, 1):
        plans = [(x, y, c) for x, y, c in draws(M) if prod(y[:3]) == 1
                 and y[3:] == (-y[0], y[1], y[2]) and x == y[3*k:3*k+3]]
        assert len(plans) == len({y[:3] for _, y, _ in plans}) == len({y[3:] for _, y, _ in plans}) == 4
        assert all(sum(col) == 0 for col in zip(*(x + y for x, y, _ in plans)))
        assert all((sum(c[:3]), sum(c[3:])) == (k, 1-k) for _, _, c in plans)
    print("62 signed paths, 84 signed cycles including parallel pairs, and mixed rows passed.")
    print("Three matched pairs need total loss 0 under iid blocks and 1 under opposite parities.")


same_gram()
cactus()
graphs()
