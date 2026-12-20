"""Exact tiny replay of compact.md (1). Run with Python 3.9+, no dependencies.

Inputs are integers with lambda = log(2), so every cosh is rational.
The dense products, Gram checks and exhaustive sign averages are oracles
for the tests. They are excluded from the algorithm's work estimate.
"""

from fractions import Fraction as Q
from itertools import combinations
from math import prod, lcm


def ch(v):
    t = 1 << abs(v)
    return Q(t * t + 1, 2 * t)


def cost(W, z):
    return sum(w * ch(v) for row, out in zip(W, z) for w, v in zip(row, out))


def bound(W, x):
    return sum(sum(w) * prod(map(ch, u)) for w, u in zip(W, x))


def dense(A, x, mask):
    return [[sum(a * v * s for a, v, s in zip(row, u, mask)) for row in A] for u in x]


class Node:
    """Physical indices map to canonical indices by rp, cp respectively."""

    def __init__(self, F=None, B=None, unit=False, rp=None, cp=None, rs=None, cs=None):
        self.F, self.B = F, B
        if F:
            C, R = F.n, B[0].n
            assert len(B) == C and all(child.n == R for child in B)
            raw = [
                [F.A[b][c] * B[c].A[a][j] for c in range(C) for j in range(R)]
                for a in range(R)
                for b in range(C)
            ]
        else:
            raw = [[1]] if unit else [[1, 1], [1, -1]]
        n = self.n = len(raw)
        self.rp, self.cp = rp or range(n), cp or range(n)
        self.rs, self.cs = rs or [1] * n, cs or [1] * n
        assert sorted(self.rp) == sorted(self.cp) == list(range(n))
        self.A = [
            [r * raw[t][j] * s for j, s in zip(self.cp, self.cs)] for t, r in zip(self.rp, self.rs)
        ]
        bits = [sum(1 << j for j, a in enumerate(row) if a < 0) for row in self.A]
        assert all(bin(u ^ v).count("1") == n // 2 for u, v in combinations(bits, 2))

    def select(self, x, W):
        n, m = self.n, len(x)
        u, w = [[0] * n for _ in x], [[0] * n for _ in x]
        for i in range(m):
            for t in range(n):
                w[i][self.rp[t]] = W[i][t]
                u[i][self.cp[t]] = self.cs[t] * x[i][t]
        if n <= 2:

            def trial(sign):
                v = [1, sign][:n]
                z = [[r[0] + sign * r[1], r[0] - sign * r[1]] if n == 2 else r for r in u]
                return cost(w, z), v, z

            plus, minus = trial(1), trial(-1)
            assert plus[0] + minus[0] == 2 * bound(w, u)
            _, v, z = plus if plus[0] <= minus[0] else minus
        else:
            C, R = self.F.n, self.B[0].n
            suffix = [[Q(1)] * (C + 1) for _ in x]
            for i in range(m):
                for c in reversed(range(C)):
                    suffix[i][c] = suffix[i][c + 1] * prod(map(ch, u[i][c * R : (c + 1) * R]))
            P = [[sum(row[a * C : (a + 1) * C]) for a in range(R)] for row in w]
            y, masks = [[] for _ in range(m * R)], []
            for c, child in enumerate(self.B):
                V = [[p * suffix[i][c + 1] for p in row] for i, row in enumerate(P)]
                s, h = child.select([row[c * R : (c + 1) * R] for row in u], V)
                masks.append(s)
                for i in range(m):
                    for a in range(R):
                        y[i * R + a].append(h[i][a])
                        P[i][a] *= ch(h[i][a])
            tau, out = self.F.select(y, [row[a * C : (a + 1) * C] for row in w for a in range(R)])
            v = [tau[c] * s for c in range(C) for s in masks[c]]
            z = [[e for block in out[i * R : (i + 1) * R] for e in block] for i in range(m)]
        mask = [v[j] for j in self.cp]
        result = [[r * row[t] for r, t in zip(self.rs, self.rp)] for row in z]
        assert all(s in (-1, 1) for s in mask)
        assert result == dense(self.A, x, mask)
        assert cost(W, result) <= bound(W, x)
        return mask, result


def exhaustive(A, x, W):
    # One row of A just toggles bits of a trial mask. Tabulate all signed
    # sums, then explicitly accumulate each mask's cost over every cell.
    size = 1 << len(A)
    bits = [sum(1 << j for j, a in enumerate(row) if a < 0) for row in A]
    total = Q(0)
    for row, w in zip(x, W):
        sums = [0]
        for v in row:
            sums = [z + v for z in sums] + [z - v for z in sums]
        values = list(map(ch, sums))
        denom = 2 << sum(map(abs, row))
        scale = lcm(*(q.denominator for q in w))
        vals = [int(q * denom) for q in values]
        weights = [(int(q * scale), b) for q, b in zip(w, bits)]
        total += Q(
            sum(a * sum(vals[b ^ s] for s in range(size)) for a, b in weights), denom * scale
        )
    assert total / size == bound(W, x)


def main():
    H = Node()
    D = Node(rp=[1, 0], rs=[1, -1], cs=[-1, 1])
    G = Node(H, [H, H])
    J = Node(D, [D, H], rp=[1, 3, 2, 0], cp=[3, 0, 2, 1], cs=[1, 1, -1, 1])
    K = Node(
        J,
        [H, D, D, H],
        rp=[0, 2, 1, 3, 4, 5, 6, 7],
        cp=[1, 0, 6, 3, 5, 2, 4, 7],
        rs=[1, 1, 1, -1, -1, 1, -1, 1],
    )
    # A non-affine row permutation in just one order-eight child. The
    # resulting order-sixteen matrix fails Walsh triple-product closure.
    L = Node(H, [Node(H, [G, G]), Node(H, [G, G], rp=[0, 2, 1, 3, 4, 5, 6, 7])])
    rows = {tuple(sign * a for a in row) for sign in (-1, 1) for row in L.A}
    assert any(tuple(map(prod, zip(*three))) not in rows for three in combinations(L.A, 3))
    assert H.select([[1, 1]], [[1, 1]])[0] == [1, 1]
    assert H.select([[1, 1]], [[2, 1]])[0] == [1, -1]
    assert H.select([[1, 1]], [[1, 2]])[0] == [1, 1]
    count = 0
    for tree in (Node(unit=True, rs=[-1]), D, J, K, L, Node(K, [D, H] * 4)):
        n = tree.n
        x = [
            [(7 * j + 1) % 5 - 2 for j in range(n)],
            [(3 * j + 2) % 7 - 3 for j in range(n)],
            [0] * n,
        ]
        for W in (
            [[0] * n for _ in x],
            [[1] * n for _ in x],
            [[Q((j + 2 * i) % 5, 1 + (j + i) % 3) for j in range(n)] for i in range(3)],
        ):
            mask, z = tree.select(x, W)
            assert any(map(any, W)) or mask == [1] * n
            exhaustive(tree.A, x, W)
            count += 1 << n
    print("weighted cases 18, exhaustive mask evaluations", count)
    print("dense products, exact rational averages, ties and non-Walsh witness passed")


if __name__ == "__main__":
    main()
