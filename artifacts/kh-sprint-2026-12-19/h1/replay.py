"""Check batched signs against exhaustive direct conditional expectation on rational factors.
Use deliberately short widths and a larger-than-default top level to exercise overlaps.
These check the algebra given t, not the transcendental normalization, measured work, or a full H1 claim.
"""

import itertools
import math
import random
from collections import Counter, defaultdict
from fractions import Fraction as F


def paley11():
    q = 11
    residues = {k * k % q for k in range(1, q)}
    A = [[1] * (q + 1)] + [
        [1] + [1 if (j - i) % q in residues else -1 for j in range(q)] for i in range(q)
    ]
    assert all(
        sum(x * y for x, y in zip(r, s)) == (q + 1) * (i == j)
        for i, r in enumerate(A)
        for j, s in enumerate(A)
    )
    return A


def check(A, T, lam2, L):
    d, m = len(A), len(T)
    D = (d + L - 1) // L * L
    A = [r + [1] * (D - d) for r in A]
    T = [r + [F(0)] * (D - d) for r in T]
    assert all(sum(x * x for x in row) <= lam2 and max(map(abs, row)) < 1 for row in T)
    tree = defaultdict(list)
    rho = {}

    def build(i, p, b):
        q = p + b
        ell = sum(abs(t) for t in T[i][p:q])
        if b == 1 or 4 * b * lam2 * ell <= 1:
            tree[p, q].append(i)
            rho[i, p, q] = ell**3 if b > 1 else F(0)
        else:
            build(i, p, b // 2)
            build(i, p + b // 2, b // 2)

    for i in range(m):
        for p in range(0, D, L):
            build(i, p, L)
    constraints = list(itertools.product(range(m), range(d), [-1, 1]))
    leaves = [[(p, q) for p, q in tree if i in tree[p, q]] for i in range(m)]
    w = {(i, h, e): math.prod(1 + rho[i, p, q] for p, q in leaves[i]) for i, h, e in constraints}
    assert all(sum(rho[i, p, q] for p, q in leaves[i]) <= F(1, 4) for i in range(m))
    checks = 0
    # Independent table of full factor values for all local signs, no conditional expansion.
    tables = {}
    for i, h, e in constraints:
        for p, q in leaves[i]:
            table = {}
            for signs in itertools.product([-1, 1], repeat=q - p):
                vals = [e * A[h][j] * T[i][j] * s for j, s in zip(range(p, q), signs)]
                exact = math.prod(1 + x for x in vals)
                y = sum(vals)
                v = sum(x * x for x in vals)
                value = 1 + rho[i, p, q] + y + (y * y - v) / 2
                assert 0 < exact <= value
                table[signs] = value
                checks += 1
            tables[i, h, e, p, q] = table

    def direct(s):
        total = F(0)
        for i, h, e in constraints:
            cur = F(1)
            for p, q in leaves[i]:
                pre = tuple(s[p:q])
                vals = [
                    x for choices, x in tables[i, h, e, p, q].items() if choices[: len(pre)] == pre
                ]
                cur *= sum(vals) / len(vals)
            total += cur
        return total

    prev = direct([])
    assert prev == sum(w.values()) and prev < 4 * m * d
    mask = []
    coeff = defaultdict(F)
    for k in range(D):
        for (p, q), batch in tree.items():
            if p != k:
                continue
            for i in batch:
                for h in range(d):
                    for e in (-1, 1):
                        w[i, h, e] /= 1 + rho[i, p, q]
                for j in range(p, q):
                    coeff[j,] += T[i][j] * sum(
                        (w[i, h, 1] - w[i, h, -1]) * A[h][j] for h in range(d)
                    )
                    for right in range(j + 1, q):
                        coeff[j, right] += (
                            T[i][j]
                            * T[i][right]
                            * sum(
                                (w[i, h, 1] + w[i, h, -1]) * A[h][j] * A[h][right] for h in range(d)
                            )
                        )
        g = coeff[k,] + sum(mask[j] * coeff[j, k] for j in range(k))
        a, b = direct(mask + [1]), direct(mask + [-1])
        assert (a - b) / 2 == g and (a + b) / 2 == prev
        prev = min(a, b)
        mask.append(1 if g <= 0 else -1)
        for (p, q), batch in tree.items():
            if q != k + 1:
                continue
            for i in batch:
                for h in range(d):
                    v = sum(t * t for t in T[i][p:q])
                    y = sum(A[h][j] * T[i][j] * mask[j] for j in range(p, q))
                    for e in (-1, 1):
                        w[i, h, e] *= 1 + rho[i, p, q] + e * y + (y * y - v) / 2
    assert prev == sum(w.values()) and all(0 < x < 4 * m * d for x in w.values())
    return (
        checks,
        D,
        Counter(q - p for i in range(m) for p, q in leaves[i]),
        "".join("+" if s == 1 else "-" for s in mask[:d]),
    )


def main():
    rng = random.Random(17)
    A = paley11()
    T = [[F(0)] * 12] + [
        [
            F(rng.randrange(-3, 4), 4096) if (j * i % 11) < 9 else F((-1) ** (i + j), 2)
            for j in range(12)
        ]
        for i in range(1, 6)
    ]
    for L in (1, 4, 8):
        print("paley-12", L, check(A, T, 16, L))
    B = [[rng.choice([-1, 1]) for j in range(7)] for i in range(7)]
    print("arbitrary-7", 4, check(B, [row[:7] for row in T], 16, 4))


if __name__ == "__main__":
    main()
