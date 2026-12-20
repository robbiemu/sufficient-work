"""Compare the block algorithm with enumeration of every complete sign mask."""

from fractions import Fraction
from itertools import product, combinations
from math import prod
import random
from replay import check

Q = 4096
rng = random.Random(731)
tests = choices = full = boundaries = 0
for d, L in [(1, 1), (2, 2), (3, 4), (4, 4), (5, 4), (6, 4), (7, 4), (8, 4), (8, 8), (7, 8)]:
    D = ((d + L - 1) // L) * L
    A = [[rng.choice((-1, 1)) for j in range(d)] for h in range(d)]
    if d == 8:
        A = [[(-1) ** ((i & j).bit_count()) for j in range(d)] for i in range(d)]
    X = [
        [0] * d,
        [Q // (64 * L * L)] * d,
        [0] * (d - 1) + [Q - 1],
        [rng.choice((0, -9, 3, -Q // 4, 2, Q - 1)) for j in range(d)],
    ]
    byrow = []
    for row in X:
        padded = row + [0] * (D - d)
        leaves = []
        for first in range(0, D, L):
            k = first
            while k < first + L:
                b = L
                while k % b or (b > 1 and sum(map(abs, padded[k : k + b])) * 64 * b > Q):
                    b //= 2
                ell = sum(map(abs, padded[k : k + b]))
                if b > 1 and ell * 64 * b == Q:
                    boundaries += 1
                leaves.append((range(k, k + b), ell**3 if b > 1 else 0))
                k += b
        assert sum(rho for _, rho in leaves) * 4 <= Q**3
        byrow.append(leaves)

    def value(s):
        total = 0
        for row, leaves in zip(X, byrow):
            for h, e in product(A, (-1, 1)):
                a = [x * j * r * e for x, j, r in zip(row, h, s)] + [0] * (D - d)
                numerator = 1
                for B, rho in leaves:
                    block = (
                        Q**3
                        + rho
                        + sum(a[j] for j in B) * Q**2
                        + sum(a[j] * a[k] for j, k in combinations(B, 2)) * Q
                    )
                    assert 0 < prod(Q + a[j] for j in B) * Q**3 <= block * Q ** len(B)
                    numerator *= block
                total += numerator * Q ** (3 * (D - len(leaves)))
        return total

    table = {s: value(s) for s in product((-1, 1), repeat=d)}
    full += len(table)
    assert sum(table.values()) < 4 * len(X) * d * Q ** (3 * D) * len(table)
    mask = ""
    for j in range(d):
        g = sum(s[j] * u for s, u in table.items())
        bit = 1 if g <= 0 else -1
        mask += "+" if bit == 1 else "-"
        table = {s: u for s, u in table.items() if s[j] == bit}
        choices += 1
    actual = check(A, [[Fraction(t, Q) for t in row] for row in X], 16, L)
    assert actual[3] == mask, (d, L, actual, mask)
    print(d, L, mask, dict(actual[2]))
    tests += 1
print("cases, choices, masks, threshold ties:", tests, choices, full, boundaries)
