"""Algebra checks only. The grids in the asymptotic result are not executed."""

from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random
from replay import paley11

rng = Random(19)
A = paley11()
d = len(A)
n = 0
# Test sibling-product contraction and derivative identities on all Paley outputs.
for repeat in range(2):
    S = [F(rng.randrange(-2, 3), 2) for j in range(d)]
    Xi = [rng.choice([-1, 1]) for j in range(d)]
    for i in range(d):
        t = [F(rng.randrange(-3, 4), 32) for j in range(d)]
        for sigma in [-1, 1]:

            def derivative(j, b):
                return F(0) if abs(S[j]) == 1 else sigma * b * t[j] / (1 + sigma * b * t[j] * S[j])

            U = [(derivative(j, 1) + derivative(j, -1)) / 2 for j in range(d)]
            V = [(derivative(j, 1) - derivative(j, -1)) / 2 for j in range(d)]
            for row in A:
                c = [derivative(j, row[j]) for j in range(d)]
                assert c == [U[j] + V[j] * row[j] for j in range(d)]
                # Form any signed subset sum of three pair products by column expansion.
                tau = [rng.choice([-1, 0, 1]) for j in range(3)]
                y = [sum(c[j] * Xi[j] for j in range(k, k + 2)) for k in range(0, d, 2)]
                z = sum(2 * tau[k] * y[2 * k] * y[2 * k + 1] for k in range(3))
                expanded = sum(
                    2
                    * tau[k]
                    * Xi[j]
                    * Xi[right]
                    * (U, V)[a][j]
                    * (U, V)[b][right]
                    * (row[j] ** a)
                    * (row[right] ** b)
                    for k in range(3)
                    for j in range(4 * k, 4 * k + 2)
                    for right in range(4 * k + 2, 4 * k + 4)
                    for a, b in product([0, 1], repeat=2)
                )
                assert z == expanded
                Z = sum(x * s for x, s in zip(c, Xi))
                v = sum(x * x for x in c)
                B = F(2)
                h = F(1, 64)
                assert abs(Z) <= B and v <= B**2 and h * B <= F(1, 10)
                F0 = prod(1 + sigma * row[j] * t[j] * S[j] for j in range(d))
                estimates = []
                for b in (-1, 1):
                    new = [s if abs(s) == 1 else s + b * h * x for s, x in zip(S, Xi)]
                    F1 = prod(1 + sigma * row[j] * t[j] * new[j] for j in range(d))
                    g = prod(1 + b * h * x * q for x, q in zip(c, Xi))
                    estimate = 1 + b * h * Z + h * h * (Z * Z - v) / 2 + 10 * h**3 * B**3
                    assert F1 == F0 * g and 0 < g <= estimate
                    estimates.append(estimate)
                assert sum(estimates) / 2 == 1 + h * h * (Z * Z - v) / 2 + 10 * h**3 * B**3
                n += 1
print("derivative and sibling contractions", n, "Taylor orientations", 2 * n)
# Check collision accounting on changing live sets using one full cycle.
p = 17
pairs = 0
for r in range(40):
    N = 29
    c = [F(rng.randrange(-8, 9), 128) for j in range(N)]
    V = F(0)
    seen = [[0] * N for _ in range(N)]
    for seed in range(p):
        bins = [[] for _ in range(p)]
        for j in range(N):
            if rng.randrange(3):
                bins[sum(((j >> b) & 1) * seed**b for b in range(5)) % p].append(j)
        for inds in bins:
            V += sum(c[j] for j in inds) ** 2
            for j, k in product(inds, repeat=2):
                if j != k:
                    seen[j][k] += 1
                    pairs += 1
    assert max(map(max, seen)) <= 4
    assert V <= p * sum(x * x for x in c) + 4 * sum(map(abs, c)) ** 2
print("hash cycles", 40, "ordered live collisions", pairs)
