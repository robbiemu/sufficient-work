"""Exact four-candidate controls for the three-query lower bound."""

from fractions import Fraction as F
from itertools import combinations, product


def transpose(a):
    return list(map(list, zip(*a)))


def matmul(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in transpose(b)] for row in a]


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1) ** i * v * det([row[:i] + row[i + 1 :] for row in a[1:]])
               for i, v in enumerate(a[0]) if v)


def scores(t):
    return [0, 2 * t - 2, 2 - t, -20]


n, r = 4, 3
rho, gamma, eps, scale = F(4, 5), F(1, 8), F(1, 64), 64
edges = list(combinations(range(r), 2))
p = transpose([scores(t) for t in (0, 20, 0)])
q = transpose([scores(t) for t in (0, 0, 20)])
assert all(sum(x**2 for x in row) < scale**2 for row in p)
# Bound the fixed-block Gram by its trace without rounding the head padding.
bound = eps**2 * (n + sum(F(y - x, scale) ** 2 for i in range(n)
                           for x, y in zip(p[i], q[i])))
grid = [F(i, 2) for i in (1, 3, 5)]
masks = [(0, 2), (1, 2), (0, 1)]
for i, j in product(range(r), repeat=2):
    u, v = grid[i] / 20, grid[j] / 20
    weights = (1 - u - v, u, v)
    assert min(weights) > 0
    for rows, index in [(p, i), (q, j)]:
        keys = [sum(a * b for a, b in zip(row, weights)) for row in rows]
        assert keys == scores(grid[index])
        winners = masks[index]
        assert min(keys[a] for a in winners) > max(keys[a] for a in range(n) if a not in winners)
V = [[F(i in mask) - F(1, 2) for mask in masks] for i in range(n)]
assert matmul(transpose(V), V) == [[int(i == j) for j in range(r)] for i in range(r)]


def check(T):
    Y = matmul(matmul(V, T), transpose(V))
    G = [[1 + Y[i][j] - (Y[i][i] + Y[j][j]) / 2 for j in range(n)] for i in range(n)]
    assert matmul(matmul(transpose(V), G), V) == T
    for d in range(1, n + 1):
        minor = [[G[i][j] - bound * (i == j) for j in range(d)] for i in range(d)]
        assert det(minor) > 0
    return G


def threshold(d):
    return [[gamma * x * y * (1 if i == j else rho) for j, y in enumerate(d)]
            for i, x in enumerate(d)]


span = []
for size in (1, 2):
    for indices in combinations(range(r), size):
        W = threshold([1 + F(i in indices, 16) for i in range(r)])
        check(W)
        span.append([W[i][j] for i in range(r) for j in range(i, r)])
assert len(span) == 6 and det(span) != 0
strings = set()
for signs in product((-1, 1), repeat=len(edges)):
    T = threshold([1] * r)
    for (i, j), sign in zip(edges, signs):
        T[i][j] = T[j][i] = gamma * (rho + F(sign, 64))
    check(T)
    strings.add(tuple(T[i][j] >= rho * gamma for i, j in edges))
assert len(strings) == 8
# Freezing the first three full rows still permits a flip on mask pair (0, 2).
base = check(threshold([1] * r))
prefixes, answers = [], []
for sign in (-1, 1):
    T = threshold([1] * r)
    for i, j in product(range(r), repeat=2):
        T[i][j] += F(sign, 64) * (V[0][i] * V[3][j] + V[3][i] * V[0][j])
    G = check(T)
    for i, j in product(range(n), repeat=2):
        assert G[i][j] == base[i][j] + F(sign, 64) * ({i, j} == {0, 3})
    prefixes.append([row[:3] for row in G[:3]])
    bits = []
    for i, j in edges:
        norm = T[i][i] * T[j][j]
        assert T[i][j] > 0
        yes = T[i][j] ** 2 > (rho + F(1, 1024)) ** 2 * norm
        assert yes or T[i][j] ** 2 < (rho - F(1, 1024)) ** 2 * norm
        bits.append(int(yes))
    answers.append("".join(map(str, bits)))
assert prefixes[0] == prefixes[1] and answers == ["111", "101"]
print(f"n=4 k=2 grid=9 fixed_trace={bound}")
print(f"threshold_span_det={det(span)}")
print(f"answer_strings={len(strings)} binary_margin=1/64 independent_thresholds={len(span)}")
print(f"common_rows=3 answers={','.join(answers)} margin_above=1/1024")
