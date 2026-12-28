"""Exact finite checks of the two-product sign relaxation."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Checks require assertions")


def compact():
    def multiply(a, b, c, d):
        A = ((a, -1, -1), (-1, b, -1))
        B = ((1, 1), (1, -1), (c, d))
        return tuple(sum(row[k] * col[k] for k in range(3))
                     for row in A for col in zip(*B))

    target = multiply(*([F(1, 2)] * 4))
    assert target == (-1, 1, -1, -2)
    counts = Counter()
    for a, b, c, d in product((0, 1), repeat=4):
        u = multiply(a, b, c, d)
        v = multiply(1-a, 1-b, 1-c, 1-d)
        assert all(x+y == 2*z for x, y, z in zip(u, v, target, strict=True))
        e = tuple(int(x-z) for x, z in zip(u, target, strict=True))
        assert e == (a-c, a-d, b-c, 1-b-d)
        counts[e[0]**2 + e[2]**2, e[1]**2 + e[3]**2] += 1
    assert counts == {(0, 1): 4, (1, 0): 4, (1, 2): 4, (2, 1): 4}
    print("Compact product", sorted(counts.items()))


def sign_pairs(edges):
    n = 1 + max(max(i, j) for i, j, s, t in edges)
    pairs = set()
    for z in product((-1, 1), repeat=n):
        d = [0, 0]
        for i, j, s, t in edges:
            d[t] += z[i]*z[j] != s
        pairs.add(tuple(d))
    return pairs


def check_psd(L):
    # Exact Schur complements. A zero diagonal must leave a zero row.
    n = len(L)
    rank = 0
    for i in range(n):
        pivot = L[i][i]
        assert pivot >= 0
        if not pivot:
            assert not any(L[i][i:])
            continue
        rank += 1
        for j in range(i+1, n):
            for k in range(i+1, n):
                L[j][k] -= L[i][j]*L[i][k]/pivot
    return rank


def certify(cycles, turns, prices, expected, bridge=None):
    # Each walk starts on a row. Two consecutive edges share a column.
    z = {0: (F(1), F(0))}
    edges = []
    for vertices, signs, tasks in cycles:
        assert len(vertices) == len(signs) == 2*len(tasks)
        for h, i in enumerate(vertices):
            j, s, t = vertices[(h+1) % len(vertices)], signs[h], tasks[h//2]
            a, b = z[i]
            c, d = turns[t]
            nxt = (s*(a*c-b*d), s*(b*c+a*d))
            assert z.setdefault(j, nxt) == nxt
            edges.append((i, j, s, t))
    if bridge:
        i, j, s, t = bridge
        z[j] = tuple(s*x for x in z[i])
        edges.append(bridge)
    assert all(x*x+y*y == 1 for x, y in z.values())
    L = [[F(0) for i in z] for j in z]
    cost = [F(0), F(0)]
    for i, j, s, t in edges:
        c = s * (z[i][0]*z[j][0] + z[i][1]*z[j][1])
        cost[t] += (1-c)/2
        L[i][i] += prices[t]*c
        L[j][j] += prices[t]*c
        L[i][j] -= prices[t]*s
        L[j][i] -= prices[t]*s
    assert tuple(cost) == expected
    rank = check_psd(L)
    # Each new cycle shares one vertex and adds a free null coordinate.
    assert rank == len(z)-1-len(cycles)
    pairs = sign_pairs(edges)
    k = len(cycles)
    assert min(map(sum, pairs)) == k and {(0, k), (k, 0)} <= pairs
    print(len(z), "vertices, prices", prices, "Gram", *cost, "slack rank", rank,
          "minimum sign sum", k)


compact()
square = ((0, 1, 2, 3), (1, 1, -1, 1), (0, 1))
certify([square], ((F(4, 5), F(3, 5)), (F(3, 5), F(4, 5))),
        (4, 3), (F(1, 5), F(2, 5)))
hexagon = ((0, 1, 2, 3, 4, 5), (-1, 1, 1, 1, 1, 1), (0, 1, 1))
second = ((2, 6, 7, 8, 9, 10), (1, -1, 1, -1, -1, 1), (1, 0, 1))
turns = ((F(24, 25), F(7, 25)), (F(4, 5), F(3, 5)))
certify([hexagon], turns, (15, 7), (F(1, 25), F(2, 5)))
certify([hexagon, second], turns, (15, 7), (F(2, 25), F(4, 5)), (9, 11, -1, 0))
overlap = [(i, j, -1 if (i, j) == (0, 2) else 1, int(j != 2))
           for i in (0, 1) for j in (2, 3, 4)]
assert min(map(sum, sign_pairs(overlap))) == 1
print("Overlapping negative squares, minimum sign sum 1")
