"""Small exact checks for pair-cancellation.md.  Standard library only."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import comb
from random import Random


def double(matrices):
    n = len(matrices[0])
    return [
        tuple(u[i] + v[i] for i in range(n))
        + tuple(tuple(e[i] * x for x in u[i]) + tuple(-e[i] * x for x in v[i]) for i in range(n))
        for u, v in product(matrices, repeat=2)
        for e in product((1, -1), repeat=n)
    ]


def walsh(d):
    return tuple(tuple((-1) ** ((i & j).bit_count() % 2) for j in range(d)) for i in range(d))


def sign_orbit4():
    A = walsh(4)
    P = list(permutations(range(4)))
    E = list(product((1, -1), repeat=4))
    return sorted(
        {
            tuple(tuple(r[i] * s[j] * A[p[i]][q[j]] for j in range(4)) for i in range(4))
            for p, q, r, s in product(P, P, E, E)
        }
    )


def cyclic16():
    d = 16
    A = walsh(d)
    return [
        tuple(
            tuple(
                (-1 if i == a or j == b else 1) * A[i][(j + t) % 3 if j < 3 else j]
                for j in range(d)
            )
            for i in range(d)
        )
        for t in range(3)
        for a, b in [(-1, -1)] + [(i, -1) for i in range(d)] + [(-1, j) for j in range(d)]
    ]


def reduce_label(W, x):
    for w in W:
        x = min(x, x ^ w)
    return x


def span(labels):
    W = []
    for x in labels:
        x = reduce_label(W, x)
        if x:
            W.append(x)
            W.sort(reverse=True)
    return W


def check(F, expected):
    A = F[0]
    d = len(A)
    assert len(F) == len(set(F))
    cells = [(i, j) for i in range(d) for j in range(d)]
    rows = [(i, k) for i in range(d) for k in range(d) if i != k]
    for B in F:
        for i, k in rows:
            assert sum(B[i][j] * B[k][j] for j in range(d)) == 0
    labels = {(i, j): sum(int(B[i][j] != A[i][j]) << b for b, B in enumerate(F)) for i, j in cells}
    q = len(span(labels.values()))
    u = Counter()
    for i, k in rows:
        stacks = {}
        for j in range(d):
            key = (labels[i, j] ^ labels[k, j], A[i][j] * A[k][j])
            opposite = (key[0], -key[1])
            if stacks.get(opposite):
                stacks[opposite].pop()
            else:
                stacks.setdefault(key, []).append(j)
        for lst in stacks.values():
            for j in lst:
                u[i, j] += 1
    assert (len(F), q, sum(u.values())) == expected, (len(F), q, sum(u.values()))
    C = 2 * sum(Fraction(1, a) for a in range(1, d + 2)) - 1
    rng = Random(174)
    stages = 0
    for it in range(50):
        size = 0 if it == 0 else rng.randrange(q + 1)
        W = span(labels[e] for e in rng.sample(cells, size))
        current = {e: reduce_label(W, labels[e]) for e in cells}
        assert d * (q - len(W)) <= sum(C + u[e] for e in cells if current[e])
        i = rng.randrange(d)
        V = [j for j in range(d) if current[i, j]]
        v = len(V)
        bound = v + sum(u[i, j] for j in V)
        order = rng.sample([k for k in range(d) if k != i], d - 1)
        while v and order:
            L = len({current[i, j] for j in V} - {0})
            total_drop = 0
            for k in order:
                Wnext = span([current[k, j] for j in range(d)])
                nxt = {reduce_label(Wnext, current[i, j]) for j in V} - {0}
                total_drop += L - len(nxt)
            assert 2 * v * d * total_drop >= max(0, d * L - bound) ** 2
            k = order.pop()
            Wnext = span([current[k, j] for j in range(d)])
            current = {e: reduce_label(Wnext, current[e]) for e in cells}
            stages += 1
    print(
        f"d={d} members={len(F)} binary dimension={q} unmatched={sum(u.values())} drift checks={stages}"
    )


if __name__ == "__main__":
    family = double(double([((1,),), ((-1,),)]))
    check(family, (256, 8, 0))
    orbit = sign_orbit4()
    check(orbit, (768, 11, 48))
    pair_counts = Counter((B[0], B[1]) for B in orbit)
    assert len(pair_counts) == 16 * comb(4, 2) and set(pair_counts.values()) == {8}
    check(cyclic16(), (99, 33, 768))
