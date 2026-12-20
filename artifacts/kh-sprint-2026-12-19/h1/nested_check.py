"""Affine sampling, blockers and a hyperbolic transcript, over the rationals."""

from fractions import Fraction as F
from itertools import product
from adaptive_check import rank
from moore_check import subspaces, dot


def sign(x, y):
    return (-1) ** dot(x, y)


def moments():
    d, g = 8, 4
    G = range(d)
    s = [1, -1, -1, -1, 1, -1, 1, 1]
    # Integer arrays scaled by sqrt(d) for b and sqrt(dg) for H.
    b = [sum(sign(x, y) * s[y] for y in G) for x in G]
    peak = max(map(abs, b))
    forbidden = {0, 2, 3}
    avoids = 0
    draws = []
    for x, v, w in product(G, repeat=3):
        labels = (x, x ^ v, x ^ w, x ^ v ^ w)
        avoids += forbidden.isdisjoint(labels)
        H = [sum(b[t] * sign(t, y) for t in labels) for y in G]
        draws.append([h * h for h in H])
        if len(set(labels)) != g:
            continue
        assert sum(h * h for h in H) == d * sum(b[t] ** 2 for t in labels)
        for y in G:
            D = [z for z in G if dot(z ^ y, v) == dot(z ^ y, w) == 0]
            assert H[y] == g * sign(x, y) * sum(sign(x, z) * s[z] for z in D)
    assert F(avoids, len(draws)) >= F(d - len(forbidden), d) ** g
    for y in G:
        assert F(sum(row[y] for row in draws), len(draws) * d * g) == 1 + F(g - 1, d)
        for z in G:
            c = F(sum(b[t] ** 2 * sign(t, y ^ z) for t in G), d**2)
            mixed = F(sum(row[y] * row[z] for row in draws), len(draws) * (d * g) ** 2)
            assert mixed <= 1 + 2 * c * c + F(peak**2, d * g) + F(4 * peak + 8 * g, d)
    print("maps", len(draws), "avoiding", avoids, "mixed moments", d * d)


def nested_lists(k):
    d = 1 << k
    spaces = subspaces(k)
    all_points = set(range(d))
    # Every affine r-flat has a member of weight at most k-r by eliminating r pivots.
    blocks = [{x for x in all_points if x.bit_count() <= k - r} for r in range(k + 1)]
    neighborhoods = [set() for _ in all_points]
    for r in range(k + 1):
        for x in blocks[r]:
            neighborhoods[x].update(blocks[k - r])
    assert all(a <= b or b <= a for a, b in product(neighborhoods, repeat=2))
    for U, basis in spaces.items():
        r = len(basis)
        h = 1 << r
        heavy = {x for x, cols in enumerate(neighborhoods) if 2 * len(cols) >= h}
        for y in all_points:
            if y != min(y ^ v for v in U):
                continue
            R = {y ^ v for v in U}
            assert R & blocks[r] and R & heavy
            observed = set().union(*(neighborhoods[x] for x in R))
            assert len({tuple(dot(x, w) for w in basis) for x in observed}) == h
    print("K", k, "directions", len(spaces), "cells", sum(map(len, neighborhoods)))


def switch():
    d = 256
    G = range(d)
    s = [sign(y & 21, y >> 1) * (-1 if y >= d // 2 else 1) for y in G]
    rows = [sum(dot(x, y) << y for y in G) for x in G]

    def peak(table):
        return max(abs(sum(a * (-1) ** ((row >> y) & 1) for y, a in enumerate(s))) for row in table)

    toggles = sum(1 << y for y in G if s[y] * sign(d // 2, y) < 0)
    changed = [row ^ toggles if x >= d // 2 else row for x, row in enumerate(rows)]
    for x in G:
        assert (changed[x] ^ rows[x]) & ((1 << (d // (x + 1))) - 1) == 0
    assert rank(changed) == 8 and len(set(changed)) == d
    assert all((a ^ b).bit_count() == d // 2 for i, a in enumerate(changed) for b in changed[:i])
    assert peak(rows) == 32 and peak(changed) == d
    print("hyperbola", d, "probes", sum(d // (x + 1) for x in G), "peak", peak(rows), peak(changed))


if __name__ == "__main__":
    moments()
    nested_lists(5)
    switch()
