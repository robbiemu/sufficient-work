"""Switches on a Walsh transcript. Exact signs, integer inputs scaled by d."""

from fractions import Fraction
from itertools import combinations
from math import comb


def parity(t, y):
    return (t & y).bit_count() & 1


def rank(vectors):
    pivots = {}
    for x in vectors:
        while x:
            p = x.bit_length()
            if p not in pivots:
                pivots[p] = x
                break
            x ^= pivots[p]
    return len(pivots)


def transcript(rows):
    """Ask the axes, then choose a row using the preceding column's answer."""
    d = len(rows)
    seen = [{0} for _ in rows]
    seen[0] = set(range(d))
    history = []
    prior = 0
    for y in range(1, d):
        t = 1 + 2 * prior
        seen[y].add(t)
        prior = (rows[t] >> y) & 1
        history.append((t, y, prior))
    return seen, history


def graph_check(seen):
    d = len(seen)
    k = d.bit_length() - 1
    edges = [[] for _ in range(d)]
    for y, z in combinations(range(d), 2):
        v = y ^ z
        assert abs(z - y) >= (1 << v.bit_length()) - v
        if not any(parity(t, v) for t in seen[y] | seen[z]):
            edges[v].append((y, z))
    harmonic = sum((Fraction(1, (1 << v.bit_length()) - v) for v in range(1, d)), Fraction(0))
    assert harmonic == sum(Fraction(1, j) for r in range(k) for j in range(1, (1 << r) + 1))
    assert harmonic <= k * (k + 1)
    vertices = range(1, d)
    b = [
        sum((1 << z) for z in vertices if all(parity(t, y) == parity(t, z) for t in seen[y]))
        for y in vertices
    ]
    sym = [sum(1 << z for z in vertices if (b[y - 1] >> z) & (b[z - 1] >> y) & 1) for y in vertices]
    expected = [1 << y for y in vertices]
    for pairs in edges:
        for y, z in pairs:
            expected[y - 1] |= 1 << z
            expected[z - 1] |= 1 << y
    assert expected == sym
    size = max(len(seen[y]) for y in vertices)
    assert rank(b) <= sum(comb(k, j) for j in range(size + 1))
    assert rank(sym) <= rank(b) ** 2
    count = sum(map(len, edges))
    assert len(vertices) ** 2 <= rank(sym) * (len(vertices) + 2 * count)
    print("edges", count, "ranks", rank(b), rank(sym))
    return edges


def main():
    k = 8
    d = 1 << k
    rows = [sum(parity(t, y) << y for y in range(d)) for t in range(d)]
    seen, history = transcript(rows)
    assert {p[0] for p in history} == {1, 3}
    edges = graph_check(seen)
    v = d // 2
    assert len(edges[v]) == d // 2 - 1
    inputs = [(d + y) * (-1) ** parity(y & 85, y >> 1) for y in range(d)]

    def dot(row):
        return sum(-a if (row >> j) & 1 else a for j, a in enumerate(inputs))

    old = max(abs(dot(row)) for row in rows)
    norm2 = sum(x * x for x in inputs)
    # 1/2 < ln(2) < 7/10, so 10 < 2 ln(4d) < 14.
    assert old**2 < 10 * norm2
    retained = inputs[0] - inputs[v]
    flip = 0
    for y, z in edges[v]:
        if (inputs[y] - inputs[z]) * retained < 0:
            flip |= (1 << y) | (1 << z)
    other = [row ^ flip if parity(t, v) else row for t, row in enumerate(rows)]
    assert transcript(other) == (seen, history)
    assert other[0] == 0 and not any(row & 1 for row in other)
    assert all((row ^ row2).bit_count() == d // 2 for row, row2 in combinations(other, 2))
    assert rank(other) == k
    labels = [y ^ v if flip >> y & 1 else y for y in range(d)]
    assert sorted(labels) == list(range(d)) and labels[0] == 0
    assert all((other[t] >> y) & 1 == parity(t, labels[y]) for t in range(d) for y in range(d))
    target = abs(dot(other[v]))
    assert target == abs(retained) + sum(abs(inputs[y] - inputs[z]) for y, z in edges[v])
    assert target**2 > 14 * norm2
    print(
        "d",
        d,
        "baseline",
        Fraction(old, d),
        "switched target",
        Fraction(target, d),
        "flipped pairs",
        flip.bit_count() // 2,
        "binary rank",
        rank(other),
    )


if __name__ == "__main__":
    main()
