"""Small exact replay of hidden binary flags. Entries are negative-sign bits.

Hamming balls replace rank dispersers here. The replay enumerates subspaces
and checks entire tables, so it does not test the asymptotic work bound.
"""

from functools import cache
from random import Random


def dot(y, x):
    return (y & x).bit_count() % 2


def basis(space):
    span = {0}
    for v in space:
        if v not in span:
            span |= {v ^ w for w in span}
            yield v


def rectangles(k):
    balls = [[x for x in range(1 << k) if x.bit_count() <= i] for i in range(k+1)]
    return [(balls[i], balls[k-i]) for i in range(1, k+1)]


def directions(k, g):
    points = range(1 << k)
    tests = rectangles(k)
    space = points
    while True:
        failure = next((x for v in basis(space) for ys, xs in tests
                        for x in xs for y in ys if g(y ^ v, x) ^ g(y, x) ^ g(v, x)), None)
        if failure is None:
            break
        col = [g(y, failure) for y in points]
        space = [v for v in space if all(col[y ^ v] ^ col[y] == col[v] for y in points)]

    # Read only basis rows. Linearity in v gives all combinations for free.
    rows = {0: [0] * len(points)}
    for v in basis(space):
        row = [g(v, x) for x in points]
        rows.update({v ^ w: [a ^ b for a, b in zip(row, other)]
                     for w, other in rows.items()})
    choices = {}
    for v, row in rows.items():
        mask = sum(row[1 << i] << i for i in range(k))
        if v and all(row[x] == dot(mask, x) for x in points):
            assert mask
            choices[v] = mask
    return choices


def recover(k, read, pivot=None):
    if not k:
        bit = read(0, 0)
        return lambda y, x: bit

    points = range(1 << k)
    anchors = [read(y, 0) for y in points]
    offsets = [read(0, x) ^ anchors[0] for x in points]

    @cache
    def g(y, x):
        return read(y, x) ^ anchors[y] ^ offsets[x]

    choices = directions(k, g)
    v = min(choices) if pivot is None else pivot
    mask = choices[v]
    rows = [y for y in points if not y & (v & -v)]
    # Increasing order parametrizes each half by the free bits in order.
    # The lowest set bit of mask is determined by the higher bits and b.
    cols = [[x for x in points if dot(mask, x) == b] for b in (0, 1)]
    row_index = {y: i for i, y in enumerate(rows)}
    col_index = {x: (b, i) for b, xs in enumerate(cols) for i, x in enumerate(xs)}
    children = [recover(k-1, lambda i, j, xs=xs: read(rows[i], xs[j])) for xs in cols]

    def entry(y, x):
        b, j = col_index[x]
        if y in row_index:
            return children[b](row_index[y], j)
        r = y ^ v
        return children[b](row_index[r], j) ^ anchors[y] ^ anchors[r] ^ b

    return entry


def random_labels(k, rng):
    labels = [0]
    while len(labels) < 1 << k:
        v = rng.randrange(1 << k)
        if v not in labels:
            labels += [v ^ y for y in labels]
    return labels


def example(k, rng):
    rows, cols = random_labels(k, rng), random_labels(k, rng)
    signs, offsets = [[rng.randrange(2) for _ in rows] for _ in range(2)]
    cuts = [(1 << i) - 1 for i in range(1, k)]
    tables = [[rng.randrange(2) for _ in rows] for _ in cuts]

    def original(y, x):
        u, w = rows[y], cols[x]
        bit = signs[y] ^ offsets[x] ^ dot(u, w)
        for low, table in zip(cuts, tables):
            bit ^= table[(u & low) | (w & ~low)]
        return bit

    return original


def check(k, original):
    points = range(1 << k)

    def g(y, x):
        return original(y, x) ^ original(y, 0) ^ original(0, x) ^ original(0, 0)

    # Independent full-table test of every candidate and its linear form.
    table = [[g(y, x) for x in points] for y in points]
    expected = {}
    for v in range(1, 1 << k):
        if all(table[y ^ v][x] ^ table[y][x] == table[v][x] for y in points for x in points):
            for mask in points:
                if all(table[v][x] == dot(mask, x) for x in points):
                    expected[v] = mask
    assert directions(k, g) == expected and expected
    for pivot in expected:
        probe = cache(original)
        recovered = recover(k, probe) if pivot == min(expected) else recover(k, probe, pivot)
        counts = probe.cache_info()
        for y in points:
            for x in points:
                assert recovered(y, x) == original(y, x), (k, pivot, y, x)
        assert probe.cache_info() == counts
    return expected


def boundaries():
    # v = e1 leaves the defect y2 y3 x4 x5 x6. Both extreme cuts miss it.
    def corner(y, x):
        return dot(y, x) ^ (y & 7 == 7 and x & 56 == 56)

    hits = [i for i, (ys, xs) in enumerate(rectangles(6), 1)
            if any(corner(y ^ 1, x) ^ corner(y, x) ^ corner(1, x) for y in ys for x in xs)]
    assert hits == [2, 3]
    assert check(6, corner) == {v: v for v in range(8, 64, 8)}

    # All shifts pass the derivative test, but e1 has nonlinear row x1 + x2 x3.
    def early(y, x):
        return dot(y, x) ^ (y & 1 and x & 6 == 6)

    choices = check(3, early)
    assert choices == {2: 2, 4: 4, 6: 6}
    print("defect hits", hits, "early split choices", sorted(choices))


if __name__ == "__main__":
    boundaries()
    rng = Random(37)
    for k in range(1, 7):
        count = sum(len(check(k, example(k, rng))) for _ in range(4))
        print("bits", k, "four examples,", count, "root splits checked")
