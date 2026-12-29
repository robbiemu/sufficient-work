"""Exact small checks for affine row labels and arbitrarily shuffled columns.

Run python3 -B artifacts/h-geometry/shuffle.py. Hamming balls, brute-force
translations and enumeration of shifts check decisions, not asymptotic costs.
"""

from collections import Counter
from functools import cache
from random import Random

from flags import dot, random_labels, rectangles


def ball(k, radius):
    return [u for u in range(1 << k) if u.bit_count() <= radius]


def labels(k, m):
    return [sum(m(1 << j, x) << j for j in range(k)) for x in range(1 << k)]


def cheapest(lam, dual):
    counts = Counter(lam)
    cost, shift = min((sum(counts[t ^ u] for u in dual), t) for t in range(len(lam)))
    target = {shift ^ u for u in dual}
    xs = [x for x, label in enumerate(lam) if label in target]
    assert len(xs) == cost <= len(dual)
    return xs


def passes(m, v, ys, xs):
    return all(m(y ^ v, x) ^ m(y, x) == m(v, x) for x in xs for y in ys)


def directions(k, intervals, m):
    lam = labels(k, m)
    space = set(range(1 << k))
    for a, b in intervals:
        xs = cheapest(lam, ball(k, k-a))
        ys = ball(k, b)
        space &= {v for v in range(1 << k) if passes(m, v, ys, xs)}
    return space


def full(k, original):
    # After removing row signs, each row-pair difference must be constant in y.
    points = range(1 << k)
    rows = [[original(y, x) ^ original(y, 0) for x in points] for y in points]
    return {v for v in points if all(rows[y ^ v][x] ^ rows[y][x] == rows[v][x] ^ rows[0][x]
                                     for x in points for y in points)}


def recover(k, gap, read, original, pivot=None, interval=None):
    if not k:
        bit = read(0, 0)
        return lambda y, x: bit

    points = range(1 << k)
    anchors = [read(y, 0) for y in points]
    offsets = [read(0, x) ^ anchors[0] for x in points]

    @cache
    def m(y, x):
        return read(y, x) ^ anchors[y] ^ offsets[x]

    # Only the root knows its interval. Children inherit just the gap bound.
    intervals = [interval] if interval else [
        (a, b) for a in range(k+1) for b in range(a, min(k, a+gap)+1)]
    choices = directions(k, intervals, m)
    assert choices == full(k, original) and len(choices) > 1
    v = min(choices - {0}) if pivot is None else pivot
    assert v and v in choices
    rows = [y for y in points if not y & (v & -v)]
    cols = [[x for x in points if m(v, x) == b] for b in (0, 1)]
    assert len(cols[0]) == len(cols[1]) == len(rows)
    row_index = {y: i for i, y in enumerate(rows)}
    col_index = {x: (b, i) for b, xs in enumerate(cols) for i, x in enumerate(xs)}

    def restrict(table, xs):
        return lambda i, j: table(rows[i], xs[j])

    children = [recover(k-1, gap, restrict(read, xs), restrict(original, xs)) for xs in cols]

    def entry(y, x):
        b, j = col_index[x]
        r = y if y in row_index else y ^ v
        return children[b](row_index[r], j) ^ anchors[y] ^ anchors[r] ^ (b if r != y else 0)

    return entry


def check(k, a, b, original):
    choices = full(k, original) - {0}
    assert choices
    for pivot in sorted(choices):
        read = cache(original)
        entry = recover(k, b-a, read, original, pivot, (a, b))
        counts = read.cache_info()
        for y in range(1 << k):
            for x in range(1 << k):
                assert entry(y, x) == original(y, x), (k, pivot, y, x)
        assert read.cache_info() == counts
    return choices


def example(k, a, b, rng):
    rows = random_labels(k, rng)
    origin = rng.choice(rows)
    cols = list(range(1 << k))
    rng.shuffle(cols)
    signs, offsets = [[rng.randrange(2) for _ in rows] for _ in range(2)]
    cuts = [((1 << i) - 1, [rng.randrange(2) for _ in rows]) for i in range(a, b+1)]

    def original(y, x):
        u, w = rows[y] ^ origin, cols[x]
        bit = signs[y] ^ offsets[x] ^ dot(u, w)
        for low, table in cuts:
            bit ^= table[(u & low) | (w & ~low)]
        return bit

    return original


def repeated():
    # R has columns 1, 2, 4, 15. The fourth label bit is x1 + x2 + x3.
    def m(y, x):
        u = (y & 7) ^ (15 if y & 8 else 0)
        return dot(u, x) ^ (u & 3 == 3 and x & 8 != 0)

    lam = labels(4, m)
    assert Counter(lam) == {u: 2 for u in range(16) if u.bit_count() % 2 == 0}
    dual = ball(4, 2)
    assert sum(label in dual for label in lam) == 14
    assert len(cheapest(lam, dual)) == 8
    assert check(4, 2, 2, m) == {4, 11, 15}


def corner():
    # Place the 16 hidden suffix-1111 columns at physical weight at least six.
    heavy = [x for x in range(256) if x.bit_count() >= 6][:16]
    special = dict(zip(heavy, range(240, 256)))
    rest = iter(range(240))
    cols = [special[x] if x in special else next(rest) for x in range(256)]
    assert cols[0] == 0 and sorted(cols) == list(range(256))

    def m(y, x):
        return dot(y, cols[x]) ^ (y & 15 == 15 and cols[x] >= 240)

    assert not passes(m, 1, [14], [heavy[0]])
    assert all(passes(m, 1, ys, xs) for ys, xs in rectangles(8))
    assert not passes(m, 1, ball(8, 4), cheapest(labels(8, m), ball(8, 4)))


def swaps():
    # Two possible transpositions on one fixed query set. Row permutations
    # preserve mask feasibility, so this only obstructs a common shift choice.
    def swapped(r, s):
        return lambda y, x: dot({r: s, s: r}.get(y, y), x)

    left, right = swapped(2, 3), swapped(4, 6)
    queries = [(y, x) for y in range(8) for x in range(8)
               if (y not in (2, 3) or not x & 1) and (y not in (4, 6) or not x & 2)]
    assert len(queries) == 48
    assert all(left(y, x) == right(y, x) == dot(y, x) for y, x in queries)
    assert check(3, 2, 2, left) == {1}
    assert check(3, 2, 2, right) == {2}


if __name__ == "__main__":
    repeated()
    corner()
    swaps()
    print("repeated labels, shuffled corner and two transpositions passed")
    rng = Random(37)
    for k in range(2, 6):
        intervals = [(a, b) for a in range(1, k) for b in range(a, k)]
        count = sum(len(check(k, a, b, example(k, a, b, rng))) for a, b in intervals)
        print("bits", k, len(intervals), "intervals,", count, "root splits checked")
