"""Exact small replay of chain.md with raw negative-sign bits.

Hamming balls stand in for rank dispersers. Spaces are enumerated explicitly,
and a separate full-table check runs at every split. No asymptotic cost test.
"""

from functools import cache
from itertools import combinations
from random import Random


def dot(a, b):
    return (a & b).bit_count() % 2


def basis(vectors, occupied=(0,)):
    seen = set(occupied)
    for v in vectors:
        if v not in seen:
            seen |= {v ^ w for w in seen}
            yield v


def span(vectors):
    # Expansion order gives linear coordinates in the resulting space.
    result = [0]
    for v in basis(vectors):
        result += [v ^ w for w in result]
    return result


def perp(points, vectors):
    return {s for s in points if all(not dot(s, v) for v in vectors)}


def mixed_periods(points, tests, read, v):
    @cache
    def difference(y, x):
        return read(y, x) ^ read(y, x ^ v)

    space = points
    while True:
        failure = next((x for u in basis(space) for y, x in tests
                        if difference(y, x) != difference(y ^ u, x)), None)
        if failure is None:
            return set(space)
        col = [difference(y, failure) for y in points]
        space = [u for u in space if all(col[y] == col[y ^ u] for y in points)]


def weights(points, read, u, frequencies):
    periods = perp(points, frequencies)
    reps = span(basis(points, periods))
    signs = [1 - 2 * (read(u, x) ^ read(0, x)) for x in reps]
    return {s: (len(periods) * sum(a * (1 - 2 * dot(s, x))
                                  for x, a in zip(reps, signs))) ** 2
            for s in frequencies}


def close(seed, small, mass, d, bound):
    rows = {0, seed}
    while len(rows) <= bound and rows <= small.keys():
        freqs = span(s for u in rows for s in small[u])
        if len(freqs) > bound:
            return None
        contributors = set()
        for s in freqs:
            if sum(row.get(s, 0) for row in mass.values()) != d*d:
                return None
            contributors.update(u for u, row in mass.items() if row.get(s, 0))
        if contributors <= rows:
            assert len(rows) == len(freqs)
            return frozenset(rows), frozenset(freqs)
        rows = set(span(rows | contributors))
    return None


def discover(k, b, read):
    points = range(1 << k)
    # Union of T_i x T_{k-max(0,i-b)} for i = 0,...,k.
    tests = [(y, x) for y in points for x in points
             if y.bit_count() + x.bit_count() <= k + b]
    mixed = {v: mixed_periods(points, tests, read, v) for v in points
             if v.bit_count() <= b + 1}
    small = {}
    for u in points:
        directions = [v for v in mixed if u in mixed[v]]
        frequencies = perp(points, directions)
        if len(frequencies) <= 1 << b:
            small[u] = frequencies
    mass = {u: weights(points, read, u, w) for u, w in small.items()}
    splits = {}
    for u in small:
        if u and (split := close(u, small, mass, len(points), 1 << b)):
            splits[u] = split
    return mixed, small, mass, splits


def recover(ys, xs, b, probe, log, pivot=None):
    if len(ys) == 1:
        bit = probe(ys[0], xs[0])
        return lambda y, x: bit

    def read(y, x):
        return probe(ys[y], xs[x])

    data = discover(len(ys).bit_length() - 1, b, read)
    log.append((ys, xs, data))
    splits = data[-1]
    rows, freqs = splits[min(splits) if pivot is None else pivot]
    points = range(len(ys))
    reps = span(basis(points, rows))
    row_rep = {ys[r ^ u]: ys[r] for r in reps for u in rows}
    periods = span(perp(points, freqs))
    children = {}
    ratios = {}
    for t in span(basis(points, periods)):
        cols = [xs[t ^ v] for v in periods]
        child = recover([ys[r] for r in reps], cols, b, probe, log)
        for x in cols:
            children[x] = child, xs[t]
        ratios[xs[t]] = {y: probe(y, xs[t]) ^ probe(row_rep[y], xs[t]) for y in ys}

    def entry(y, x):
        child, anchor = children[x]
        return ratios[anchor][y] ^ child(row_rep[y], x)

    return entry


def audit(table, b, data):
    """Use all shifts and all entries. Enumerate tight spaces without Fourier closure."""
    mixed, small, mass, splits = data
    d = len(table)
    points = range(d)
    periods = {}
    for u in points:
        columns = [tuple(row[x] ^ table[y ^ u][x] for y, row in enumerate(table))
                   for x in points]
        periods[u] = {v for v in points if all(columns[x] == columns[x ^ v] for x in points)}
    assert all(mixed[v] == {u for u in points if v in periods[u]} for v in mixed)
    exact = {u: perp(points, periods[u]) for u in points}
    assert small == {u: w for u, w in exact.items() if len(w) <= 1 << b}

    for s in points:
        total = 0
        for u in points:
            square = sum(1 - 2 * (table[u][x] ^ table[0][x] ^ dot(s, x)) for x in points)**2
            if u in small:
                assert square == mass[u].get(s, 0)
            total += square
        assert total == d*d

    # Every shift in a tight space has at least d / 2^b periods.
    candidates = [u for u in points if u and len(periods[u]) * (1 << b) >= d]
    minimal = {}
    for dim in range(1, b + 1):
        for generators in combinations(candidates, dim):
            rows = set(span(generators))
            common = set.intersection(*(periods[u] for u in rows))
            if len(rows) == 1 << dim and len(rows) * len(common) == d:
                for u in rows - {0}:
                    minimal.setdefault(u, rows.copy()).intersection_update(rows)
    assert splits.keys() == minimal.keys()
    for u, (rows, freqs) in splits.items():
        assert rows == minimal[u]
        assert freqs == perp(points, set.intersection(*(periods[r] for r in rows)))


def check(table, b, pivot=None):
    probe = cache(lambda y, x: table[y][x])
    points = range(len(table))
    log = []
    entry = recover(points, points, b, probe, log, pivot)
    counts = probe.cache_info()
    for ys, xs, data in log:
        audit([[table[y][x] for x in xs] for y in ys], b, data)
    assert [[entry(y, x) for x in points] for y in points] == table
    assert probe.cache_info() == counts
    _, _, root = log[0]
    splits = root[-1]
    if pivot is None:
        tried = {splits[min(splits)]}
        for seed, split in splits.items():
            if split not in tried:
                tried.add(split)
                check(table, b, seed)
    return splits


def example(blocks, rng):
    d = 1 << sum(blocks)

    def affine():
        labels = [0]
        while len(labels) < d:
            v = rng.randrange(d)
            if v not in labels:
                labels += [v ^ u for u in labels]
        offset = rng.randrange(d)
        return [u ^ offset for u in labels]

    def local(n):
        p, q = (rng.sample(range(n), n) for _ in range(2))
        a, c = (rng.choices([0, 1], k=n) for _ in range(2))
        return [[a[i] ^ c[j] ^ dot(p[i], q[j]) for j in range(n)] for i in range(n)]

    rows, cols = affine(), affine()
    table = [[0] * d for _ in rows]
    low = 1
    for width in blocks:
        n = 1 << width
        lines = [local(n) for _ in range(d // n)]
        for i, y in enumerate(rows):
            for j, x in enumerate(cols):
                line = lines[y % low + low * (x // (low * n))]
                table[i][j] ^= line[y // low % n][x // low % n]
        low *= n
    return table


def boundary():
    # A cycles the three nonzero two-bit labels. The first output bit
    # switches the final Walsh line between I and A on its row labels.
    cycle = [0, 2, 3, 1]
    table = [[(y & x & 1) ^ dot(cycle[y >> 1] if y & 1 else y >> 1, x >> 1)
              for x in range(8)] for y in range(8)]
    data = discover(3, 1, lambda y, x: table[y][x])
    audit(table, 1, data)
    assert set(data[1]) == {0} and not data[-1]
    splits = check(table, 2)
    high = {0, 2, 4, 6}
    assert splits == {u: (high, high) for u in high - {0}}
    print("no binary split, seed 2 grows to", sorted(splits[2][0]))


if __name__ == "__main__":
    boundary()
    rng = Random(37)
    for blocks in [(2, 2), (2, 2, 2), (3, 3), (1, 2, 3), (2, 1, 1)]:
        choices = check(example(blocks, rng), max(blocks))
        print("blocks", blocks, "root seeds", len(choices), "splits", len(set(choices.values())))
