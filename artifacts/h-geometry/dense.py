"""Exact replay for one dense cut, given its position and dephased signs.

Use all coordinate projections, explicit spans and exhaustive translations.
The checks concern recovery and routing, not asymptotic costs.
"""

from functools import cache
from itertools import combinations
from random import Random

from chain import basis, dot, span
from multicoset import decode, label, sparse, walsh


def samples(units, k):
    planes = [span(h) for h in combinations(units, k)]
    return planes, sorted({y ^ e for p in planes for y in p for e in [0] + units})


def recover(n, r, probe):
    d = 1 << n
    points = range(d)
    units = [1 << i for i in range(n)]
    read = cache(probe)
    labels = [sum(e for e in units if read(e, x) < 0) for x in points]
    columns = [[] for _ in points]
    for x, f in enumerate(labels):
        columns[f].append(x)
    first = read.cache_info().misses

    # Fix the entire second batch before decoding any correction.
    dual, fs = samples(units, r)
    planes, ys = samples(units, n - r)
    cost, shift = min((sum(len(columns[f ^ a]) for f in fs), a) for a in points)
    assert cost <= len(fs)
    batch = {x: {y: read(y, x) * (1 - 2 * dot(y, f ^ shift)) for y in ys}
             for f in fs for x in columns[f ^ shift]}
    second = read.cache_info().misses - first
    known = {x: tuple(sorted(decode(row, planes, units, d).items()))
             for x, row in batch.items()}

    # One integer per multiset, including the empty multiset. Translation
    # can change Walsh signs but preserves the span of the support.
    ids = {}
    codes = {}
    for f in fs:
        group = tuple(sorted(known[x] for x in columns[f ^ shift]))
        codes[f] = ids.setdefault(group, len(ids))
    spectrum = decode(codes, dual, units, d)
    directions = list(basis(sorted(spectrum)))
    subspace = span(directions)
    complement = list(basis(units, subspace))
    reps = span(complement)
    groups = {}
    for f, code in codes.items():
        t = label(f ^ shift, directions)
        previous = groups.setdefault(t, code)
        assert previous == code
    assert len(groups) == len(subspace)
    assert spectrum == sparse(groups[label(f ^ shift, directions)] for f in points)

    # Each member occupies a distinct output key. Invert its restriction
    # to the complement once, using spectra scaled by d.
    members = list(ids)
    phases = {}
    routes = {t: [] for t in groups}
    for t, code in groups.items():
        for correction in members[code]:
            z, = {label(v, directions) for v, _ in correction}
            b = t ^ z
            assert b not in phases
            routes[t].append(b)
            weights = [0] * len(reps)
            for v, a in correction:
                weights[label(v, complement)] += a
            values = walsh(weights)
            assert all(abs(v) == d for v in values)
            phases[b] = [v // d for v in values]
    assert len(phases) == len(subspace)

    # Only unsampled columns with ambiguous keys need a third batch.
    slots = []
    for x, f in enumerate(labels):
        t = label(f, directions)
        if len(routes[t]) == 1:
            b, = routes[t]
        elif x in known:
            b = t ^ label(known[x][0][0], directions)
        else:
            b = sum((read(u, x) < 0) << i for i, u in enumerate(directions))
        assert b in routes[t]
        slots.append((b, label(f, complement)))
    assert len(set(slots)) == d
    third = read.cache_info().misses - first - second
    moved = sum(b != t for t in routes for b in routes[t])
    print("dim S", len(directions), "max multiplicity", max(map(len, columns)),
          "moved", moved, "shift", shift, "columns", cost, "probes", first, second, third)

    def apply(vector):
        rows = [[0] * len(reps) for _ in subspace]
        for (b, j), value in zip(slots, vector):
            rows[b][j] = value
        partial = [walsh(row) for row in rows]
        result = [0] * d
        for i, w in enumerate(reps):
            line = walsh(partial[b][i] * phases[b][i] for b in range(len(subspace)))
            for u, value in zip(subspace, line):
                result[w ^ u] = value
        return result

    return apply, subspace, moved, third


def check(pi, dimension, moved, extra_probes=0):
    # Low three bits are the hidden prefix. The suffix units have prefixes
    # 3, 5, 6. Assigning g there changes the observed suffix from t to pi[t].
    rows = span([1, 2, 11, 4, 21, 38])
    rng = Random(37)
    cols = [0] + rng.sample(range(1, 64), 63)
    table = []
    for x in cols:
        t = x >> 3
        delta = t ^ pi[t]
        flips = {p for i, p in enumerate((3, 5, 6)) if delta >> i & 1}
        if flips and len(flips) % 2 == 0:
            flips.add(7)
        column = [1 - 2 * (dot(y, x) ^ ((y & 7) in flips)) for y in rows]
        assert len(sparse(column)) == (8 if flips else 1)
        table.append(column)
    apply, subspace, changes, third = recover(6, 3, lambda y, x: table[x][y])
    assert set(subspace) == {rows.index(t << 3) for t in range(1 << dimension)}
    assert changes == moved and third == extra_probes
    for x, column in enumerate(table):
        assert apply([int(i == x) for i in range(64)]) == column
    vector = [rng.randrange(-9, 10) for _ in cols]
    assert apply(vector) == [sum(a * b for a, b in zip(row, vector)) for row in zip(*table)]


if __name__ == "__main__":
    check([0, 2, 4, 6, 3, 1, 7, 5], 3, 7)
    check([0, 2, 3, 1, 4, 6, 7, 5], 2, 3)
    check(list(range(8)), 0, 0)
    check([0, 0, 0, 6, 3, 1, 7, 5], 3, 7, 9)
    check([0, 0, 3, 1, 4, 4, 7, 5], 2, 3, 8)
    check([0] * 8, 3, 7, 24)
