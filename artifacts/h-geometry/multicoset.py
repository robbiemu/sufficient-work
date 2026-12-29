"""Exact second batch given clean base spectra. All spectra are scaled by d.

Use Hamming balls, all coordinate projections and explicit subspace lists.
The finite checks do not test first-batch recovery or asymptotic costs.
"""

from itertools import combinations
from random import Random

from chain import basis, dot, perp, span


def walsh(values):
    a = list(values)
    step = 1
    while step < len(a):
        for start in range(0, len(a), 2 * step):
            for i in range(start, start + step):
                a[i], a[i + step] = a[i] + a[i + step], a[i] - a[i + step]
        step *= 2
    return a


def sparse(values):
    return {f: a for f, a in enumerate(walsh(values)) if a}


def sign(spectrum, y, d):
    total = sum(a * (1 - 2 * dot(f, y)) for f, a in spectrum.items())
    assert abs(total) == d
    return total // d


def label(f, directions):
    return sum(dot(f, v) << i for i, v in enumerate(directions))


def decode(samples, planes, units, d):
    # An injective projection preserves every term. Collisions strictly
    # decrease the number of occupied bins, even without cancellation.
    bins, plane = max(((sparse(samples[y] for y in p), p) for p in planes),
                      key=lambda pair: len(pair[0]))
    shifted = [walsh(samples[y ^ e] for y in plane) for e in units]
    spectrum = {}
    for j, a in bins.items():
        assert all(abs(t[j]) == abs(a) for t in shifted)
        f = sum(e for e, t in zip(units, shifted) if t[j] == -a)
        spectrum[f] = a * (d // len(plane))
    return spectrum


def recover(n, r, s, base, probe):
    d = 1 << n
    radius = r + (s - 1).bit_length()
    chosen = [x for x, c in enumerate(base) if any(f.bit_count() <= radius for f in c)]
    units = [1 << i for i in range(n)]
    planes = [span(h) for h in combinations(units, n - r)]
    rows = sorted({y ^ e for p in planes for y in p for e in [0] + units})
    batch = {x: {y: probe(y, x) * sign(base[x], y, d) for y in rows} for x in chosen}
    learned = {x: decode(samples, planes, units, d) for x, samples in batch.items()}
    if all(g == {0: d} for g in learned.values()):
        return learned, None

    periods = perp(range(d), set().union(*learned.values()))
    assert 1 << r <= len(periods) <= s << r
    directions = list(basis(sorted(periods)))
    corrections = {}
    for x, g in learned.items():
        for f in base[x]:
            previous = corrections.setdefault(label(f, directions), g)
            assert previous == g
    assert len(corrections) == len(periods)
    return learned, (directions, corrections)


def apply(base, model, vector):
    d = len(base)
    a = [0] * d
    for c, value in zip(base, vector):
        for f, weight in c.items():
            a[f] += weight * value
    if model is None:
        return [v // d for v in walsh(a)]

    directions, corrections = model
    periods = span(directions)
    complement = list(basis(range(d), periods))
    reps = span(complement)
    groups = [[0] * len(reps) for _ in periods]
    for f, value in enumerate(a):
        groups[label(f, directions)][label(f, complement)] = value
    partial = [walsh(group) for group in groups]
    result = [0] * d
    for i, y in enumerate(reps):
        line = walsh(row[i] * sign(corrections[t], y, d) for t, row in enumerate(partial))
        for u, value in zip(periods, line):
            assert value % d == 0
            result[y ^ u] = value // d
    return result


def check(n, r, s, flips, extra):
    d = 1 << n
    points = range(d)
    rng = Random(187 + n)
    rows = span(rng.sample(range(1, d), d - 1))
    cols = [0] + rng.sample(range(1, d), d - 1)
    m = n - r
    mask = (1 << m) - 1
    hidden = {y for y in points if not rows[y] & mask}
    suffix = [rows.index(1 << i) for i in range(m, n)]
    assert all(len(bad) <= s and bad <= set(range(1 << m)) for bad in flips.values())

    # A single cut on two low row bits and the high column bit.
    clean = [[1 - 2 * (dot(u, w) ^ ((u & 3) == 3 and w >> (n - 1)))
              for u in rows] for w in cols]
    base = [sparse(column) for column in clean]
    assert {len(c) for c in base} == {1, 4}
    assert all(label(f, suffix) == cols[x] >> m for x, c in enumerate(base) for f in c)
    factors = [[1 - 2 * ((u & mask) in flips.get(w >> m, ())) for u in rows] for w in cols]
    actual = [[clean[x][y] * factors[x][y] for y in points] for x in points]
    for table in (clean, actual):
        masks = [sum((v < 0) << y for y, v in enumerate(col)) for col in table]
        assert all((a ^ b).bit_count() == d // 2 for a, b in combinations(masks, 2))
    probes = set()

    def probe(y, x):
        assert (y, x) not in probes
        probes.add((y, x))
        return actual[x][y]

    learned, model = recover(n, r, s, base, probe)
    count = len(probes)
    assert len(learned) < d and count < d*d
    assert all(g == sparse(factors[x]) for x, g in learned.items())
    assert (model is None) == (not flips)
    if model:
        directions, corrections = model
        exact = {v for v in points if all(g[y] == g[y ^ v] for g in factors for y in points)}
        assert hidden <= exact == set(span(directions))
        assert len(directions) == r + extra
        assert any(x not in learned and -1 in factors[x] for x in points)
        if extra:
            # Taking only the first frequency of each sampled column misses labels.
            first = {label(next(iter(base[x])), directions) for x in learned}
            assert first < corrections.keys()

    for x, c in enumerate(base):
        g = corrections[label(next(iter(c)), directions)] if model else {0: d}
        assert not model or all(corrections[label(f, directions)] == g for f in c)
        assert all(sign(c, y, d) * sign(g, y, d) == actual[x][y] for y in points)
        assert apply(base, model, [int(j == x) for j in points]) == actual[x]
    vector = [rng.randrange(-9, 10) for _ in points]
    assert apply(base, model, vector) == [sum(actual[x][y] * vector[x] for x in points)
                                          for y in points]
    assert len(probes) == count
    print("n r s", n, r, s, "columns", len(learned), "probes", count,
          "period dimension", len(directions) if model else "clean")


if __name__ == "__main__":
    check(4, 2, 1, {}, 0)
    check(5, 2, 1, {2: {3}}, 0)
    check(6, 2, 3, {1: {1}, 2: {2, 3}, 3: {4, 5, 6}}, 0)
    check(7, 3, 2, {1: {2, 3}, 4: {4, 5}, 6: {6, 7}}, 1)
    check(7, 2, 4, {1: {4, 5, 6, 7}, 2: {8, 9, 10, 11}}, 2)
