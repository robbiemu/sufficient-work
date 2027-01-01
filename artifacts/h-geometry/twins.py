"""Finite checks only. Run python3 -B artifacts/h-geometry/twins.py.

Column x packs the negative signs as bits indexed by row y. A swap
exchanges the two columns at a fixed label, toggling its kappa bit.
"""

from itertools import combinations
from math import log, sqrt


U, V = 7, 56


def dot(x, y):
    return (x & y).bit_count() & 1


def functions(y, extra):
    alpha, beta = y & 1, (y >> 3) & 1
    w = (y & 63) ^ (alpha * U) ^ (beta * V)
    f1 = alpha ^ beta ^ (w == 6) ^ (w == 48)
    f2 = beta ^ (w == 48) ^ (w == extra)
    return f1, f2


def columns(d, extras):
    labels = [a for a in range(d) if not dot(a, U)]
    table = []
    for kappa in (0, 1):
        for a in labels:
            tau = dot(a, V) + 2 * (a >> 6)
            col = 0
            for y in range(d):
                f1, f2 = functions(y, extras[tau])
                exponent = dot(a, y) ^ (dot(a, V) * f1) ^ (kappa * f2)
                col |= exponent << y
            table.append(col)
    return labels, table


def completion(base, swaps, rows, cols, probes=()):
    table = base.copy()
    half = len(base) // 2
    for x in swaps:
        table[x], table[x + half] = table[x + half], table[x]
    assert all((a ^ b).bit_count() == half for a, b in combinations(table, 2))
    observed = sum(1 << y for y in rows)
    assert all((a ^ b) & observed == 0 for a, b in zip(base, table))
    assert all(base[x] == table[x] for x in cols)
    assert all(((base[x] ^ table[x]) >> y) & 1 == 0 for y, x in probes)
    return table


def row(table, y):
    return tuple(1 - 2 * ((col >> y) & 1) for col in table)


def three_tables():
    labels, base = columns(64, (None, None))
    assert labels[:3] == [0, 3, 5] and labels[4] == 8
    rows = (0, 1, 2, 4, 8, 16, 32, 3, 5, 6, 17, 34)
    wide = [x for x, a in enumerate(labels) if dot(a, V)]
    a, b, c = [completion(base, swaps, rows, range(3)) for swaps in ([], [4], wide)]
    assert b[1] ^ b[5] ^ b[4] ^ b[32] == 0

    def compare(table):
        cells = sum((x ^ z).bit_count() for x, z in zip(a, table))
        common = {row(a, y) for y in range(64)} & {row(table, y) for y in range(64)}
        return cells, len(common)

    assert compare(b) == (64, 32) and compare(c) == (1024, 64)
    # Support {0,...,10,32}, only x=32 negative.
    def peak(table):
        raw = [sum(r[:11]) - r[32] for r in (row(table, y) for y in range(64))]
        p = max(map(abs, raw))
        return p, [y for y, z in enumerate(raw) if abs(z) == p]

    peaks = list(map(peak, (a, b, c)))
    assert peaks == [(12, [24, 56]), (10, [0, 24, 32, 56]), (12, [31, 63])]
    # Integrating 1/x on [1,2] gives 2/3 < ln 2 < 3/4 by strict convexity.
    assert 10**2 < 24 * 8 * 2 // 3 < 24 * 8 * 3 // 4 == 12**2
    print("64: (changed cells, shared rows)", compare(b), compare(c),
          "peaks", peaks, "raw target", sqrt(24 * log(256)))


def independent_swaps():
    # Restrict labels to span(U,V,64,128). The U coordinate is always zero.
    extras = (18, 20, 22, 34, 36, 38, 50, 52)
    labels, base = columns(256, extras)
    lines = [0] + [1 << i for i in range(8)]
    targets, probes = [], []
    for tau, t in enumerate(extras):
        assert all(functions(y, t) == (0, 0) for y in lines)
        f = [functions(y, t)[1] for y in range(256)]
        for h in (U, V, 64, 128):
            assert all(f[y ^ h] ^ f[y] == (h == V) for y in range(256))
        x = 32 * (tau // 2) + (5 if tau & 1 else 12)
        a = labels[x]
        assert dot(a, V) + 2 * (a >> 6) == tau
        targets.append(x)
        # At these rows only this class has f2 = 0. At V all have f2 = 1.
        probes.extend([(V ^ t, x), (V ^ t ^ U, x + 128)])
        assert all(functions(V ^ t, s)[1] == (s != t) for s in extras)

    sums = set()
    patterns = set()
    for bits in range(256):
        swaps = [x for i, x in enumerate(targets) if bits >> i & 1]
        table = completion(base, swaps, lines, lines, probes)
        r = row(table, V)[:128]
        assert all(sign == (-1 if x in swaps else 1) for x, sign in enumerate(r))
        patterns.add(tuple(r[x] for x in targets))
        sums.add(sum(sign * (-1)**x.bit_count() for x, sign in enumerate(r)))
    assert len(patterns) == 256 and sums == set(range(-8, 9, 2))
    print("256: targets", targets, "patterns", len(patterns), "parity mask sums", sorted(sums))


def span(generators):
    space = {0}
    for g in generators:
        space |= {g ^ x for x in space}
    return frozenset(space)


def transverse_planes():
    units = [1 << i for i in range(6)]
    spaces = {frozenset({0})}
    counts = []
    for c in reversed(range(6)):
        spaces = {s | {x ^ y for y in s} for s in spaces for x in range(1, 64) if x not in s}
        counts.append(len(spaces))
        planes = []
        for basis in combinations(units, c):
            p1, p2 = span(basis[:c // 2]), span(basis[c // 2:])
            left = {e ^ p for e in [0] + units for p in p1}
            planes.append((span(basis), {a ^ b for a in left for b in p2}))
        for space in spaces:
            differences = next(ds for plane, ds in planes if plane & space == {0})
            assert span(differences & space) == space
    assert counts == [63, 651, 1395, 651, 63, 1]
    print("F2^6: subspaces checked by dimension", counts)


if __name__ == "__main__":
    three_tables()
    independent_swaps()
    transverse_planes()
