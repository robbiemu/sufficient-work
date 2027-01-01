"""Run python3 -B artifacts/h-geometry/combined.py for a finite replay.

Use a known cut c=4, explicit spaces, full menus and B, and two rank maps
specific to the fixture. Supply unordered dense lists free after selection.
Check both score rules and assignment, without testing list construction,
asymptotic costs or the need for a second batch.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations

from chain import basis, dot, perp, span
from multicoset import label, walsh


D, C, R = 1024, 16, 64
POINTS, WORDS = range(D), range(2 * C)
UNITS = [1 << i for i in range(10)]
SHEAR = (3, 5, 6, 7, 9, 10)
V = span([p | (16 << i) for i, p in enumerate(SHEAR)])


def bits(rows):
    return sum(1 << y for y in rows)


def fixture():
    special = {0, 1, 2, 3, 32, 33, 34, 35}
    keys = [(j & 2) | (j >> 5) if j in special else j & 31 for j in range(R)]
    roots = [min(j, j ^ (2 if j in special else 1)) for j in range(R)]
    pairs = sorted(set(roots))
    hidden = [(y, y ^ V[y >> 4], y >> 4) for y in POINTS]
    raw, expected = [], []
    for j, k in enumerate(keys):
        flips = {p for i, p in enumerate(SHEAR) if (j ^ k) >> i & 1}
        flips.update(11 + i for i in range(5) if pairs.index(roots[j]) >> i & 1)
        for a in range(C):
            raw.append(bits(y for y, p, v in hidden if dot(a, p) ^ dot(j, v) ^ (p in flips)))
            expected.append(a | ((k ^ label(a, SHEAR)) << 4))
    assert raw[0] == 0 and all(not col & 1 for col in raw)
    assert all((x ^ y).bit_count() == D // 2 for x, y in combinations(raw, 2))
    return raw, expected, {j ^ k for j, k in enumerate(keys)}


def scores(columns, labels, patterns, periods, cap, global_pass=False):
    load, cells = Counter(), defaultdict(list)
    for x in columns:
        key = patterns[x] if global_pass else None
        z = next(z for z in WORDS if load[z, key] < cap)  # no discards
        load[z, key] += 1
        for e in WORDS:
            cells[z ^ e, patterns[x]].append(labels[x])

    generators = list(basis(sorted(periods)))
    index = {a: i for i, a in enumerate(span(generators))}
    hist = [0] * len(periods)
    for cell in cells.values():
        for a in cell:
            for b in cell:
                hist[index[a ^ b]] += 1
    transformed = walsh(hist)
    reps = {}
    for q in POINTS:
        reps.setdefault(label(q, generators), q)
    assert len(reps) == len(periods)
    # With full B every center sees every column. Cross-check the
    # transform directly by squaring signed sums at a single center.
    center = [cell for (t, _), cell in cells.items() if t == 0]
    for i, q in reps.items():
        direct = sum(sum(1 - 2 * dot(q, a) for a in cell) ** 2 for cell in center)
        assert transformed[i] == len(WORDS) * direct
    scale = len(WORDS) ** 3 * (R if global_pass else 1)
    return {q: Fraction(4 * transformed[i], scale) for i, q in reps.items()}, sum(hist)


def check():
    raw, expected, deltas = fixture()
    # H^T(p,t) has hidden coordinates (p,t e). Full B makes every
    # translated list cover the same rows, so one mask tests equality.
    maps = [span([1, 2, 4, 8, V[e]]) for e in (1, 32)]
    for delta in {a ^ b for a, b in combinations(deltas, 2)}:
        assert any(len({(y ^ V[y >> 4], dot(delta, y >> 4)) for y in image}) == 32
                   for image in maps)
    panel = bits(set().union(*maps))
    mask = panel | bits([0] + UNITS)
    first = [raw[0]] + [col & mask for col in raw[1:]]
    labels = [sum(e for e in UNITS if col >> e & 1) for col in first]
    assert labels == expected
    gauges = [bits(y for y in POINTS if dot(y, a)) for a in labels]
    patterns = [(col ^ g) & panel for col, g in zip(first, gauges)]
    assert all(len(set(patterns[x:x + C])) == 1 for x in range(0, D, C))
    assert len(set(patterns)) == 32 and set(Counter(patterns).values()) == {2 * C}
    scores1, pairs1 = scores(POINTS, labels, patterns, POINTS, 64 * 2**2, True)
    ideal4 = {q: 7 * (v & 1 == 0) + (v & 2 == 0) for v, q in enumerate(V)}
    assert all(4 * scores1[q] == ideal4.get(q, 0) for q in POINTS)
    w = set(span(q for q, s in scores1.items() if s >= Fraction(1, 2)))
    assert w == set(V[::2])

    counts = Counter(labels)
    assert set(counts.values()) == {2}
    p0 = {b for b in POINTS if all(counts[a] == counts[a ^ b] for a in POINTS)}
    periods = p0 & perp(POINTS, w)
    u = perp(POINTS, periods)
    assert len(p0) == 512 and len(periods) == 32 and u == w
    groups = defaultdict(list)
    for x, a in enumerate(labels):
        groups[min(a ^ b for b in periods)].append(x)
    assert len(groups) == 16
    kept, pairs2 = [], 0
    for a, columns in groups.items():
        slots = counts[a] * len(periods) // C
        assert slots == 4 and len(columns) == slots * C
        scores2, pairs = scores(columns, labels, patterns, periods, slots)
        pairs2 += pairs
        kept.extend(q for q, s in scores2.items() if s >= Fraction(1, 4))
    assert Counter(kept) == {0: 16, V[1]: 2}
    second = list(basis(sorted(u | set(kept))))
    assert set(span(second)) == set(V)

    supplied = defaultdict(set)
    for a, col, g in zip(labels, raw, gauges):
        supplied[a].add(col ^ g)
    assert all(len(fs) == 2 for fs in supplied.values())
    w_mask, q_mask = bits(w), bits(second)
    unresolved = sum(len({f & w_mask for f in fs}) == 1 for fs in supplied.values())
    assert unresolved == 64
    # Even the first panels separate each supplied list on this fixture.
    assert all(len({f & panel for f in fs}) == 2 for fs in supplied.values())
    for a, col, g in zip(labels, raw, gauges):
        pattern = (col ^ g) & q_mask
        found, = [f for f in supplied[a] if f & q_mask == pattern]
        assert found ^ g == col
    print("W", len(w), "unresolved pairs", unresolved, "periods", len(p0), len(periods),
          "groups", len(groups), "kept", Counter(kept), "basis", second,
          "ordered pairs", pairs1, pairs2, "first cells", D + (D - 1) * mask.bit_count(),
          "extra cells", (D - 1) * (q_mask & ~mask).bit_count())


if __name__ == "__main__":
    check()
