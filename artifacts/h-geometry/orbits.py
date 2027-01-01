"""Run python3 -B artifacts/h-geometry/orbits.py for a finite replay.

Use the true cut c=4, all 32 initial words per column, two rank maps
specific to this fixture, and explicit spaces. Supply the unordered dense
lists for free after row selection. This checks the scores and assignment,
not list recovery, hidden-cut guessing or asymptotic costs.
"""

from collections import Counter, defaultdict
from itertools import combinations
from random import Random

from chain import basis, dot, perp, span
from multicoset import label, sparse, walsh


D, C = 256, 16
POINTS, WORDS = range(D), range(2 * C)
UNITS = [1 << i for i in range(8)]
FULL = (1 << D) - 1
SHEAR = (3, 5, 6, 7)
V = span([p | (16 << i) for i, p in enumerate(SHEAR)])


def bits(rows):
    return sum(1 << y for y in rows)


WALSH = [bits(y for y in POINTS if dot(a, y)) for a in POINTS]


def fixture():
    # V[q] has hidden coordinates (0,q). For physical row y the hidden
    # prefix is y xor V[y >> 4]. Each suffix theta gives one slot.
    rng = Random(37)
    perm = [0] + rng.sample(range(1, D), D - 1)
    row_signs = rng.getrandbits(D)
    raw, expected = [], []
    for x in perm:
        a, theta = x & 15, x >> 4
        k = {0: 0, 8: 0, 1: 8, 9: 8}.get(theta, theta)
        delta = k ^ theta
        flips = {p for i, p in enumerate(SHEAR) if delta >> i & 1}
        flips.update(10 + i for i in range(4) if theta >> i & 1)

        def exponent(y):
            q = y >> 4
            p = y ^ V[q]
            return dot(a, p) ^ dot(theta, q) ^ (p in flips)

        column = bits(y for y in POINTS if exponent(y))
        raw.append(column ^ row_signs ^ (FULL * rng.randrange(2)))
        expected.append(a | ((k ^ label(a, SHEAR)) << 4))
    assert all((x ^ y).bit_count() == D // 2 for x, y in combinations(raw, 2))
    return raw, expected


def panels(offsets):
    # H^T sends the low four units to themselves and the last to
    # 0x30 or 0xa0. Check the projections for all derivative differences.
    maps = [span([1, 2, 4, 8, h]) for h in (0x30, 0xa0)]
    for delta in (1, 8, 9):
        assert any(len({(y ^ V[y >> 4], dot(delta, y >> 4)) for y in image}) == 32
                   for image in maps)
    # Repetitions and order in a fixed list do not affect pattern equality.
    return [bits({image[t ^ f] for image in maps for f in offsets}) for t in WORDS]


def select(labels, corrections, assigned, periods, offsets):
    # Count each occurrence of e in B, including in diagonal pairs.
    masks = panels(offsets)
    buckets = defaultdict(list)
    for x, z in assigned.items():
        for e, count in offsets.items():
            t = z ^ e
            buckets[t, corrections[x] & masks[t]].append((labels[x], count))

    generators = list(basis(sorted(periods)))
    index = {a: i for i, a in enumerate(span(generators))}
    hist = [0] * len(periods)
    for group in buckets.values():
        for a, m in group:
            for b, n in group:
                hist[index[a ^ b]] += m * n
    scores = walsh(hist)
    # One representative per character of P. Here the orbit contains 0.
    reps = {}
    for q in POINTS:
        reps.setdefault(label(q, generators), q)
    assert len(reps) == len(periods)
    for i, q in reps.items():
        direct = sum(sum(m * (1 - 2 * dot(a, q)) for a, m in group) ** 2
                     for group in buckets.values())
        assert scores[i] == direct
    scale = len(WORDS) * sum(offsets.values()) ** 2
    return {q for i, q in reps.items() if 16 * scores[i] >= scale}


def check():
    # B has 64 copies of each word plus one extra zero, bias 1/2049.
    offsets = {e: 64 + (e == 0) for e in WORDS}
    assert max(map(abs, walsh(offsets.values())[1:])) == 1
    menus = [[(x & 31) ^ i for i in WORDS] for x in POINTS]
    masks_by_word = panels(offsets)
    # Every menu covers all words. Deduplicate addresses before reading.
    rows = {0, *UNITS}
    rows.update(y for y in POINTS if any(mask >> y & 1 for mask in masks_by_word))
    masks = [FULL] + [bits(rows)] * (D - 1)
    raw, expected = fixture()
    first = [col & mask for col, mask in zip(raw, masks)]
    signs = [first[0] ^ (FULL * ((col ^ first[0]) & 1)) for col in first]
    labels = [sum(e for e in UNITS if (col ^ s) >> e & 1) for col, s in zip(first, signs)]
    assert labels == expected
    gauges = [s ^ WALSH[a] for s, a in zip(signs, labels)]
    corrections = [col ^ (g & mask) for col, g, mask in zip(first, gauges, masks)]

    counts = Counter(labels)
    assert Counter(counts[a] for a in POINTS) == {0: 32, 1: 192, 2: 32}
    support = sparse(counts[a] for a in POINTS)
    periods = perp(POINTS, support)
    u = perp(POINTS, periods)
    assert periods == {b for b in POINTS if all(counts[a] == counts[a ^ b] for a in POINTS)}
    assert perp(POINTS, V) < periods and u == set(V[:8])
    assert {a for a in POINTS if counts[a] > 1} == periods
    slots = counts[0] * len(periods) // C
    assert slots == 4 and 128 * slots ** 2 <= sum(offsets.values())
    assigned, load = {}, Counter()
    for x, a in enumerate(labels):
        if a in periods:
            z = next(z for z in menus[x] if load[z] < slots)
            assigned[x] = z
            load[z] += 1
    assert len(assigned) == C * slots and max(load.values()) == slots
    assert any(z != menus[x][0] for x, z in assigned.items())
    kept = select(labels, corrections, assigned, periods, offsets)
    second = list(basis(sorted(u | kept)))
    assert kept == {0, 135} and set(span(second)) == set(V)
    bad = select(labels, corrections, assigned, periods, {0: 1})
    assert len(bad - set(V)) == 30  # Without averaging, every false direction passes.

    # Supply full correction lists only now. Compare every reconstructed
    # column with the signed table, including cells never probed.
    supplied = defaultdict(set)
    for a, col, g in zip(labels, raw, gauges):
        supplied[a].add(col ^ g)
    copies = Counter(col ^ g for col, g in zip(raw, gauges))
    assert len(copies) == 16 and set(copies.values()) == {C}
    assert all(len(supplied[a]) == counts[a] for a in counts)
    assert all(len({f & bits(u) for f in supplied[a]}) == 1 for a in periods)
    for a, col, g in zip(labels, raw, gauges):
        pattern = (col ^ g) & bits(second)
        found, = [f for f in supplied[a] if f & bits(second) == pattern]
        assert found ^ g == col
    first_count = sum(m.bit_count() for m in masks)
    extra = sum((bits(second) & ~m).bit_count() for m in masks)
    assert (first_count, extra) == (13516, 1020) and first_count + extra < D ** 2
    print("periods", len(periods), "slots", slots, "kept", sorted(kept),
          "basis", second, "first cells", first_count, "extra cells", extra,
          "false directions with B={0}", len(bad - set(V)))


if __name__ == "__main__":
    check()
