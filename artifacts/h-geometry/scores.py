"""Run python3 -B artifacts/h-geometry/scores.py for a finite replay.

Use the width-256 fixture of twins.py. Bit w in a column is the sign
exponent at row w. The short panels and offsets are finite substitutes.
The assignment check is given the unordered correction lists for free.
"""

from collections import defaultdict
from random import Random

from twins import U, V, columns, dot


D = 256
POINTS = range(D)
FULL = (1 << D) - 1
UNITS = [1 << i for i in range(8)]
EXTRAS = (18, 20, 22, 34, 36, 38, 50, 52)
TARGETS = (12, 5, 44, 37, 76, 69, 108, 101)


def bits(rows):
    return sum(1 << w for w in rows)


WALSH = [bits(w for w in POINTS if dot(a, w)) for a in POINTS]


def scattered(labels, base):
    lines = {0, *UNITS}
    old = {(x, V ^ t) for x, t in zip(TARGETS, EXTRAS)}
    old |= {(x + 128, w ^ U) for x, w in old}

    def counts(cells):
        hits = [(x, w) for x, w in cells if (base[x] ^ WALSH[labels[x]]) >> w & 1]
        pairs = {x % 128 for x, w in cells if (base[x] ^ base[x ^ 128]) >> w & 1}
        return len(hits), len({x for x, w in hits}), len(pairs), [x for x in TARGETS if x in pairs]

    for h in (U, V):
        panel = {(x, x ^ e) for x in POINTS for e in (0, h)}
        fresh = {(x, w) for x, w in panel - old if x not in lines and w not in lines}
        assert len(panel) == 512 and len(fresh) == 485
        if h == U:
            seen = [12, 44, 37, 76, 108]
            assert counts(panel) == (192, 160, 66, seen)
            assert counts(fresh) == (189, 157, 66, seen)
        else:
            assert counts(panel) == (196, 162, 128, list(TARGETS))
            assert counts(fresh) == (192, 158, 127, list(TARGETS))
        print("shift", h, "(hits, columns, pairs, targets)", counts(panel), "fresh", counts(fresh))


def first_batch():
    # Six free bits, two bilinear bits. Check the actual character bias.
    offsets = []
    for a in range(8):
        for b in range(8):
            tb = (b << 1) ^ (11 if b & 4 else 0)
            offsets.append((b << 5) | (a << 2) | (dot(a, tb) << 1) | (1 ^ dot(a, b)))
    assert len(set(offsets)) == 64 and 0 not in offsets
    assert max(abs(sum(1 - 2 * dot(e, w) for e in offsets)) for w in range(1, D)) == 8
    rng = Random(37)
    panels = [bits(rng.sample(POINTS, 2)) for _ in POINTS]
    masks = [bits([0] + UNITS) | panel for panel in panels]
    masks[0] = FULL
    for x in POINTS:
        for e in offsets:
            masks[x] |= panels[x ^ e]
    assert sum(m.bit_count() for m in masks) == 28179 < D * D
    return offsets, panels, masks


def select(offsets, panels, labels, corrections):
    # For each pivot, count all ordered pairs of matching neighbors,
    # including the diagonal and repeated labels.
    hist = [0] * D
    matches = []
    for x in POINTS:
        neighbors = [x ^ e for e in offsets]
        ys = [y for y in neighbors if not (corrections[x] ^ corrections[y]) & panels[y]]
        matches.append((len(ys), bits(ys)))
        for y in ys:
            for z in ys:
                hist[labels[y] ^ labels[z]] += 1
    for e in UNITS:
        for i in POINTS:
            if not i & e:
                j = i ^ e
                hist[i], hist[j] = hist[i] + hist[j], hist[i] - hist[j]
    for w in POINTS:
        negative = bits(y for y in POINTS if dot(labels[y], w))
        direct = sum((size - 2 * (mask & negative).bit_count()) ** 2 for size, mask in matches)
        assert hist[w] == direct
    scale = D * len(offsets) ** 2
    return {w for w in POINTS if 64 * hist[w] >= scale}, hist


def replay(labels, base, perm, plan, rng):
    offsets, panels, masks = plan
    row_signs = rng.getrandbits(D)
    table = [base[i] ^ row_signs ^ (FULL * rng.randrange(2)) for i in perm]
    first = [col & m for col, m in zip(table, masks)]
    signs = [first[0] ^ (FULL * ((col ^ first[0]) & 1)) for col in first]
    dephased = [(col ^ s) & m for col, s, m in zip(first, signs, masks)]
    lam = [sum(e for e in UNITS if col >> e & 1) for col in dephased]
    corr = [(col ^ WALSH[a]) & m for col, a, m in zip(dephased, lam, masks)]
    rows, scores = select(offsets, panels, lam, corr)
    assert rows == {0, U, V, U ^ V}
    second = bits(rows)
    extra = sum((second & ~m).bit_count() for m in masks)

    # Supply lists in the gauge set by the actual anchor. Only now
    # consult the full fixture to simulate the parallel list decoder.
    anchor = perm[0]
    lists = defaultdict(set)
    for label, col in zip(labels, base):
        a = label ^ labels[anchor]
        lists[a].add(col ^ base[anchor] ^ WALSH[a])
    assert len(lists) == 128 and all(len(group) == 2 for group in lists.values())
    for x, a in enumerate(lam):
        pattern = (table[x] ^ signs[x] ^ WALSH[a]) & second
        found = [f for f in lists[a] if f & second == pattern]
        assert len(found) == 1 and found[0] ^ WALSH[a] ^ signs[x] == table[x]
    return extra, scores[V], max(scores[w] for w in POINTS if w not in rows)


def short_panel_failure(labels, base, plan):
    # Starting at the identity, two passes over pairs 1..127, keeping
    # a swap exactly when it lowers the score at 56, gave this control.
    swaps = 0x2A4826A3C5D51815D3128C25252718CC
    assert swaps.bit_count() == 52 and not swaps & 1
    offsets, panels, masks = plan
    shuffled = [base[x ^ (128 * (swaps >> (x % 128) & 1))] for x in POINTS]
    observations = [(col ^ WALSH[a]) & m for col, a, m in zip(shuffled, labels, masks)]
    rows, hist = select(offsets, panels, labels, observations)
    assert hist[V] == hist[U ^ V] == 15397 < D * len(offsets) ** 2 // 64
    assert rows == {0, U}
    assert all(not (shuffled[x] ^ shuffled[x + 128]) & bits(rows) for x in range(128))
    print("52 swaps: kept", sorted(rows), "numerator at 56", hist[V])


def check():
    labels, base = columns(D, EXTRAS)
    labels *= 2
    scattered(labels, base)
    plan = first_batch()
    short_panel_failure(labels, base, plan)
    rng = Random(41)
    results = []
    for pattern in POINTS:
        perm = list(POINTS)
        for i, x in enumerate(TARGETS):
            if pattern >> i & 1:
                perm[x], perm[x + 128] = perm[x + 128], perm[x]
        results.append(replay(labels, base, perm, plan, rng))
    # Exercise both values of kappa at every possible original anchor label.
    for anchor in POINTS:
        perm = rng.sample(POINTS, D)
        i = perm.index(anchor)
        perm[0], perm[i] = perm[i], perm[0]
        results.append(replay(labels, base, perm, plan, rng))
    extra, signal, other = zip(*results)
    first = sum(m.bit_count() for m in plan[2])
    assert set(extra) == {637} and first + max(extra) < D * D
    print("signed tables", len(results), "first cells", first, "extra cells", max(extra),
          "min at 56", min(signal), "max outside", max(other), "scale", D * len(plan[0]) ** 2)


if __name__ == "__main__":
    check()
