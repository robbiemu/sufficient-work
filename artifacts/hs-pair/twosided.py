"""Finite checks of the two-witness argument. Exact halving and direct
comparison over an entire prefix stand in for the two explicit graphs.
Run with python3 -B and assertions enabled.
"""
from collections import Counter
from random import Random

rng = Random(160173)
stats = Counter()


def ceil_power(x):
    return 1 << (x - 1).bit_length()


def check(n, r, trial):
    N = [n * x for x in r]
    H = [[(-1) ** ((i & j).bit_count() + int(trial % 2 and n >= 16 and
                                              i < 4 and j % 4 == 0))
          for j in range(n)] for i in range(n)]
    assert all(sum(a * b for a, b in zip(x, y)) == n * (i == j)
               for i, x in enumerate(H) for j, y in enumerate(H))
    types = [list(range(n)) * x for x in r]
    if trial:
        for labels in types:
            rng.shuffle(labels)
    signs = [[rng.choice([-1, 1]) for _ in range(size)] for size in N]

    def raw(i, j):
        return signs[0][i] * H[types[0][i]][types[1][j]] * signs[1][j]

    left = [raw(i, 0) for i in range(N[0])]
    right = [raw(0, j) * raw(0, 0) for j in range(N[1])]

    def entry(a, i, j):
        if a:
            i, j = j, i
        return left[i] * raw(i, j) * right[j]

    def check_bins(a, groups):
        assert sorted(i for g in groups for i in g) == list(range(N[a]))
        assert all(set(Counter(types[a][i] for i in g).values()) == {r[a]}
                   for g in groups)

    def divide(a, witnesses):
        m = len(witnesses)
        assert len({types[1 - a][j] for j in witnesses}) == m

        def split(g):
            k = len(g) // r[a]
            if k == 1:
                return [g]
            s = min(m, ceil_power((4 * n + k - 1) // k))
            slots = witnesses[:s] + [None] * (ceil_power(s) - s)
            costs = {j: len(g) if j is None else
                     abs(sum(entry(a, i, j) for i in g)) for j in slots}
            while len(slots) > 1:
                h = len(slots) // 2
                slots = min([slots[:h], slots[h:]],
                            key=lambda p: sum(costs[j] for j in p))
            j = slots[0]
            if 128 * costs[j] > 127 * len(g):
                assert s == m and 32 * sum(costs[j] for j in witnesses) > 31 * m * len(g)
                return [g]
            return [child for sign in (-1, 1)
                    for child in split([i for i in g if entry(a, i, j) == sign])]

        groups = split(list(range(N[a])))
        check_bins(a, groups)
        assert all(8 * len(g) * m <= 9 * N[a] for g in groups)
        return groups

    a, witnesses = 0, [0]
    while True:
        ell = len(witnesses)
        rows = divide(a, witnesses)
        pivots = [g[0] for g in rows]
        q = len(pivots)
        assert 9 * q >= 8 * ell
        if q == n:
            cols = divide(1 - a, pivots)
            break
        if 8 * q >= 9 * ell:
            stats["row gains"] += 1
            a, witnesses = 1 - a, pivots
            continue
        cols = divide(1 - a, pivots)
        if len(cols) == n:
            rows = divide(a, [g[0] for g in cols])
            break
        if 8 * len(cols) >= 9 * ell:
            stats["column gains"] += 1
            witnesses = [g[0] for g in cols]
            continue
        g = next(u for u in cols if len(u) > r[1 - a])
        majority = [1 if sum(entry(a, i, j) for j in g) >= 0 else -1
                    for i in pivots]
        kept = [j for j in g if 16 * sum(entry(a, i, j) != b
                for i, b in zip(pivots, majority)) <= q]
        assert 4 * len(kept) > 3 * len(g) and len(kept) >= 2 * r[1 - a]
        count = len(kept) // r[1 - a]
        v = min(N[a], ceil_power((8 * N[a] + count - 1) // count))
        x = kept[0]
        y = next(j for j in kept if any(entry(a, i, j) != entry(a, i, x)
                                        for i in range(v)))
        stats["proper prefix" if v < N[a] else "whole prefix"] += 1
        assert types[1 - a][x] != types[1 - a][y]
        assert 8 * sum(entry(a, i, x) != entry(a, i, y) for i in pivots) <= q
        refined = []
        for group in rows:
            sub = {}
            for i in group:
                key = entry(a, i, x), entry(a, i, y)
                sub.setdefault(key, []).append(i)
            refined.extend(sub.values())
        check_bins(a, refined)
        assert 8 * len(refined) >= 9 * ell
        a, witnesses = 1 - a, [g[0] for g in refined]

    assert len(rows) == len(cols) == n
    for g in rows:
        for h in cols:
            t = entry(a, g[0], h[0])
            assert all((raw(i, j) if not a else raw(j, i)) ==
                       (left[i] * t * right[j] if not a else left[j] * t * right[i])
                       for i in g for j in h)
    stats["trials"] += 1


assert __debug__
for n in (1, 2, 4, 8, 16, 32):
    for r in ((n, n), (n, 2 * n), (2 * n, n), (n, 1)):
        for trial in range(8):
            check(n, r, trial)
print(dict(sorted(stats.items())))
