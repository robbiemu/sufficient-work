"""Exact finite checks of the conditional Gram construction."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from joint_gram_check import walsh


def third_moments(diagonal):
    lines = range(1, 8)
    obs = {(1, 1), (2, 2), (3, 3), (1, 4), (4, 3)}
    if diagonal:
        obs = {(i, i) for i in range(1, 6)}
    cells = list(product(lines, repeat=2))
    free = set(cells) - obs
    # Columns permuted within the complement of the positive anchor.
    candidates = [
        p
        for p in permutations(lines)
        if all(walsh(i, p[j - 1]) == walsh(i, j) for i, j in obs)
    ]
    choices = candidates[:: max(1, len(candidates) // 13)][:13]
    assert len(choices) == 13
    h = len(choices)
    tables = [{(i, j): walsh(i, p[j - 1]) for i, j in cells} for p in choices]
    # Means scaled by h, second and third centered moments by h^2 and h^3.
    m = {x: sum(a[x] for a in tables) for x in cells}
    w = {
        (x, y): h * sum(a[x] * a[y] for a in tables) - m[x] * m[y]
        for x in cells
        for y in cells
    }
    for x in cells:
        for i in lines:
            assert sum(w[(i, j), x] for j in lines) == 0
            assert sum(w[(j, i), x] for j in lines) == 0

    def row(i, u, x):
        return -sum(m[i, j] * w[(u, j), x] + m[u, j] * w[(i, j), x] for j in lines)

    def col(j, v, x):
        return -sum(m[i, j] * w[(i, v), x] + m[i, v] * w[(i, j), x] for i in lines)

    vals = {}

    def put(x, y, z, a):
        f = tuple(sorted((x, y, z)))
        assert f not in vals
        assert not a or all(t in free for t in f)
        vals[f] = a

    def get(x, y, z):
        return vals.get(tuple(sorted((x, y, z))), 0)

    for x in cells:
        for y in cells:
            put(x, x, y, -2 * m[x] * w[x, y])

    for i, u in combinations(lines, 2):
        for z, v in free:
            if z in (i, u):
                continue
            js = [j for j in lines if j != v and (i, j) in free and (u, j) in free]
            for j in js:
                put((i, j), (u, j), (z, v), F(row(i, u, (z, v)), len(js)))
    for j, v in combinations(lines, 2):
        for u, z in free:
            if z in (j, v):
                continue
            ii = [i for i in lines if i != u and (i, j) in free and (i, v) in free]
            for i in ii:
                put((i, j), (i, v), (u, z), F(col(j, v, (u, z)), len(ii)))

    nonzero = 0
    for u, v in cells:
        r = {
            i: row(i, u, (i, v)) - get((i, v), (u, v), (i, v))
            for i in lines
            if i != u and (i, v) in free
        }
        b = {
            j: col(j, v, (u, j)) - get((u, j), (u, v), (u, j))
            for j in lines
            if j != v and (u, j) in free
        }
        assert sum(r.values()) == sum(b.values())
        nonzero += any(r.values()) or any(b.values())
        # Exact transport using a free row and column in each small rectangle.
        ii = next(i for i in r if all((i, j) in free for j in b))
        jj = next(j for j in b if all((i, j) in free for i in r))
        for i in r:
            for j in b:
                t = (r[i] if j == jj else 0) + (b[j] if i == ii else 0)
                if i == ii and j == jj:
                    t -= sum(b.values())
                if t:
                    put((i, j), (u, j), (i, v), t)

    checks = disagree = 0
    for i, j, x in product(lines, lines, cells):
        assert sum(get((i, k), (j, k), x) for k in lines) == row(i, j, x)
        assert sum(get((k, i), (k, j), x) for k in lines) == col(i, j, x)
        checks += 2
    for (x, y, z), t in vals.items():
        if len({x, y, z}) == 3:
            original = sum(
                (h * a[x] - m[x]) * (h * a[y] - m[y]) * (h * a[z] - m[z])
                for a in tables
            )
            disagree += original != h * t
    assert disagree and nonzero
    # A transportation solution need not itself be a probability law.
    forced = {x for x in free if abs(m[x]) == h}
    if diagonal:
        assert not forced and nonzero == 49 and disagree == 6779
        # All free signs vary but even one three-cell law can still fail.
        x, y, z = (1, 2), (1, 3), (1, 4)
        assert (m[x], m[y], m[z]) == (3, -1, 3)
        assert all((a[x], a[y], a[z]) != (-1, -1, -1) for a in tables)
        previous = F(
            sum(
                (h * a[x] - m[x]) * (h * a[y] - m[y]) * (h * a[z] - m[z])
                for a in tables
            ),
            h,
        )
        assert previous == -512 and get(x, y, z) == 0
        # The all-negative probability changes by minus the cubic shift / 8.
        assert (previous - get(x, y, z)) / (8 * h**3) == F(-64, 2197)
    else:
        assert forced == {(i, 3) for i in (1, 2, 5, 6, 7)}
        assert (
            sum(1 for triple, t in vals.items() if t and forced.intersection(triple))
            == 281
        )
        assert get((1, 3), (2, 3), (3, 4)) == -490
    print(
        "corner balances",
        len(cells),
        "nonzero",
        nonzero,
        "conditioned Gram checks",
        checks,
        "changed triple moments",
        disagree,
    )


def slots():
    labels = range(6)
    count = Counter()
    group_pairs = Counter()
    for p in permutations(labels):
        g1 = tuple(sorted(p[:3]))
        g2 = tuple(sorted(p[3:]))
        count.update([g1, g2])
        group_pairs[tuple(sorted((g1, g2)))] += 1
    assert len(count) == 20 and set(count.values()) == {72}
    assert len(group_pairs) == 10 and set(group_pairs.values()) == {72}
    means = [F(1, 4), F(-1, 3), F(1, 5), F(-1, 6), F(1, 7), F(0)]
    base = {u: F(1 + sum(u), 10000) for u in combinations(labels, 3)}

    def law(indices):
        probs = {}
        for values in product((-1, 1), repeat=len(indices)):
            y = dict(zip(indices, values))
            phi = {i: (y[i] - means[i]) / (1 - means[i] ** 2) for i in indices}
            total = 0
            for groups in group_pairs:
                mult = 1
                for u in groups:
                    if all(i in phi for i in u):
                        a, b, c = u
                        mult *= 1 + 20 * base[u] * phi[a] * phi[b] * phi[c]
                total += mult
            total /= 10
            for i in indices:
                total *= (1 + means[i] * y[i]) / 2
            assert total > 0
            probs[values] = total
        assert sum(probs.values()) == 1
        return probs

    joint = law(labels)
    for omit in labels:
        marginal = law([i for i in labels if i != omit])
        for x, prob in marginal.items():
            assert sum(joint[x[:omit] + (b,) + x[omit:]] for b in (-1, 1)) == prob
    checked = 0
    for length in (1, 2, 3):
        for u in combinations(labels, length):
            total = 0
            for x, p in joint.items():
                term = p
                for i in u:
                    term *= x[i] - means[i]
                total += term
            assert total == (2 * base[u] if length == 3 else 0)
            checked += 1
    print(
        "slot assignments",
        sum(group_pairs.values()),
        "marginal events",
        6 * 32,
        "moment checks",
        checked,
    )


if __name__ == "__main__":
    third_moments(False)
    third_moments(True)
    slots()
