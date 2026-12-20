"""Finite checks for the incoming-entry and shifted-restriction arguments."""

from itertools import combinations, product


def chi(a, x):
    return 1 - 2 * ((a & x).bit_count() & 1)


def transform(signs):
    return [sum(chi(a, u) * s for u, s in enumerate(signs)) for a in range(len(signs))]


def span(labels):
    space = {0}
    for v in labels:
        space.update([u ^ v for u in space])
    return space


def recover(f, r):
    """Use all coordinate projections as a finite substitute for the rank disperser."""
    k = len(f).bit_length() - 1
    panels = []
    for coords in combinations(range(k), r):
        lift = [
            sum((u >> j & 1) << i for j, i in enumerate(coords)) for u in range(1 << r)
        ]
        panel = [
            transform([f[y ^ t] for y in lift])
            for t in [0] + [1 << i for i in range(k)]
        ]
        panels.append(panel)
    best = max(panels, key=lambda p: sum(v != 0 for v in p[0]))
    answer = {}
    for a, c in enumerate(best[0]):
        if c:
            assert all(abs(t[a]) == abs(c) for t in best[1:])
            v = sum((t[a] == -c) << i for i, t in enumerate(best[1:]))
            assert v not in answer
            answer[v] = c
    assert all(
        sum(c * chi(v, y) for v, c in answer.items()) == s * (1 << r)
        for y, s in enumerate(f)
    )
    return answer


def check(rows):
    d = len(rows)
    labels = range(d)
    assert all(sum(a * b for a, b in zip(x, z)) == 0 for x, z in combinations(rows, 2))
    f = [[s * chi(x, y) for y, s in enumerate(row)] for x, row in enumerate(rows)]
    agree = [y for y in labels if all(g[y] == 1 for g in f)]
    if not agree:
        return False
    u = [transform(row) for row in rows]  # d U
    flats = [{x ^ v for v in span(x ^ z for z in labels if u[x][z])} for x in labels]
    m = list(map(len, flats))
    b = [m[x] * g.count(-1) // d for x, g in enumerate(f)]
    for x in labels:
        if not b[x]:
            continue
        donors = [z for z in labels if z != x and u[z][x] and u[x][z] + u[z][x]]
        assert donors
        for z in donors:
            h = len(flats[x] & flats[z])
            assert m[x] <= b[x] * m[z]
            assert m[x] <= 2 * h * b[x] ** 2 * b[z]
    r = (max(m)).bit_length() - 1
    for x in labels:
        c = recover(f[x], r)
        for y in labels:
            assert sum(a * chi(x ^ v, y) for v, a in c.items()) == rows[x][y] * (1 << r)
    return True


if __name__ == "__main__":
    rows = list(product((-1, 1), repeat=4))

    def enumerate_four(prefix):
        if len(prefix) == 4:
            yield prefix
            return
        for a in rows:
            if all(sum(s * t for s, t in zip(a, b)) == 0 for b in prefix):
                yield from enumerate_four(prefix + [a])

    results = [check(rows) for rows in enumerate_four([])]
    assert len(results) == 768
    print("order 4, agreeing column", sum(results), "of", len(results))
    patterns = [{3, 5}, {2, 6}, {3, 6}, {2, 5}]
    for d in (8, 16):
        rows = [
            [
                chi(x, y) * (-1 if x >= d - 8 and y % 8 in patterns[x % 4] else 1)
                for y in range(d)
            ]
            for x in range(d)
        ]
        assert check(rows)
        print("reconstructed order", d)
    count = 0
    for k in range(4):
        for f in product((-1, 1), repeat=1 << k):
            r0 = len(span(v for v, c in enumerate(transform(f)) if c)).bit_length() - 1
            for r in range(r0, k + 1):
                recover(f, r)
                count += 1
    print("sign functions through three bits, all admissible ranks", count)
