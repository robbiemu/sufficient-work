"""Exact checks of the two-term decoder and a staged example, stdlib only."""

from itertools import combinations, product


def w(x, y):
    return 1 - 2 * (bin(x & y).count("1") % 2)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def hull(indices):
    origin = min(indices)
    span = {origin}
    for v in indices:
        span |= {x ^ v ^ origin for x in span}
    return span


def decode(row, flat, anchor, value, samples):
    known = {anchor: value}
    while True:
        count = len(known)
        for j, coefficients in samples.items():
            if j == row:
                continue
            terms = [t for t in flat if coefficients[t]]
            if len(terms) != 2:
                continue
            a, b = terms
            if b in known:
                a, b = b, a
            if a in known:
                q, r = divmod(-known[a] * coefficients[a], coefficients[b])
                assert not r
                if b in known:
                    assert known[b] == q
                known[b] = q
        if count == len(known):
            return known


def verify(u, scale):
    """Check U times scale in integer arithmetic."""
    d = len(u)
    labels = range(d)
    supports = [{j for j in labels if u[i][j]} for i in labels]
    flats = [hull(s) for s in supports]
    if any(len(flats[i] & supports[z]) > 2 for i in labels for z in labels if i != z):
        return False
    tab = [[w(i, j) for i in labels] for j in labels]
    assert all(abs(dot(r, t)) == scale for r in u for t in tab)
    assert all(dot(u[x], u[y]) == (x == y) * scale**2 for x in labels for y in labels)
    for x, s in enumerate(supports):
        for j in s:
            assert sorted(map(abs, u[x])) == sorted(abs(r[j]) for r in u)
        seen = set()
        for j, k in combinations(s, 2):
            partners = [z for z in labels if z != x and u[z][j] and u[z][k]]
            assert len(partners) == 1
            z = partners[0]
            assert z not in seen
            seen.add(z)
            assert abs(u[x][j]) == abs(u[z][k])
            assert abs(u[x][k]) == abs(u[z][j])
        actual = decode(x, flats[x], min(s), u[x][min(s)], dict(enumerate(u)))
        assert actual == {z: u[x][z] for z in s}
    return True


def four():
    rows = list(product((-1, 1), repeat=4))

    def extend(prefix):
        if len(prefix) == 4:
            yield prefix
            return
        for r in rows:
            if all(not dot(r, b) for b in prefix):
                yield from extend(prefix + [r])

    eligible = 0
    for b in extend([]):
        u = [[sum(r[y] * w(z, y) for y in range(4)) for z in range(4)] for r in b]
        eligible += verify(u, 4)
    return eligible


def wedge(x, y):
    return sum(
        ((((x >> i) & (y >> j)) ^ ((y >> i) & (x >> j))) & 1) << t
        for t, (i, j) in enumerate(combinations(range(3), 2))
    )


def sample_table():
    # Build the order-64 example with exterior products, storing 4U as integers.
    phases = {}
    labels = (0, 1, 3, 6, 7, 4, 5, 2)
    for mask in range(128):
        a = b = c = 0
        for direction in range(1, 8):
            if mask >> (direction - 1) & 1:
                b ^= wedge(a, direction)
                a ^= direction
                c ^= labels[direction]
        assert phases.setdefault(a + 8 * b, c) == c
    u = [[0] * 64 for _ in range(64)]
    for x in range(64):
        u[x][x] = 3
        for i in range(1, 8):
            z = x ^ i ^ (wedge(x % 8, i) << 3)
            u[x][z] = -w(phases[x], i)
    return u


def staged():
    u = sample_table()
    assert verify(u, 4)
    labels = range(64)
    # At a=3/4 the classification in the proof uses the nondominant rule.
    # Also exercise the staged decoder directly. The unique positive
    # diagonal and the skew off-diagonal hypotheses hold in this example.
    assert all(u[x][z] == -u[z][x] for x in labels for z in labels if x != z)
    supports = [{j for j in labels if u[x][j]} for x in labels]
    assert all(len(s) == 8 and hull(s) == s for s in supports)
    first = {x: u[x] for x in labels if x not in {4, 5, 6, 7}}
    second = {x: u[x] for x in labels}
    tests = 0
    for x, s in enumerate(supports):
        planes = {tuple(sorted(hull({x, y, z}))) for y, z in combinations(s - {x}, 2)}
        assert len(planes) == 7
        for flat in [set(p) for p in planes] + [s]:
            assert decode(x, flat, x, 3, first) == {z: u[x][z] for z in flat}
            tests += 1
    known = [{x: 3} for x in labels]
    sizes = []
    for sampled in (first, second):
        # Encode selected rows relative to the known part by eight draws
        # scaled by 2 (an upper bound on the residual absolute sum).
        for x in sampled:
            word = [(z, u[x][z]) for z in supports[x] if z not in known[x]]
            assert len(word) <= 7 and all(abs(s) == 1 for z, s in word)
            word += [(0, 0)] * (8 - len(word))
            row = [known[x].get(z, 0) for z in labels]
            for j, s in word:
                row[j] += s
            assert row == u[x]
        for x in labels:
            h = hull({x} | {z for z in sampled if sampled[z][x]})
            known[x] = decode(x, h, x, 3, first)
            assert known[x] == {z: u[x][z] for z in h}
        sizes.append([len(k) for k in known])
    assert sizes[0] == [4] + [8] * 63
    assert sizes[1] == [8] * 64
    print("order 64, anchored flats", tests, "row zero positions 1 -> 4 -> 8")


if __name__ == "__main__":
    print("order 4 satisfying the hypothesis", four())
    staged()
