"""Independent exact checks for shape-rate.md. Run from the repository root."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import lcm, prod


def bits(split):
    return sum((n - 1).bit_length() for n in split)


def splits(capacity):
    for r in range(1, capacity + 1):
        for h in range(1, capacity // r + 1):
            for q in range(1, capacity // (r * h) + 1):
                yield r, h, q


def small_graphs(square_m, square_n, b0):
    # Lower capacities are nested. Enumerate all used U,W graphs at the last one.
    count = 0
    for split in splits(2 ** (b0 - 1)):
        r, h, q = split
        if 1 in split:
            continue
        for mask in range(1, 1 << (r * q)):
            count += 1
            edges = [divmod(j, q) for j in range(r * q) if mask & (1 << j)]
            rows, words = {edges[0][0]}, {edges[0][1]}
            for _ in range(r + q):
                for i, w in edges:
                    if i in rows or w in words:
                        rows.add(i)
                        words.add(w)
            if all(i in rows for i, w in edges):
                continue
            if square_m and r == 2:
                assert all(len({i for i, j in edges if j == w}) <= 1 for w in range(q))
                new = (1, r * h, q)
            else:
                assert square_n and q == 2
                assert all(len({w for j, w in edges if j == i}) <= 1 for i in range(r))
                new = (r, q * h, 1)
            assert prod(new) == prod(split) and bits(new) <= bits(split)
    return count


def allocations(square_m, square_n):
    b0 = 3 + square_m + square_n
    graphs = small_graphs(square_m, square_n, b0)
    d = 3 if square_n else 1
    for b in range(b0, 9):
        p = (1 << b) // (2 * (d + 1))
        possible = []
        for r, h, q in splits(1 << b):
            if r * h < 2 * p or r * q < d * (p - 1) + 1 or h * q < 2 * (d + 1):
                continue
            if not square_m and (r < p or (r == p and q < d)):
                continue
            if not square_n and r * (q - 1) < p - 1:
                continue
            possible.append((r, h, q))
        assert possible == [(p, 2, d + 1)]
        assert bits(possible[0]) == b and bits((p, 3, d + 1)) == b + 1
        if square_n and not square_m:
            assert bits((p + 1, 2, 5)) == b + 2
            assert 2 ** b < 10 * (p + 1) <= 2 ** (b + 1)
    print(f'm=k {square_m} n=k {square_n} b0 {b0} nonsingleton graphs {graphs} splits through 8 OK')


def bijections(first, private, links):
    # Both grids have two v columns. Try every balanced column coloring of both.
    # Relabel the two sets of rows independently by the order in column zero.
    def colorings(labels):
        for left in combinations(labels, len(labels) // 2):
            yield tuple(left), tuple(x for x in labels if x not in left)

    for (f0, f1), (t0, t1) in product(colorings(first), colorings(private)):
        if any((f in f0) != (t in t0) for f, t, _ in links):
            continue
        for fx, tx in product(permutations(f1), permutations(t1)):
            u = {f: row for side in (f0, fx) for row, f in enumerate(side)}
            w = {t: row for side in (t0, tx) for row, t in enumerate(side)}
            yield [(u[f], int(f in f1), w[t], s) for f, t, s in links]


def assignments(p, d, tall):
    # Keys are first target (group,j), private type (j,mode), second target
    # (group,mode). Zero in group or mode denotes low.
    first = list(product(range(p), range(2)))
    private = list(product(range(2), range(d + 1)))
    links = [((i, j), (j, l), (i, l)) for i, j in first
             for l in (range(1, d + 1) if i else (0,))]
    assert len(links) == 2 + 2 * d * (p - 1)
    counts = [0] * 4
    mixed = 0
    for table in bijections(first, private, links):
        counts[0] += 1
        cells = {}
        if any(cells.setdefault((u, w), s) != s for u, v, w, s in table):
            continue
        counts[1] += 1
        groups = {}
        modes = {}
        if tall and any(groups.setdefault(u, i) != i for u, v, w, (i, l) in table):
            continue
        if d == 1 and any(modes.setdefault(w, l) != l for u, v, w, (i, l) in table):
            continue
        counts[2] += 1
        low = {(u, v) for u, v, w, (i, l) in table if i == 0}
        high = {(v, w) for u, v, w, (i, l) in table if i}
        mixed += len({u for u, v in low}) == 2
        if any((row, a) in low and (a, w) in high
               for row, v, w, (i, l) in table if i for a in range(2)):
            continue
        counts[3] += 1
        assert len(low) == 2 and len({u for u, v in low}) == 1
        for i in range(1, p):
            assert len({u for u, v, w, (g, l) in table if g == i}) == 1
    assert counts[3] > 0
    if not tall and d == 3 and p == 4:
        assert counts == [2304, 28, 28, 16] and mixed == 12
    print(f'assignments p {p} d {d} m>k {tall} counts', *counts)


def transpose(a):
    return tuple(zip(*a, strict=True))


def column(*xs):
    return tuple((x,) for x in xs)


def axis(n, i):
    return column(*(int(i == j) for j in range(n)))


def join(*blocks):
    return tuple(sum(rows, ()) for rows in zip(*blocks, strict=True))


def scale(t, a):
    return tuple(tuple(t * x for x in row) for row in a)


def add(a, b):
    return tuple(tuple(x + y for x, y in zip(u, v, strict=True)) for u, v in zip(a, b, strict=True))


def mul(a, b):
    bt = transpose(b)
    return tuple(tuple(sum(x * y for x, y in zip(u, v, strict=True)) for v in bt) for u in a)


def sq(a):
    return sum(x * x for row in a for x in row)


def rank(a):
    # Clear denominators once, then do integer row operations only.
    d = lcm(*(x.denominator for row in a for x in row))
    rows = [[int(x * d) for x in row] for row in a]
    r = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(r, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        for i in range(r + 1, len(rows)):
            z = rows[i][j]
            if z:
                rows[i] = [rows[r][j] * x - z * y for x, y in zip(rows[i], rows[r], strict=True)]
        r += 1
    return r


def fixture(m, k, n, p):
    modes = (1, 3, 5) if n == k else (1,)
    g = column(*([1] * m))
    c = add(axis(m, 1 + (m > k)), scale(-1, axis(m, 0)))
    y = column(1, 2, *([1] * (m - 2)))
    ext = [axis(m, j + (m > k)) for j in range(2, k)]
    e = [axis(k, j) for j in range(k)]
    ident = join(*e)
    r = join(*e, *([e[0]] * (n - k)))
    f = [add(e[0], e[1]), add(scale(2, e[0]), scale(3, e[1]))]
    t = ((4, 3) + (0,) * (k - 2) + (1,) * (n - k),)
    w = ((Q(-3, 5), Q(4, 5)) + (0,) * (n - 2),)
    tail = r[2:]
    z = [add(g, u) for u in ext]
    xlow = join(g, add(scale(2, g), c), *z)
    high = {}
    for i in range(1, p):
        x = add(g, scale(Q(i, 4 * p) + (m > k), axis(m, 1 + (m > k))))
        high[i] = join(x, y, *(add(x, u) for u in ext))

    # A common denominator and a checked Frobenius upper bound suffice for
    # every nominal matrix. No numerical singular-value decisions are needed.
    den, bound = 4 * p, 100 * (m + n + 1)
    mu = Q(1, den ** (k + 1) * bound ** k)
    delta = mu / (100 * k + 1)
    total = 0

    def certify(a, expected):
        nonlocal total
        assert all((den * x).denominator == 1 for row in a for x in row)
        assert sq(a) <= bound ** 2 and rank(a) == expected <= k + 1
        total += 1

    lows = [g, scale(2, g)]
    s0 = mul(xlow, t + scale(0, w) + tail)
    lo_w = add(t, scale(-2 * delta, w)) + scale(delta, w) + tail
    sd = mul(xlow, lo_w)
    assert sd == add(s0, scale(delta, mul(c, w))) and rank(sd) == k
    assert sq(c) == 2 and sq(w) == 1
    assert sq(mul(transpose(c), join(s0, g))) == sq(mul(s0, transpose(w))) == 0
    certify(s0, k - 1)
    certify(join(s0, lows[0]) + join(s0, lows[1]), k)
    assert rank(join(sd, lows[0]) + join(sd, lows[1])) == k + 1
    assert all(rank(x) == k for x in [xlow, *high.values()])
    ss = {(i, l): scale(l, mul(x, r)) for i, x in high.items() for l in modes}
    ff = {(i, j): mul(x, f[j]) for i, x in high.items() for j in range(2)}
    pairs = {(i, j, l): join(ss[i, l], ff[i, j]) for i, j in ff for l in modes}
    assert len(set(ff.values()) | set(lows)) == 2 * p
    assert len(set(ss.values()) | {s0}) == len(modes) * (p - 1) + 1
    for i in high:
        certify(join(ff[i, 0], ff[i, 1]), 2)
    for s in ss.values():
        certify(s, k)
        if n > k:
            certify(s + s0, k + 1)
        for low in lows:
            if m > k:
                certify(join(s, low), k + 1)
            for pair in pairs.values():
                certify(join(s, low) + pair, k + 1)
    for low, pair in product(lows, pairs.values()):
        certify(join(s0, low) + pair, k + 1)
    for a, b in combinations(pairs, 2):
        if a[1:] != b[1:]:
            certify(pairs[a] + pairs[b], k + 1)
    if m > k:
        for a, b in combinations(ss, 2):
            if a[0] != b[0]:
                certify(join(ss[a], ss[b]), k + 1)

    ones = ((1,) * k,) * k
    eplus = add(ident, scale(Q(1, 10 * k), ones))
    eminus = add(ident, scale(Q(-1, 11 * k), ones))
    assert mul(eplus, eminus) == ident
    change = join(*f, *e[2:])
    back = join(add(scale(3, e[0]), scale(-1, e[1])), add(scale(-2, e[0]), e[1]), *e[2:])
    assert mul(change, back) == ident
    local = ({}, {}, {})
    draws = [(xlow, scale(j + 1, e[0]), lo_w, lows[j], sd, 0, j, 0) for j in range(2)]
    draws += [(high[i], f[j], scale(l, r), ff[i, j], ss[i, l], i, j, l) for i, j, l in pairs]
    for x, v, w0, first, second, i, j, l in draws:
        xx, vv, ww = mul(x, eminus), mul(eplus, v), mul(eplus, w0)
        for lookup, data, output in zip(local, (xx, vv, ww), (i, j, l), strict=True):
            assert min(min(row) for row in data) > 0
            assert lookup.setdefault(data, output) == output
        assert mul(xx, vv) == first and mul(xx, ww) == second
        if i:
            assert mul(high[i], f[j]) == first and mul(high[i], scale(l, r)) == second
            assert mul(mul(high[i], change), e[j]) == first
            assert mul(mul(high[i], change), scale(l, mul(back, r))) == second
        else:
            assert mul(xlow, scale(j + 1, e[0])) == first and mul(xlow, lo_w) == second
    assert [len(x) for x in local] == [p, 4, len(modes) + 1]

    for eps in (delta / 4, delta / 8, Q(0)):
        u = join(g, scale(eps, c), *z)
        w0 = t + scale(delta / eps if eps else 0, w) + tail
        lsum = sum(sq(add(mul(u, v), scale(-1, low))) for v, low in zip(f, lows, strict=True))
        esum = 2 * sq(add(mul(u, w0), scale(-1, sd)))
        assert lsum == 20 * eps ** 2 and esum == (0 if eps else 4 * delta ** 2)
    print(f'm {m} k {k} n {n} p {p} draws {len(draws)} rank checks {total} delta {delta} OK')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    for square_m, square_n in product((False, True), repeat=2):
        allocations(square_m, square_n)
    for p, d, tall in product((2, 4), (1, 3), (False, True)):
        if p == 4 or tall:
            assignments(p, d, tall)
    for k, tall, wide in product((2, 4), (False, True), (False, True)):
        fixture(k + (k // 2) * tall, k, k + (k // 2) * wide, 2 if tall and k == 2 else 4)
