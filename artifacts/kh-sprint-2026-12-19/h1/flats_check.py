"""Elementary finite checks for flats.md. Standard library only."""

from collections import Counter
from itertools import product
from fractions import Fraction
from entropy_check import hadamards4, walsh


def sign(x):
    return 1 - 2 * (x.bit_count() & 1)


def fwht(f):
    a = list(f)
    h = 1
    while h < len(a):
        for j in range(len(a)):
            if j & h:
                continue
            a[j], a[j + h] = a[j] + a[j + h], a[j] - a[j + h]
        h *= 2
    return a


def span(vectors):
    h = {0}
    for v in vectors:
        h.update({x ^ v for x in h})
    return h


def check_extract(f, t, stats):
    assert any(t) and all(x <= y for x, y in zip(t, f))
    init = max(Fraction(sum(map(abs, fwht(f))), len(f)), 1)
    while not all(f):
        d = len(f)
        small = sum(f) * 2 <= d
        h = list(f) if small else [1 - x for x in f]
        a = fwht(h)
        m = a[0]
        assert sum(map(abs, a)) <= d * init
        active = [
            s
            for s in range(1, d)
            if abs(a[s]) * 16 * init >= m and (not small or abs(a[s]) * 16 <= 15 * m)
        ]

        def keep(s, good):
            b = (a[s] > 0) == good
            return [x for x in range(d) if (sign(s & x) > 0) == b]

        if active:
            shift = active[0]
            indices = keep(shift, False)
            drop = sum(t[x] for x in indices) * 64 >= sum(t)
            if not drop:
                indices = keep(shift, True)
                assert sum(t[x] for x in indices) * 64 > sum(t) * 63
                assert sum(f[x] for x in indices) * 32 <= sum(f) * 31
            stats["moderate_drop" if drop else "favored"] += 1
        else:
            assert small
            big = [s for s in range(d) if abs(a[s]) * 16 > 15 * m]
            assert set(big) == span(big) and len(big) > 1
            c = [x for x in range(d) if all(sign(s & x) * a[s] > 0 for s in big)]
            assert len(c) * len(big) == d and sum(f[x] for x in c) * 8 > 7 * len(c)
            if sum(t[x] for x in c) * 2 >= sum(t):
                indices = c
                drop = False
                stats["coset"] += 1
            else:
                indices = max(
                    (keep(s, False) for s in big if s),
                    key=lambda xs: sum(t[x] for x in xs),
                )
                drop = True
                assert sum(t[x] for x in indices) * 4 >= sum(t)
                stats["coset_drop"] += 1

        assert indices and sum(t[x] for x in indices) > 0
        anchor = indices[0]
        ordered = [anchor]
        for x in indices[1:]:
            if x not in ordered:
                ordered += [y ^ x ^ anchor for y in ordered]
        assert sorted(ordered) == indices
        f = [f[x] for x in ordered]
        t = [t[x] for x in ordered]
        if drop:
            after = sum(map(abs, fwht(f if small else [1 - x for x in f])))
            assert Fraction(after, len(f)) + 1 / (16 * init) <= Fraction(
                sum(map(abs, a)), d
            )


def affine_flats(n):
    hs = {frozenset([0])}
    for v in range(1, n):
        hs |= {h.union(x ^ v for x in h) for h in hs}
    for h in hs:
        for a in range(n):
            if all(a <= a ^ x for x in h):
                yield a, h, frozenset(a ^ x for x in h)


def dual_check():
    w = walsh(4)
    v = [a for row in w for a in row]

    def pair(x, y):
        return sign((x & (((y & 3) << 2) | (y >> 2))))

    flats = []
    for a, h, f in affine_flats(16):
        if len({v[x] for x in f}) > 1:
            continue
        dual = {x for x in range(16) if all(pair(x, y) > 0 for y in h)}
        assert h <= dual
        c0 = [v[x] * (x in dual) for x in range(16)]
        c1 = [v[x] * ((x ^ a) in dual) for x in range(16)]
        assert [sum(z * pair(x, y) for y, z in enumerate(c0)) for x in range(16)] == [
            4 * z for z in c1
        ]
        n = len(f)
        b = len({x >> 2 for x in f}) * len({x & 3 for x in f}) // n
        flats.append((f, b, [x + y for x, y in zip(c0, c1)], c0 != c1))
    stats = Counter()
    for bmat in hadamards4():
        delta = [(x - y) // 2 for x, y in zip(v, [z for row in bmat for z in row])]
        e = {i for i, x in enumerate(delta) if x}
        for f, b, c, offset in flats:
            if not f <= e:
                continue
            assert sum(x * y for x, y in zip(c, delta)) >= len(f)
            assert b * len(f) ** 3 <= 16 * len(e) ** 2
            stats["total"] += 1
            stats["offset"] += offset
            stats["rank>1"] += b > 1
    return stats


if __name__ == "__main__":
    stats = Counter()
    for colors in product(range(3), repeat=8):
        if 2 in colors:
            check_extract([x > 0 for x in colors], [x == 2 for x in colors], stats)
    print("ternary order-eight", 3**8 - 2**8, sorted(stats.items()))
    # A nearly full flat plus one point outside it.
    f = [i < 64 or i == 64 for i in range(256)]
    for point in [1, 64]:
        check_extract(f, [i == point for i in range(256)], stats)
    print("with two larger cases", sorted(stats.items()))
    print("dual", sorted(dual_check().items()))
