"""Exact scalar and finite-field replays. No source imports or random sampling."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, pairwise, product
from math import floor, isqrt


def variance(n):
    return Q(n * n + 2, 12 * n * n)


def lower_bound(n, mesh=12):
    # Distinct tie locations, independent positive masses, both in twelfths.
    count = optimal = 0
    for ties in combinations(range(mesh), n):
        cycle = ties + (ties[0] + mesh,)
        gaps = [b - a for a, b in pairwise(cycle)]
        sq = [[((a - b) % mesh - mesh // 2) ** 2 for b in ties] for a in ties]
        for cuts in combinations(range(1, mesh), n - 1):
            weights = [b - a for a, b in pairwise((0,) + cuts + (mesh,))]
            heights = [sum(s * w for s, w in zip(row, weights)) for row in sq]
            peak = max(heights)
            # The heights are in units of 1/mesh^3.
            chords = sum(g * (a + b) for g, a, b in
                         zip(gaps, heights, heights[1:] + heights[:1]))
            assert 6 * chords - 2 * mesh * sum(g ** 3 for g in gaps) == mesh ** 4
            slack = peak * 12 * n * n - (n * n + 2) * mesh ** 3
            assert slack >= 0
            assert (slack == 0) == (len(set(gaps)) == len(set(weights)) == 1)
            optimal += slack == 0
            count += 1
    print(f"N={n} profiles={count} minima={optimal} floor={variance(n)}")


def check_mesh(size, n):
    # Work in integer units of 1/(2N) with origin at -M.
    offsets = list(range(1 - n, n, 2))
    for k in range(n * (size - 1) + 1):
        errors = []
        for h, offset in enumerate(offsets):
            lower, rem = divmod(2 * k - offset, 2 * n)
            assert rem != n
            label = lower + (rem > n)
            assert label == (k + n - 1 - h) // n
            assert 0 <= label < size
            errors.append(2 * n * label + offset - 2 * k)
        assert sorted(errors) == offsets
    return n * (n * (size - 1) + 1)


def check_law(size, n):
    top = n * (size - 1)
    half = Q(1, 2)
    points = {half, half + Q(1, 997), Q(3, 4), Q(1), Q(1499, 1000),
              Q(3, 2), Q(1501, 1000), top * half, top * half - Q(1, 3)}
    points |= {top - y for y in points}
    for y in points:
        j = floor(y + half)
        f = y - j
        second = f * f + half ** 2
        masses = ((second - f) / 2, 1 - second, (second + f) / 2)
        assert masses[0] == (f - half) ** 2 / 2
        assert masses[2] == (f + half) ** 2 / 2
        assert min(masses) >= 0 and sum(masses) == 1
        mean = mse = 0
        for k, p in zip(range(j - 1, j + 2), masses):
            if p == 0:
                continue
            assert 0 <= k <= top
            for h in range(n):
                # Scan the finite label set directly, including both endpoints.
                offset = 2 * h + 1 - n
                decoded = min(range(offset, 2 * n * size + offset, 2 * n),
                              key=lambda z: abs(z - 2 * k))
                err = (decoded - 2 * y) / (2 * n)
                mean += p * err / n
                mse += p * err ** 2 / n
        assert mean == 0 and mse == variance(n)
    return len(points)


def check_extension(size, n):
    # Bracket the smaller root in the variable u = 2N delta.
    a = n * size - 1
    den = 10 ** 9
    above = a - Q(isqrt((a * a - 1) * den ** 2), den)
    below = above - Q(1, den)
    assert 0 < below < above < 1
    assert below ** 2 + 1 > 2 * a * below
    assert above ** 2 + 1 < 2 * a * above
    for u in (above, Q(1, 2), Q(1)):
        delta = u / (2 * n)
        need = delta ** 2 + Q(1, 4 * n * n)
        lo = delta / n
        hi = (size - Q(1, n)) * delta
        mix = (need - lo) / (hi - lo)
        assert 0 <= mix <= 1
        for sign in (-1, 1):
            center = sign * (Q(size - 1, 2) - delta)
            mean = mse = 0
            for h in range(n):
                r = Q(2 * h + 1 - n, 2 * n)
                one = (1 - mix) * n * delta if h == n - 1 else 0
                full = mix * n * delta / (size - 1) if h == 0 else 0
                assert 0 <= one + full <= 1
                if (size, n, u) == (16, 4, Q(1, 2)):
                    assert one == (Q(247, 992) if h == 3 else 0)
                    assert full == (Q(1, 14880) if h == 0 else 0)
                for dec, p in ((0, 1 - one - full), (1, one), (size - 1, full)):
                    decoded = sign * (Q(size - 1, 2) + r - dec)
                    err = decoded - center
                    mean += p * err / n
                    mse += p * err ** 2 / n
            assert mean == 0 and mse == variance(n)
    if (size, n) == (16, 4):
        print(f"L=16 N=4 sharp margin between {below / (2*n)} and {above / (2*n)}")


def check_failure():
    # N=4, L=16, x=1/16. The nearest label alone fails unbiasedness.
    nearest = [min((Q(i) - Q(15, 2) + Q(2*h-3, 8) for i in range(16)),
                   key=lambda z: abs(z - Q(1, 16))) for h in range(4)]
    assert sorted(nearest) == [Q(i, 8) for i in (-3, -1, 1, 3)]
    assert sum(nearest) == 0
    assert sum(z ** 2 for z in nearest) / 4 == Q(5, 64) < variance(4)
    print("Nearest-only bias at L=16 N=4 x=1/16 equals -1/16.")


def check_slopes(n):
    # L=4. Recover a quadratic piece's exact right derivative using 3 values.
    step = Q(1, 8*n)
    for tie in range(n):
        values = []
        for i in range(3):
            y = n + tie + Q(1, 2) + i * step * n
            j = floor(y + Q(1, 2))
            f = y - j
            left = (f - Q(1, 2)) ** 2 / 2
            right = (f + Q(1, 2)) ** 2 / 2
            row = []
            for h in range(n):
                labels = [(k + n - 1 - h) // n for k in range(j - 1, j + 2)]
                mean = labels[1] + left * (labels[0] - labels[1])
                mean += right * (labels[2] - labels[1])
                row.append(mean + Q(2*h+1-n, 2*n) - y / n)
            values.append(row)
        for h, (a, b, c) in enumerate(zip(*values)):
            assert (-3*a + 4*b - c) / (2*step) == n * (tie == h) - 1
    print(f"N={n} conditional mean slopes verified={n*n}")


def multiply(x, y, n, polynomial):
    value = 0
    while y:
        if y & 1:
            value ^= x
        y >>= 1
        x <<= 1
        if x & n:
            x ^= polynomial
    return value


def shifts(n, dim, polynomial, bits):
    field = range(n)
    table = [[multiply(i, j, n, polynomial) for j in field] for i in field]
    assert all(sorted(row) == list(field) for row in table[1:])
    points = list(product(field, repeat=dim))
    if n == 1:
        points = [()] * 64
    assert len(points) == 64
    rows = []
    for const, *coeffs in product(field, repeat=dim + 1):
        row = []
        for point in points:
            value = const
            for c, x in zip(coeffs, point):
                value ^= table[c][x]
            row.append(value)
        rows.append(tuple(row))
    support = 1 + 64 * (n - 1)
    assert (support - 1).bit_length() == bits
    assert len(set(rows)) == len(rows) == 2 ** bits
    columns = list(zip(*rows))
    for left, right in combinations(columns, 2):
        counts = Counter(zip(left, right))
        assert len(counts) == n * n
        assert set(counts.values()) == {len(rows) // (n * n)}
    print(f"N={n} support>={support} words={len(rows)} bits/side={bits} pairs=2016")


if __name__ == "__main__":
    for n in (1, 2, 3, 4):
        lower_bound(n)
    check_failure()
    sizes = (4, 6, 16, 256)
    for n in (1, 2, 3, 4, 5, 8, 64):
        labels = sum(check_mesh(size, n) for size in sizes)
        centers = sum(check_law(size, n) for size in sizes)
        for size in sizes:
            check_extension(size, n)
        check_slopes(n)
        print(f"N={n} mesh/state pairs={labels} centers={centers} edge tests={6*len(sizes)}")
    for args in ((1, 0, 0, 0), (2, 6, 0b11, 7), (4, 3, 0b111, 8),
                 (8, 2, 0b1011, 9), (64, 1, 0b1000011, 12)):
        shifts(*args)
    assert len({(b, (b + 2 * a) % 4) for a, b in product(range(4), repeat=2)}) == 8
    print("Integer arithmetic modulo 4 reaches 8 of 16 pairs on inputs 0 and 2.")
