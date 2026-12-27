"""Independent integer checks for the finite-coverage review."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt


def histories(k, n, b, length):
    """Count equiprobable clock words with blank symbols left distinct."""
    m = n - b + 2 * k - 1
    assert k <= m < n
    perfect, positive, boundary = Counter(), Counter(), Counter()
    reserves = list(range(-n, -1)) + [0]
    for a in range(length + 1):
        out_times = range(1, a)
        in_times = range(length, a, -1)
        for marks in product(range(m), repeat=len(in_times)):
            ins = list(range(2 * length + 1, 2 * length + 1 + k))
            for time, mark in zip(in_times, marks):
                if mark < k:
                    ins[mark] = 2 * time - 1
            for old in product(range(n), repeat=len(out_times)):
                outs = reserves.copy()
                for time, mark in zip(out_times, old):
                    outs[mark] = 2 * time
                for i in range(k):
                    panel = ins + outs
                    panel[i] = 2 * a - 1
                    if a == 0:
                        boundary[tuple(panel)] += 1
                        continue
                    perfect[tuple(panel)] += n
                    for o in range(k, k + n):
                        bad = panel.copy()
                        bad[o] = 2 * a
                        positive[tuple(bad)] += 1
    unit = k * m**length
    assert boundary.total() == unit
    assert perfect.total() == positive.total() == sum(
        k * n**a * m**(length - a) for a in range(1, length + 1)
    )
    for law, missed in ((perfect, 0), (positive, 1), (boundary, 1)):
        for panel in law:
            assert len(set(panel)) == k + n
            winners = sorted(range(k + n), key=panel.__getitem__)[-k:]
            assert sum(i >= k for i in winners) == missed
    return perfect, positive, boundary, unit


def project(law, ids):
    counts = Counter()
    for values, size in law.items():
        counts[tuple(values[i] for i in ids)] += size
    return counts


def marginals(k, n, b, length):
    perfect, positive, boundary, unit = histories(k, n, b, length)
    bad = positive + boundary
    atoms = tight = 0
    for depth in range(b + 1):
        for ids in combinations(range(k + n), depth):
            other = project(bad, ids)
            for replies, count in project(perfect, ids).items():
                slack = n * other[replies] - (n - b + k) * count
                assert slack >= 0
                atoms += 1
                tight += slack == 0
    print("k n b L, labelled atoms through cap, tight", k, n, b, length, atoms, tight)
    if (k, n, b, length) == (2, 4, 4, 4):
        ids, replies = (0, 2, 3, 4), (1, -4, -3, -2)
        p, r, z = (F(project(law, ids)[replies], unit)
                   for law in (perfect, positive, boundary))
        assert (p, r, z) == (F(2, 3), F(1, 6), F(1, 6))
        assert r < p / 2 == r + z
        ratio = (r + z) * perfect.total() / (p * bad.total())
        assert ratio == F(350, 781) < F(1, 2)
        print("boundary P B+ B0 and separately normalized ratio", p, r, z, ratio)


def bounds():
    # Sum the tail probabilities of the minimum of 16 ranks from 1..47.
    r = F(45, 44)
    h = 1 + (r - 1) * sum(
        r**i * F(comb(47 - i, 16), comb(47, 16)) for i in range(32)
    )
    assert 15 * h > 16
    scale = r**(1 - 65536)
    q = F(2, 3)
    alpha = F(1, 20)
    miss = q * (1 - F(15, 16) * h * scale / 32) + (1 - q) * scale / 16
    assert alpha < miss < q
    lower = alpha / miss - F(3, 40)
    length = (65536 - 64 - 1) // 2
    assert length == 32735
    # Sum of positive clock weights by integer geometric series.
    upper = F(3 * 47**length, 40 * 48 * (48**length - 47**length))
    lo, hi = lower * 10**650, upper * 10**306
    assert 5888 < lo < 5889 and 7678 < hi < 7679
    print("gain floors in units 1e-650 and 1e-306", lo // 1, hi // 1)


def squares(value, bits):
    # One copy for the low bit of each base-four digit, two for its high bit.
    parts = []
    for pos in range((bits + 1) // 2):
        value, digit = divmod(value, 4)
        parts.append((digit & 1) << pos)
        if 2 * pos + 1 < bits:
            parts.extend([(digit >> 1) << pos] * 2)
        else:
            assert digit <= 1
    assert value == 0
    return parts


def dot(v, w):
    return sum(x * y for x, y in zip(v, w, strict=True))


def scores():
    d = 1 << 22
    delta, private = d // 128, d // 64
    fixed, head = [], []
    for i in range(1, 65):
        a = 2 * i + delta * (i <= 16)
        assert a % 2 == 0
        assert ((a << 8) + 3 * 65536) < 2**24
        head.append(F(a * a, a * a + delta * delta))
        row = [a, delta, -a // 2, private, delta, private]
        rest = d * d - 1 - dot(row, row)
        axis = isqrt(rest)
        assert axis * 2000 > 1999 * d and 1000 * axis**2 > 999 * d**2
        row += [axis] + squares(rest - axis**2, 23)
        assert dot(row, row) == d**2 - 1
        assert max(map(abs, row)) < 2**24
        fixed.append(sum(map(bool, row)))
    assert min(head[:16]) > max(head[16:])
    head.sort()
    gap2 = min(y / x for x, y in zip(head, head[1:]))
    u = F(1, 2**24)
    assert gap2 * (1 - u)**440 > 1
    assert 65536 * (1 - u)**220 > 65535
    assert gap2 > (1 + F(30, 10**6))**2
    assert F(1, 65535) > F(15, 10**6) > F(14, 10**6) > (1 - u)**-220 - 1
    query = [1, 2, 1024] + squares(5 * 2**18 - 5, 21)
    assert len(query) == 34 and dot(query, query) == 1536**2
    assert max(query) < 2**24
    largest = 0
    for j in range(1, 65537):
        v = [3 * j] + squares(2**36 - (3 * j)**2, 36)
        assert len(v) == 55 and dot(v, v) == 2**36
        assert 64 * max(v) < 2**24 and 2 * v[0] == 3 * (2 * j)
        largest = max(largest, sum(map(bool, v)))
    assert (d * 2**18)**2 == 2**80
    assert F(8, private) == F(1, 2**13)
    assert max(fixed) + largest <= 100
    print("largest nonzero counts for candidate and query",
          max(fixed) + largest, sum(map(bool, query)))
    print("head, full adjacent ppm floors and guard ppm ceiling",
          isqrt(int(gap2 * 10**12)) - 10**6, 10**6 // 65535,
          int(((1 - u)**-220 - 1) * 10**6) + 1)
    # Uniform over all balanced signs and all level assignments.
    assert F(12 * (delta - 128), d) > F(9, 100)
    assert (F(7, 5) + F(24, 2000))**2 < 2
    cosine = F(24, 2000) / F(9, 100) + F(24, 31) / F(7, 5)
    assert 31**2 < 1000 and cosine < F(4, 5)
    print("one-exchange absolute cosine below", cosine)


if __name__ == "__main__":
    assert __debug__
    for case in ((2, 3, 4, 1), (2, 4, 4, 4), (2, 5, 4, 4), (2, 5, 6, 3),
                 (3, 6, 6, 3), (4, 7, 10, 3)):
        marginals(*case)
    bounds()
    scores()
