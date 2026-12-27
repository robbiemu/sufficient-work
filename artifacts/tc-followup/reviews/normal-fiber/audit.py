"""Check the refined packet against exact losses. Standard library only."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import factorial, prod
from pathlib import Path
from struct import pack, unpack
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "normal-bits"))
from construction import activation_columns, weight_rows
from fiber import cubes_rank, cubes_unrank


G, K, U = 76, 896, 1 << 22
M, STEP = 12305204616640233586667439521792, 1560 << 83
TOP = ((1 << 45) - 1, (1 << 23) - 1, 1058, 3957)
BF = tuple(int(unpack(">f", pack(">I", i << 16))[0] * U)
           for i in range(113 << 7, 131 << 7))
LEGAL = {0, *BF, *(-x for x in BF)}


def bits(size):
    return (size - 1).bit_length()


@cache
def half(m, d):
    # Certify the provisional scale against adjacent half values in 2^-24 units.
    b = int.from_bytes(pack(">e", m / U / d), "big")

    def value(i):
        return int(unpack(">e", pack(">H", i))[0] * (1 << 24))

    assert b == min(range(b - 1, b + 2), key=lambda i: (abs(d * value(i) - 4 * m), i % 2))
    return value(b)


def quantize(raw, d):
    assert all(0 <= j < K and x in LEGAL for j, x in raw.items())
    m = max(map(abs, raw.values()), default=0)
    if not m:
        return U, {}
    s, r = divmod(half(m, d), 4)
    assert not r and s >= U >> 12
    if d == 8:
        assert 8 * s == m
    peak = 127 if d == 127 else 7
    result = {}
    for j, x in raw.items():
        q, rem = divmod(2 * x + s, 2 * s)
        if rem == 0 and q % 2:
            q -= 1
        if q:
            result[j] = min(peak, max(-peak, q))
    return s, result


@cache
def limits(s, q):
    # Construct the cell by a distance test independent of the level rounder.
    maximum, = [m for m in BF if half(m, 127) == 4 * s]
    assert maximum <= 127 * s
    values = [x for x in LEGAL if abs(x) <= maximum and
              2 * abs(x - s * q) <= s - q % 2]
    return min(values), max(values)


def public(bank):
    rows = weight_rows(0)
    assert all(U >> 12 <= abs(x) < 2 * U for _, w in rows for x in w.values())
    for i in range(1, G):
        shifted = [(n, {j + (4 * i if j >= 584 else 0): wj for j, wj in w.items()})
                   for n, w in rows[:-1]]
        assert weight_rows(i) == shifted + [(1, {})]
    # Terms in losses are integers in 2^-88 units. Keep 64^2 in the interval.
    data = []
    floor = common = local = fixed = squares = 0
    lower, upper = [0] * 65, [0] * 65
    for col, (s, codes) in enumerate(bank):
        assert not any(j >= 584 for j in codes)
        coeffs = Counter()
        for ix, (mult, w) in enumerate(rows):
            copies = 1 if ix == len(rows) - 1 else G
            n = copies * mult
            q = []
            a = b = 0
            for j, z in w.items():
                l, h = limits(s, codes.get(j, 0))
                a += min(l * z, h * z)
                b += max(l * z, h * z)
            for d in (7, 8):
                sw, levels = quantize(w, d)
                q.append(s * sw * sum(t * codes.get(j, 0) for j, t in levels.items()))
            x, y = q
            assert y % 8 == 0
            if copies == 1:
                assert x == y == 0
            if 11 <= ix <= 12:
                if col == 15:
                    assert x - y == 512 << 44
                if 7 <= col <= 12:
                    assert x == y == 0
            fixed += mult * (y * y - x * x)
            squares += n * y * y
            for j, z in w.items():
                coeffs[j] += 2 * mult * (x - y) * z
            shared = {j: z for j, z in w.items() if j < 584}
            private = [(j, z) for j, z in w.items() if j >= 584]
            data.append((col, copies, mult, shared, private, x, y))
            for p in range(65):
                ends = [64 * ((64 - p) * (u - x)**2 + p * (u - y)**2) for u in (a, b)]
                inside = 64 * a <= (64 - p) * x + p * y <= 64 * b
                lower[p] += n * (p * (64 - p) * (x - y)**2 if inside else min(ends))
                upper[p] += n * max(ends)
        for j, z in coeffs.items():
            lo, hi = limits(s, codes.get(j, 0))
            floor += min(lo * z, hi * z)
            if j < 584:
                common += abs(z) * (hi - lo)
            else:
                local += abs(z) * (hi - lo)
    assert common % 32 == local % 32 == floor % 32 == 0
    c, side = common // 32, 1 + local // 32
    assert c == 95457234448929085294630646160896 and side == 12353460929649064460021830041021
    block = side**G
    shell = block - (side - 1)**G
    size = block + c * shell
    for index in (0, block - 1, block, block + shell - 1, size - 1):
        v = cubes_unrank(index, side, c, G)
        shift = 0 if index < block else 1 + (index - block) // shell
        assert shift == max(0, max(v) - side + 1) <= min(v)
        assert cubes_rank(v, side, c) == index
    cap, p = min(((upper[j] - lower[j]) // (4096 * 256) + 1, j) for j in range(65))
    return data, (c, side, fixed + floor, squares, p, lower[p]), (size, cap)


def costs(raw, bank, data):
    assert [quantize(x, 127) for x in raw] == bank
    e, gains = 0, [0] * G
    for col, copies, mult, shared, private, q7, q8 in data:
        x = raw[col]
        y = sum(w * x.get(j, 0) for j, w in shared.items())
        for i in range(copies):
            target = y + sum(w * x.get(j + 4 * i, 0) for j, w in private)
            assert target % 16 == 0
            loss = mult * (target - q7)**2
            e += loss
            gains[i] += mult * (target - q8)**2 - loss
    return e, gains


def start(gains, params):
    _, _, _, square8, p, low = params
    change = sum(gains)
    r = (square8 - change) % 256
    return r - 256 * ((4096 * r + 64 * p * change - low) // (4096 * 256))


def joint(tables, public_data):
    packet = 0
    for (e, gains), (_, params, (size, cap)) in zip(tables, public_data, strict=True):
        c, side, origin = params[:3]
        assert all((h - origin) % 32 == 0 for h in gains)
        r = cubes_rank([(h - origin) // 32 for h in gains], side, c)
        ordinal, rem = divmod(e - start(gains, params), 256)
        assert not rem and 0 <= ordinal < cap and 0 <= r < size
        packet = (packet * size + r) * cap + ordinal
    assert packet.bit_length() <= 15929
    for table, (_, params, (size, cap)) in reversed(list(zip(tables, public_data, strict=True))):
        packet, ordinal = divmod(packet, cap)
        packet, r = divmod(packet, size)
        c, side, origin = params[:3]
        gains = [32 * u + origin for u in cubes_unrank(r, side, c, G)]
        assert (start(gains, params) + 256 * ordinal, gains) == table
    assert packet == 0


def lower():
    high = [(2, F(1, 2)), (4, 8), (512, 8)] + [(512, F(63, 8))] * 4 + [(512, F(127, 8))] * 12
    assert M == (1 << 77) + (1 << 83) * 2 * F(255, 4096) * 347 * sum(
        F(n, 4) * h for n, h in high)
    increment = F(0)
    for s in [U // 32] * 5 + [U // 8]:
        path = [0] + [x for x in BF if 2 * x < s]
        assert path[-1] * 512 == 255 * s
        gap = max(b - a for a, b in zip(path, path[1:]))
        assert gap * (52 * 128 * 62 * F(15, 16) + 66 * F(129, 128)) < 102 * U
        increment += 52 * G * (512 * F(15, 16) * path[-1] / U)**2
    ticks = increment * (1 << 80)
    assert ticks.denominator == 1 and sum(x * x for x in TOP) == (1 << 90) - 1
    labels = int(ticks) + (1 << 90)

    def count(side):
        return side**G, prod(side - i for i in range(G))

    u, d = [513 * a - 512 * b for a, b in zip(count(M), count(M - STEP), strict=True)]
    assert d % factorial(G) == 0
    caps = bits(u * d * labels**2), bits(d * labels), bits(d**2 * labels**2 // factorial(G))
    assert caps == (15914, 7957, 15545)
    print("Offset labels", labels, "priced, ordered mask and ordered priced caps", *caps)
    return int(ticks)


def examples(task, bank, data, ticks):
    words = [i if task else i % 3 for i in range(G - 1)] + [M - 1]
    j = 1 if task else 511

    def build(roots, prefix):
        raw = activation_columns(words, task, roots)
        for i in range(prefix):
            raw[15][28 + i] -= U // 32
        return raw

    zeros = (0,) * 4
    _, old = costs(build(zeros, 0), bank, data)
    base, h = costs(build(zeros, j), bank, data)
    assert old == [old[0] + 32 * w for w in words]
    assert h == [v - j * (1560 << 88) for v in old]
    if task:
        assert old[-1] < 0
    else:
        assert old[0] - (798720 << 88) > 63 * (old[-1] - old[0])
    normalized = [(v - old[0] + (798720 << 88)) // 32 for v in h]
    assert max(0, -((M - 1 - max(normalized)) // STEP)) == 512 - j
    raw = build(TOP, j)
    e, gains = costs(raw, bank, data)
    assert h == gains and e - base == ((1 << 90) - 1) * 256
    for col in range(7, 13):
        s = bank[col][0]
        assert s == U // (8 if col == 12 else 32)
        raw[col].update(dict.fromkeys(range(28, 540), 255 * s // 512))
    endpoint, gains = costs(raw, bank, data)
    assert h == gains and (endpoint - e) % 256 == 0 and endpoint - e >= 256 * ticks
    extrema = []
    ties = [0, 0]
    for k, (s, codes) in enumerate(bank):
        x = {i: limits(s, codes.get(i, 0))[(i + k + task) % 2] for i in range(K)}
        x[1] = limits(s, 127)[1]
        for i, v in x.items():
            if 2 * abs(v - s * codes.get(i, 0)) == s:
                ties[v > 0] += 1
                assert codes.get(i, 0) % 2 == 0
        extrema.append(x)
    assert min(ties) > 0
    return [(e, h), (endpoint, h), costs(extrema, bank, data)]


def tiny():
    # Two switches, side three, shifts 0,1,2. Track multiple optimal masks.
    vectors = {tuple(z + i for z in v) for i in range(3) for v in product(range(3), repeat=2)}
    distinct = {v for v in vectors if v[0] != v[1]}
    assert (len(vectors), len(distinct)) == (19, 14)
    paid, ordered, mask = set(), set(), set()
    for v, w, a, b in product(vectors, distinct, range(2), range(2)):
        sets = ((), (0,), (1,), (0, 1))
        rows = [(100 + a - sum(20 + v[i] for i in s),
                 100 + b + sum(20 - w[i] for i in s), s) for s in sets]
        aligned = (v[0] - v[1]) * (w[0] - w[1]) > 0
        seen = {}
        for budget in sorted({y for _, y, _ in rows}):
            opt = min(x for x, y, _ in rows if y <= budget)
            winners = [s for x, y, s in rows if y <= budget and x == opt]
            k = len(winners[0])
            if aligned or k not in seen:
                assert len(winners) == 1
            seen.setdefault(k, (budget, winners[0], opt))
        sig = tuple(seen[k] for k in range(3))
        paid.add(sig)
        if aligned:
            ordered.add(sig)
            mask.add(tuple(r[:2] for r in sig))
    assert (len(paid), len(ordered), len(mask)) == (1064, 392, 28)
    print("Small priced signatures", len(paid), "ordered priced", len(ordered), "ordered mask", len(mask))


def main():
    tiny()
    ticks = lower()
    banks = [[quantize(x, 127) for x in activation_columns([0], t, [0] * 4)] for t in (0, 1)]
    details = [public(b) for b in banks]
    for data, params, (size, cap) in details:
        print("Coefficient numerator over 64", params[4], "baseline capacity", cap)
    assert bits(prod(size * cap for _, _, (size, cap) in details)) == 15929
    cases = [examples(t, banks[t], details[t][0], ticks) for t in (0, 1)]
    for tables in zip(*cases, strict=True):
        joint(tables, details)
    print("15929-bit joint packet restored both baselines and 152 gains on three source pairs")


if __name__ == "__main__":
    main()
