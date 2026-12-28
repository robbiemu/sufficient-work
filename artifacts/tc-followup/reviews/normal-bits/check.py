"""Exact checks on the saved sparse BF16 tensors and their public fiber."""

from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial, prod
from pathlib import Path
import struct
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "normal-bits"))
import construction as source


# Input scalars and decoded entries use 2^-22 and products use 2^-44.
UNIT = 1 << 22
TICK = 32  # gain tick in 2^-88 squared-loss units
M = 12305204616640233586667439521792
COMMON_STEP = 1560 << 83
ROOT_MAX = (1 << 45) - 1
ROOTS_TOP = (ROOT_MAX, (1 << 23) - 1, 1058, 3957)
BF = tuple(m << (e + 15) for e in range(-14, 4) for m in range(128, 256))
HALF24 = tuple(int(4 * UNIT * struct.unpack(">e", bits.to_bytes(2, "big"))[0])
               for bits in range(0x3C01))


@lru_cache(None)
def scale24(maximum, divisor):
    if not maximum:
        return 4 * UNIT
    i = bisect_left(HALF24, F(4 * maximum, divisor))
    indices = range(max(0, i - 1), min(len(HALF24), i + 1))
    j = min(indices, key=lambda t: (abs(divisor * HALF24[t] - 4 * maximum), t % 2))
    return HALF24[j]


def level(x, s, peak):
    return max(-peak, min(peak, round(F(x, s))))


def quant(raw, divisor):
    s, remainder = divmod(scale24(max(map(abs, raw.values()), default=0), divisor), 4)
    assert remainder == 0
    peak = 127 if divisor == 127 else 7
    codes = {j: q for j, x in raw.items() if (q := level(x, s, peak))}
    return s, codes


def dot(weights, activations):
    return sum(x * activations.get(j, 0) for j, x in weights.items())


def book(raw_columns):
    return [quant(column, 127) for column in raw_columns]


@lru_cache(None)
def rows(i):
    return [(n, w, quant(w, 7), quant(w, 8)) for n, w in source.weight_rows(i)]


def products(row, column):
    s7, codes7 = row[2]
    s8, codes8 = row[3]
    sa, a = column
    return s7 * sa * dot(codes7, a), s8 * sa * dot(codes8, a)


def scores(raw, banks, g):
    table = []
    for i in range(g):
        totals = [0, 0]
        for row in rows(i):
            n, w = row[:2]
            for x, bank in zip(raw, banks, strict=True):
                y = dot(w, x)
                q7, q8 = products(row, bank)
                assert y % 16 == q8 % 8 == 0
                totals[0] += n * (y - q7) ** 2
                totals[1] += n * (y - q8) ** 2
        table.append(totals)
    return table


def differences(table):
    return [b - a for a, b in table]


def make(words, task, roots=(0, 0, 0, 0), prefix=0):
    raw = source.activation_columns(words, task, roots)
    for j in range(prefix):
        raw[15][28 + j] -= UNIT >> 5
    return raw


def low_path(raw, column, count, partial=0):
    # The last six low columns have scales 1/32 or 1/8.
    peak = (255 * UNIT) >> (12 if column == 12 else 14)
    for j in range(count):
        raw[column][28 + j] = peak
    if partial:
        assert count < 512 and 0 < partial < peak and partial in BF
        raw[column][28 + count] = partial
    return peak


def interval_proof():
    peak = F(255, 4096)
    places = 1 << 77
    columns = [(2, F(1, 2)), (4, 8), (512, 8)]
    columns += [(512, F(63, 8))] * 4 + [(512, F(127, 8))] * 12
    alphabet = [0] + [F(v, UNIT) for v in BF if v <= peak * UNIT]
    assert len(alphabet) == 1281
    worst_gap = max(y - x for x, y in zip(alphabet, alphabet[1:]))
    for n, h in columns:
        for w in (90, 90, 76, 91):
            slope = 2 * F(n, 8) * h * w
            assert (1 << 83) * worst_gap * slope <= places
            extra = (1 << 83) * 2 * peak * slope
            assert extra.denominator == 1
            places += int(extra)
    assert places == M
    raw = make([0], 0)
    banks = book(raw)
    for j, x in enumerate((-21, -21, -21, -21, -21, -21, -21, -21, -21, -19, -12)):
        cols = (2 * j, 2 * j + 1) if j < 2 else (j + 2,)
        change = 0
        for p, c in enumerate(cols):
            sign = 1 if p == 0 else -1
            for row in rows(0):
                q7, q8 = products(row, banks[c])
                w = row[1]
                change += row[0] * 2 * (q7 - q8) * sign * (1 << (22 + x)) * (
                    w.get(584, 0) + w.get(585, 0))
            s = banks[c][0]
            assert all(2 * ((128 + d) << (22 + x)) < s for d in range(128))
        assert change == TICK << (7 * j)
    assert sum(r * r for r in ROOTS_TOP) == (1 << 90) - 1
    return banks


def audit_roots():
    scale40 = 1 << 40
    grid = {0, 1, ROOT_MAX}
    for j in range(-256, 257):
        center = 63 * (scale40 >> 2) + 257 * (scale40 >> 12) * j
        grid.update(x for x in (center - 1, center, center + 1) if 0 <= x <= ROOT_MAX)
    w = rows(0)[-1][1]
    base = make([0], 0)[16]
    bank = quant(base, 127)
    # Reinitialize the high drives and the extra digits for each requested root.
    for root in grid:
        column = base.copy()
        column.update(dict.fromkeys(range(28, 540), 63 * UNIT // 8))
        source.set_root(column, root)
        assert dot(w, column) == root << 4
        assert sum(column[j] for j in range(28, 540)) == 512 * 63 * UNIT // 8
        assert all(level(column[j], bank[0], 127) == 63 for j in range(28, 540))
        assert all(2 * abs(column[j]) < bank[0] for j in range(540, 556))
    return len(grid)


def counted_vectors(m, g, shifts, step, distinct):
    def count(n):
        return prod(range(n - g + 1, n + 1)) if distinct else n ** g
    return count(m) + shifts * (count(m) - count(m - step))


def canonical(v, m, shifts, step):
    a = max(0, -((m - 1 - max(v)) // step))
    inside = [x - a * step for x in v]
    assert a <= shifts and 0 <= min(inside) <= max(inside) < m
    return inside, shifts - a


def count_checks():
    for g, m, h, step, distinct in product((1, 2, 3), (4, 5), (1, 2), (1, 2), (False, True)):
        v = {tuple(y + a * step for y in x) for a in range(h + 1)
             for x in product(range(m), repeat=g) if not distinct or len(set(x)) == g}
        assert len(v) == counted_vectors(m, g, h, step, distinct)
        for vector in v:
            x, j = canonical(vector, m, h, step)
            assert tuple(y + (h - j) * step for y in x) == vector


def offset_size(g):
    gain = 52 * g * (512 * F(15, 16) * F(255, 4096)) ** 2 * F(21, 16)
    fine = gain * (1 << 80)
    assert fine.denominator == 1
    return (1 << 90) + int(fine)


def example(task, v, roots, path):
    x, j = canonical(v, M, 512, COMMON_STEP)
    g = len(x)
    raw = make(x, task)
    bank = book(raw)
    initial = scores(raw, bank, g)
    driven = make(x, task, prefix=j)
    assert book(driven) == bank
    canonical_base = scores(driven, bank, g)
    assert differences(canonical_base) == [z - (1560 * j << 88) for z in differences(initial)]
    actual = make(x, task, roots, j)
    for c, n, residual in path:
        low_path(actual, c, n, residual)
    assert book(actual) == bank
    total = scores(actual, bank, g)
    assert differences(total) == differences(canonical_base)
    a = sum(pair[0] for pair in total) - sum(pair[0] for pair in canonical_base)
    assert a % 256 == 0
    return total, a // 256, canonical_base


def direct_examples():
    profiles = [
        ([0, 1], [1, 0]),
        ([M - 1 + COMMON_STEP, 3 * COMMON_STEP], [7, 2]),
        ([2, 2, 12], [M - 1 + 512 * COMMON_STEP, 512 * COMMON_STEP, 512 * COMMON_STEP + 5]),
    ]
    checked = 0
    base_gains = []
    for task in (0, 1):
        raw = make([0], task)
        base_gains.append(differences(scores(raw, book(raw), 1))[0])
    bias = 85766148
    assert base_gains[0] - base_gains[1] == (2 * bias) << 88
    assert base_gains[0] - (512 * 1560 << 88) > 63 * (M - 1) * TICK
    assert base_gains[1] + (M - 1) * TICK < 0
    for u, v in profiles:
        g = len(u)
        roots = [ROOTS_TOP, (1, 3, 0, 0)]
        paths = [
            [(7, 512, 0), (8, 236, 17 << 8), (12, 77, 129 << 3)],
            [(c, 512, 0) for c in range(7, 13)],
        ]
        first, h1, base1 = example(0, u, roots[0], paths[0])
        second, h2, base2 = example(1, v, roots[1], paths[1])
        assert h2 - sum(r * r for r in roots[1]) >= offset_size(g) - (1 << 90)
        masks = range(1 << g)
        opts = [(sum(first[i][0 if b >> i & 1 else 1] for i in range(g)),
                 sum(second[i][0 if b >> i & 1 else 1] for i in range(g)), b) for b in masks]
        for k in range(g + 1):
            b = min(s for _, s, mask in opts if mask.bit_count() >= k)
            f = min(f for f, s, _ in opts if s <= b)
            winners = [mask for a, s, mask in opts if a == f and s <= b]
            assert len(winners) == 1 and winners[0].bit_count() == k
            assert all(mask.bit_count() < k for _, s, mask in opts if s < b)
            if k == 0:
                assert f - sum(pair[1] for pair in base1) == h1 * 256
                assert b - sum(pair[1] for pair in base2) == h2 * 256
            else:
                add = (winners[0] ^ last_mask).bit_length() - 1
                for t, diff, words in ((0, last_f - f, u), (1, last_b - b, v)):
                    assert diff == base_gains[t] + (words[add] - 512 * COMMON_STEP) * TICK
            last_f, last_b, last_mask = f, b, winners[0]
            checked += 1
    return checked


@lru_cache(None)
def cells(s):
    maxima = [x for x in BF if scale24(x, 127) == 4 * s]
    assert len(maxima) == 1
    chosen = [x for x in BF if x <= maxima[0]]
    extrema = defaultdict(list)
    for x in [0, *chosen, *(-v for v in chosen)]:
        extrema[level(x, s, 127)].append(x)
    return {q: (min(values), max(values)) for q, values in extrema.items()}


def bounds(weights, bank):
    s, codes = bank
    intervals = cells(s)
    lo, hi = 0, 0
    for j, w in weights.items():
        a, b = intervals[codes.get(j, 0)]
        lo += w * (a if w >= 0 else b)
        hi += w * (b if w >= 0 else a)
    return lo, hi


def fiber_terms(task):
    bank = book(make([0], task))
    entries = []
    spans = [0, 0]
    for col in bank:
        coef = defaultdict(int)
        for idx, row in enumerate(rows(0)):
            mult, w = row[:2]
            q7, q8 = products(row, col)
            lo, hi = bounds(w, col)
            entries.append((mult, idx == len(rows(0)) - 1, lo, hi, q7, q8))
            for j, a in w.items():
                coef[j] += mult * 2 * (q7 - q8) * a
        for i in (0, 1):
            selected = {j: z for j, z in coef.items() if (j >= 584) == i}
            lo, hi = bounds(selected, col)
            spans[i] += hi - lo
    assert all(n % TICK == 0 for n in spans)
    return [n // TICK for n in spans], entries


def baseline_interval(g, entries, c):
    # c is a common per-task coefficient. The table of tile gains is known.
    p, d = c.numerator, c.denominator
    low = high = offset = square8 = 0
    for n, special, lo, hi, q7, q8 in entries:
        center = (d - p) * q7 + p * q8
        a, b = d * lo - center, d * hi - center
        count = n * (1 if special else g)
        low += count * max(0, a, -b) ** 2
        high += count * max(a * a, b * b)
        offset += count * p * (d - p) * (q7 - q8) ** 2
        square8 += count * q8 ** 2
    return low + offset, high + offset, square8


def baseline_cap(g, entries, c, step):
    low, high, _ = baseline_interval(g, entries, c)
    return (high - low) // (c.denominator ** 2 * step) + 1


def residue_replay(task, entries, c):
    g = 2
    banks = book(make([0, 0], task))
    p, d = c.numerator, c.denominator
    step = 256
    l, u, square8 = baseline_interval(g, entries, c)
    cap = baseline_cap(g, entries, c, step)
    for phase in (0, 1, 2):
        raw = []
        for k, (s, codes) in enumerate(banks):
            extrema = cells(s)
            x = {j: extrema[codes.get(j, 0)][((j + 1) * (k + 3) + phase) % 3 == 0]
                 for j in range(584 + 4 * g)}
            x[1] = extrema[127][1]
            raw.append(x)
        assert book(raw) == banks
        table = scores(raw, banks, g)
        base = sum(a for a, _ in table)
        delta = sum(differences(table))
        residue = (square8 - delta) % step
        assert base % step == residue
        assert l <= d * d * base + p * d * delta <= u
        first = -((p * d * delta + d * d * residue - l) // (d * d * step))
        ordinal = (base - residue) // step - first
        assert 0 <= ordinal < cap
        decoded = (ordinal + first) * step + residue
        assert all(decoded + sum(z for i, z in enumerate(differences(table)) if m >> i & 1)
                   == sum(ab[m >> i & 1] for i, ab in enumerate(table)) for m in range(1 << g))


def uniform_caps(g, k):
    eps = F(1, 2048)
    p = 32 * k
    r, v7, v8 = p * (1 + eps) / 254, p * (1 + eps) ** 2 / 14, p * (1 + eps) / 8
    h = p * (1 + eps) * (F(1, 8) + eps)
    site = lambda span, bits: int(span * (1 << bits)) + 1
    bits = lambda n: (n - 1).bit_length()
    pub_baseline = 4096 * g * (2 * r * v7 + r * r)
    pub_gain = site(8192 * r * h, 83)
    full_baseline = 2048 * g * (r + v7) ** 2
    full_gain = site(2048 * ((r + v7) ** 2 + (r + v8) ** 2), 88)
    p1, p2 = [bits((site(pub_baseline, n) * pub_gain ** g) ** 2) for n in (83, 80)]
    f1, f2 = [bits((site(full_baseline, n) * full_gain ** g) ** 2) for n in (88, 82)]
    return p1, p2, f1, f2


def main():
    interval_proof()
    boundaries = audit_roots()
    count_checks()
    thresholds = direct_examples()
    print("Gain tick 2^-83, eleven digit rates, 76 gap inequalities and alphabet", M)
    print("Root lattice boundary checks", boundaries, "and four-square endpoint", ROOTS_TOP)
    print("Translated-cube counts and canonical decoder on 48 small families")
    print("Independent threshold checks across three two-batch examples", thresholds)
    g = 76
    upper = []
    for task in (0, 1):
        (c, h), entries = fiber_terms(task)
        assert c == 95457234448929085294630646160896
        assert h == 12353460929649064460021830041020
        side = h + 1
        cube = side ** g + c * (side ** g - (side - 1) ** g)
        original = baseline_cap(g, entries, F(0), 32)
        congruent = baseline_cap(g, entries, F(0), 256)
        choices = [F(n, 64) for n in range(65)]
        cap, coefficient = min((baseline_cap(g, entries, beta, 256), beta) for beta in choices)
        residue_replay(task, entries, coefficient)
        upper.append([original * cube, congruent * cube, cap * cube])
        print("Task", task + 1, "original baseline capacity", original,
              "chosen public coefficient", coefficient, "baseline capacity", cap)
    bits = lambda n: (n - 1).bit_length()
    print("Fixed-bank caps, original, residue, recentered residue",
          *(bits(a * b) for a, b in zip(*upper, strict=True)))
    print("Uniform caps, original/public residue, original/standalone residue", *uniform_caps(g, 896))
    first = counted_vectors(M, g, 512, COMMON_STEP, False)
    second = counted_vectors(M, g, 512, COMMON_STEP, True)
    falling = prod(range(M - g + 1, M + 1))
    print("Original family bits, priced, ordered mask, ordered priced",
          bits((1 << 180) * M ** g * falling), bits((1 << 90) * falling),
          bits((1 << 180) * falling ** 2 // factorial(g)))
    offset = offset_size(g)
    ordered = second // factorial(g)
    assert ordered * factorial(g) == second
    print("Expanded offset labels per task", offset)
    print("Expanded family bits, priced, ordered mask, ordered priced",
          bits(offset ** 2 * first * second), bits(offset * second), bits(offset ** 2 * second * ordered))
    print("All four masks recovered for six further sources at public cell extrema")


if __name__ == "__main__":
    main()
