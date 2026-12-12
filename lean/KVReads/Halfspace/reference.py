"""Check the full Lean halfspace reader on independent small integer fixtures.

Input is stdout of KVReads/Halfspace/Replay.lean. This standard-library
reference uses direct row membership, a rational Taylor sum and FP32
significand rounding. It never calls Lean's range reader or word search.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import json
from math import factorial, isqrt
import sys

if not __debug__:
    raise RuntimeError("enable Python assertions")

STEP = 1 << 263
ONE = 1 << 133
MAX = 255 << 253
DIM = 128


def inputs(tag, head):
    """Only zero coordinates are suppressed. Values are sparse dictionaries."""
    if tag == "six":
        keys = [(i * ONE, ONE) for i in (-1, -1, 0, 1, 1, 1)]
        values = [{0: (i - 3) * ONE, 1: (-1)**i, 2: MAX if i >= 3 else -MAX}
                  for i in range(6)]
        query = ((1, -1, 0)[head] * (ONE // 8), -ONE)
    elif tag == "mid":
        keys, query = [(0,), (0,)], (0,)
        values = [
            {0: ONE, 1: ONE, 2: -ONE, 3: MAX, 4: MAX, 5: -MAX},
            {0: ONE >> 24, 1: 3 * (ONE >> 24), 2: -3 * (ONE >> 24),
             3: -MAX, 4: MAX, 5: -MAX},
        ]
    elif tag == "wide":
        end = 96 * ((7).bit_length() + 24) * STEP
        keys = [((1 << 701) + 13, j) for j in [0]*4 + [1-end]*2 + [-end]]
        query, values = (-(1 << 653) - 17, 1), [{}]*6 + [{0: 1}]
    elif tag == "zero":
        keys, query, values = [(MAX,) * DIM], (-MAX,) * DIM, [{}]
    else:
        assert tag == "tiny"
        keys, query, values = [(0,)] * 2048, (0,), [{0: 1}] + [{}] * 2047
    return keys, query, values


def width(row):
    return max(x.bit_length() for x in row)


def writer(keys):
    """Enumerate every completed binary block, including discarded carry trees.

    A nonconstant block in these fixtures has at most four rows and
    contains every distinct key in the accepted sample. Each signature
    is one constant leaf, and no sample row can have both strict signs.
    """
    n = len(keys)
    builds = rows = entries = reads = inspections = 0
    for level in range(n.bit_length()):
        size = 1 << level
        for stop in range(size, n + 1, size):
            groups = Counter(keys[stop-size:stop])
            rows += size
            builds += 1
            if len(groups) == 1:
                reads += size + 1
            else:
                assert size <= 4 and 2 * max(groups.values()) <= size
                entries += len(groups)
                reads += 2 * size + len(groups)
                if (stop // size) % 2 and n - stop < size:
                    inspections += len(groups)
    visits = n.bit_length() + bin(n).count("1")
    return [n, max(map(width, keys)), builds, rows, builds + entries, entries, reads], visits, inspections


def school(a, b):
    return (1 + max(a.bit_length(), b.bit_length()))**2


@lru_cache(None)
def coefficient(j, p):
    """Reference coefficient and tariff, with exact factorial denominators."""
    a = (j + 1) * STEP
    cost = 16 * (max(a.bit_length(), 3*p + 540) + 2)**2
    if a >= 12*p * (1 << 266):
        return 0, cost
    k = (2*p).bit_length()
    b = p + k + 3
    x, den = a << (p + 3), 1 << 539
    floor = isqrt(x*x // den)

    def test(z):
        return school(z, z) + school(z*z, den) + school(z*z*den, x*x)

    cost += school(x, x) + test(floor) + school(floor, 1)
    # At each bit the accepted high prefix is known from the root.
    for bit in range(x.bit_length()):
        prefix = floor & ~((2 << bit) - 1)
        cost += school(prefix, 1 << bit) + test(prefix + (1 << bit))
    ceil = floor + (floor*floor*den < x*x)
    grid = 1 << b
    y = -Fraction(ceil, grid)
    partial = Fraction(1)
    for r in range(1, (b | 1) + 1):
        old_d = factorial(r - 1) << (b * (r - 1))
        old_n = int(partial * old_d)
        factor = r * grid
        cost += school(grid, r) + school(ceil**(r - 1), ceil) + school(old_d, factor)
        cost += school(old_n, factor) + school(old_n * factor, ceil**r)
        partial += y**r / factorial(r)
    denominator = factorial(b | 1) << (b * (b | 1))
    numerator = int(partial * denominator)
    cost += school(numerator, grid) + school(numerator * grid, denominator)
    lo = int(partial * grid)
    for _ in range(k):
        cost += school(lo, lo) + school(lo*lo, grid)
        lo = lo*lo // grid
    return lo >> (k + 3), cost + school(lo, 1 << (k + 3))


def word(z, total):
    """Round the exact magnitude in units of 2^-149, ties to even."""
    ticks = Fraction(abs(z) << 16, total)
    e = max(0, (ticks.numerator // ticks.denominator).bit_length() - 24)
    significand = round(ticks / (1 << e))
    rank = (e << 23) + significand
    assert rank <= 0x7f7f0000
    return rank + (1 << 31 if z < 0 and rank else 0)


def round_cost(z, total):
    """Only pricing uses the number of comparisons in the rank search."""
    lo, hi, steps = 0, 255 << 23, 0
    while hi - lo > 1:
        mid = (hi + lo) // 2
        e, f = divmod(mid, 1 << 23)
        ticks = ((1 << 23) + f) << (e - 1) if e else f
        if ticks * total <= abs(z) << 16:
            lo = mid
        else:
            hi = mid
        steps += 1
    width_bits = max(z.bit_length(), total.bit_length() + 133)
    return (12*steps + 30) * (width_bits + 302)**2 + school(total, ONE) + 32


def check(tag, head):
    label, h, peak = input().split()
    assert (label, int(h)) == (tag, head)
    history, diag, cuts, occupied, num, words = (json.loads(input()) for _ in range(6))
    keys, q, values = inputs(tag, head)
    n = len(keys)
    expected_history, visits, inspections = writer(keys)
    assert history == expected_history
    p = n.bit_length() + 24
    b = 7 + history[1] + width(q) if tag == "wide" else 529
    assert len(values) == n and all(len(k) == len(q) for k in keys)
    dots = [sum(x*y for x, y in zip(q, k)) for k in keys]
    top = max(dots)
    assert int(peak) == top
    # Recover the search path from the offset of the direct maximum.
    offset = top + (1 << b)
    probes = [((offset >> (i+1)) * 2 + 1) * (1 << i) - (1 << b)
              for i in range(b, -1, -1)]
    bins = [(top - a) // STEP for a in dots]
    count = min(96*p, max(bins) + 1)
    probes.extend(top - i*STEP + 1 for i in range(1, count + 1))
    assert cuts == probes
    frequency = Counter(j for j in bins if j < count)
    assert occupied == [[j, frequency[j], coefficient(j, p)[0]] for j in sorted(frequency)]
    c = [coefficient(j, p)[0] if j < count else 0 for j in bins]
    total = sum(c)
    assert total > 0
    numer = [sum(u * v.get(j, 0) for u, v in zip(c, values)) for j in range(DIM)]
    assert num == numer
    assert words == [word(z, total) for z in numer]
    if tag == "mid":
        assert words[:6] == [0x3f000000, 0x3f000002, 0xbf000002, 0, 0x7f7f0000, 0xff7f0000]
    if tag == "tiny":
        assert words[0] == 0x20
    if tag in ("wide", "zero"):
        assert not any(words)
    coef_fee = sum(coefficient(j, p)[1] for j in frequency)
    word_fee = sum(round_cost(z, total) for z in numer)
    frame = 4 * (b + n.bit_length() + p + 540) + 4096
    packet = 1024 * frame + 256 * 129**2 * 128 * (2*frame)**3
    control = 8 * (b + 2 + 96*p)**2 * packet
    local = control + 4096 * (coef_fee + word_fee)
    assert diag == [b, b+1, count, sum(frequency.values()), total, visits*len(cuts),
                    inspections*len(cuts), coef_fee, word_fee, local]
    return len(cuts)


def main():
    cases = [("six", 3), ("mid", 1), ("wide", 1), ("zero", 1), ("tiny", 1)]
    cuts = sum(check(tag, h) for tag, size in cases for h in range(size))
    tiny = json.loads(input())
    assert tiny == [word(z, 1 << 17) for z in (1, -1, 3, -3, 5, -5)]
    assert not sys.stdin.read().strip(), "unexpected trailing reader output"
    heads = sum(size for _, size in cases)
    print(f"Checked {heads} heads, {cuts} ordered cutoffs, {heads * DIM} words and "
          f"{len(tiny)} subnormal ties, including writer and arithmetic receipts.")


if __name__ == "__main__":
    main()
