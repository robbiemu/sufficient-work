"""Exact reconstruction of the W4A8 example in PR 22, second review, §3."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import pairwise, product


WIDTH = 17
TILES = 11
ZERO = (F(0),) * WIDTH
UNIT = F(1, 2**24)
SOURCES = (
    ("I", (6,) + (8,) * 8 + (9, 12), (0, 0, 0), 1),
    ("II", (6, 6, 8, 8) + (9,) * 7, (1, 1, 2), 2),
)


def vector(entries):
    return tuple(entries.get(i, F(0)) for i in range(WIDTH))


def weight_tiles():
    tiles = []
    for i in range(TILES):
        rows = [vector({0: F(7, 4), 1: F(15, 32), 3 + i: F(1, 16)})]
        if i == 0:
            rows += [vector({0: F(7, 4), 14 + j: F(1, 16)}) for j in range(3)]
        tiles.append(rows + [ZERO] * (64 - len(rows)))
    return tiles


def activation_batch(v, s, sign):
    active = (F(0), F(1, 8), F(127, 8))
    active += tuple(sign * F(x, 256) for x in v) + tuple(F(x, 256) for x in s)
    return [active] + [ZERO] * 31


def quantum(x, fraction_bits, min_exponent):
    """Spacing at positive x, including the subnormal interval."""
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if x < F(2) ** exponent:
        exponent -= 1
    return F(2) ** max(min_exponent, exponent - fraction_bits)


@cache
def encode(values, divisor, limit):
    for x in map(abs, values):
        assert x == 0 or (x <= 255 * 2**120 and (x / quantum(x, 7, -133)).denominator == 1)
    maximum = max(map(abs, values))
    if maximum == 0:
        return F(1), (0,) * len(values)
    # Both clamp endpoints are binary16 values, so clamping can precede rounding.
    raw = min(F(65504), max(UNIT, maximum / divisor))
    step = quantum(raw, 10, -24)
    scale = round(raw / step) * step
    codes = tuple(max(-limit, min(limit, round(x / scale))) for x in values)
    return scale, codes


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def tile_loss(rows, columns, divisor):
    total = F(0)
    for row, n in Counter(rows).items():
        wscale, wcode = encode(row, divisor, 7)
        for column, k in Counter(columns).items():
            xscale, xcode = encode(column, 127, 127)
            error = dot(row, column) - wscale * xscale * dot(wcode, xcode)
            total += n * k * error**2
    units = total / UNIT
    assert units.denominator == 1
    return units.numerator


def check_source(tiles, name, v, s, expected_count):
    batches = [activation_batch(v, s, sign) for sign in (1, -1)]
    banks = [[encode(col, 127, 127) for col in batch] for batch in batches]
    expected_codes = (0, 1, 127) + (0,) * 14
    assert banks[0] == banks[1] == [(F(1, 8), expected_codes)] + [(F(1), (0,) * WIDTH)] * 31

    # Frobenius squares add across the 11 disjoint row tiles.
    losses = [[tuple(tile_loss(rows, b, d) for b in batches) for d in (8, 7)] for rows in tiles]
    masks = {}
    sums_by_count = [[] for _ in range(TILES + 1)]
    for mask in product((0, 1), repeat=TILES):
        chosen = [alternatives[bit] for alternatives, bit in zip(losses, mask, strict=True)]
        pair = tuple(map(sum, zip(*chosen, strict=True)))
        masks[mask] = pair
        t = dot(mask, v)
        assert pair == (6501 - 64 * t, 677 + 64 * t)
        sums_by_count[sum(mask)].append(t)
    distinct = set(masks.values())
    gaps = [min(larger) - max(smaller) for smaller, larger in pairwise(sums_by_count)]
    assert min(gaps) == 1
    assert len(masks) == 2048 and len(distinct) == 72
    assert min(second for first, second in distinct) == 677
    assert min(first for first, second in distinct if second < 1445) == 5925
    optimum = min(first for first, second in distinct if second <= 1445)
    counts = {sum(mask) for mask, (first, second) in masks.items() if first == optimum and second <= 1445}
    assert (optimum, counts) == (5733, {expected_count})
    print(f"Source {name}: {len(masks)} masks, {len(distinct)} loss pairs, minimum count gap {min(gaps)} in t.")
    print(f"  At B=1445: first loss {optimum}, every optimal mask has {expected_count} switch(es).")
    return distinct


def check_rounding_example():
    gains, costs = (7, 10, 10, 13), (1, 1, 2, 100)
    g = len(gains)
    mean = F(sum(gains), g)
    assert sum(abs(x - mean) for x in gains) < mean
    assert all(F(g, 4) * (max(z) - min(z)) >= F(sum(z), 2 * g) for z in (gains, costs))
    choices = [(dot(m, costs), dot(m, gains), sum(m)) for m in product((0, 1), repeat=g)]
    thresholds = {}
    for budget in sorted({cost for cost, _, _ in choices}):
        best = max(gain for cost, gain, _ in choices if cost <= budget)
        count = round(best / mean)
        assert {j for cost, gain, j in choices if gain == best and cost <= budget} == {count}
        thresholds.setdefault(count, (budget, best))
    first = [thresholds[j] for j in range(g + 1)]
    pairs = [(b1 - b0, a1 - a0) for (b0, a0), (b1, a1) in pairwise(first)]
    assert pairs == [(1, 10), (1, 7), (2, 10), (100, 13)]
    print(f"Deviation example: first-affordable (cost, gain) differences {pairs}.")


if __name__ == "__main__":
    tiles = weight_tiles()
    pairs_i, pairs_ii = [check_source(tiles, *source) for source in SOURCES]
    assert pairs_i == pairs_ii
    print("Both sources have identical attainable loss pairs. The first feasible ceiling is 677.")
    print("Immediately below 1445 the optimal first loss is 5925. All losses use units of 2^-24.")
    check_rounding_example()
