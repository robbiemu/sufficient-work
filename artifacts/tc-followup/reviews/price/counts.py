"""Integer counts for repeated exact budget queries on the fixed public banks."""

from fractions import Fraction as F
from functools import cache
from math import factorial, prod


G = 76
TICKS = 1 << 83
LOSS_TICKS = 1 << 80
RHO = F(15, 16)
BIAS = F(36 * 13 * 127, 1024)
SLOPES = tuple(2 * F(n, 8) * h * w
               for n, h in [(2, F(1, 2)), (4, 8), (512, 8)]
               + [(512, F(63, 8))] * 4 + [(512, F(127, 8))] * 12
               for w in (90, 90, 76, 91))
STEP = F(195, 8)


def whole(value):
    assert value.denominator == 1
    return int(value)


def bits(count):
    return (count - 1).bit_length()


def alphabet(peak):
    count = 1 << 77
    for slope in SLOPES:
        assert slope * TICKS / 4096 <= count
        count += whole(2 * peak * slope * TICKS)
    return count


def shells(n, step, distinct):
    def size(side):
        return prod(range(side - G + 1, side + 1)) if distinct else side ** G

    return size(n) - size(n - step)


def published_counts():
    m = alphabet(F(255, 4096))
    step = 1560 * TICKS
    u = m ** G + 512 * shells(m, step, False)
    d = prod(range(m - G + 1, m + 1)) + 512 * shells(m, step, True)
    a = (1 << 90) + whole(LOSS_TICKS * 52 * G * (512 * RHO * F(255, 4096)) ** 2 * F(21, 16))
    assert d % factorial(G) == 0
    return bits(a*a*u*d), bits(a*d), bits(a*a*d*(d // factorial(G)))


def starting_interval():
    # Counts are in units 2^-80. Each new column has nonnegative initial regular
    # targets. Its squared-target increment at the positive endpoint supplies
    # at least the displayed quadratic term, independently of the gain words.
    count = 1 << 72
    strengths = [(32, F(255, 1 << 21), F(1, 1 << 14), F(7, 2) * F(255, 1 << 21))]
    strengths += [(512, *strengths[0][1:])] * 2
    strengths += [(512, F(255, 1 << 14), F(1, 1 << 14), F(7, 2) * F(255, 1 << 19))] * 5
    strengths += [(512, F(255, 1 << 12), F(1, 1 << 12), F(7, 2) * F(255, 1 << 12))]
    for n, peak, max_gap, initial in strengths:
        high = initial + n * RHO * peak
        offset = n * F(129, 128) * peak
        jump = 2 * max_gap * (52 * G * high * RHO + offset * F(129, 128))
        assert LOSS_TICKS * jump <= count
        count += whole(LOSS_TICKS * 52 * G * (n * RHO * peak) ** 2)
    return count


def neutral_interval():
    first = starting_interval()
    # Increments between two consecutive states use at most 128, 125 and one
    # raw coordinate of magnitude 1/16 in columns 13, 14 and 15, respectively.
    private = F(7, 16)
    upper = [private + RHO * F(n, 16) for n in (480, 497, 512)]
    steps = [RHO * F(n, 16) for n in (128, 125, 1)]
    assert 52 * G * 2 * sum(u*d for u, d in zip(upper, steps)) * LOSS_TICKS <= first
    # Of the two symmetric endpoints at least one gains the sum of squares.
    add = 52 * G * sum((RHO * F(n, 16))**2 for n in (480, 497, 4))
    count = first + whole(add * LOSS_TICKS)
    # Exchanging 63 units in column 15 against 32 in each biased column.
    exchange_jump = 52 * G * 2 * (
        (30 + private) * RHO * F(63, 16)
        + 4 * (BIAS + 15 + private) * RHO)
    assert exchange_jump * LOSS_TICKS <= count
    return count


def balanced(total):
    q, r = divmod(total, 4)
    return tuple([q + 1] * r + [q] * (4 - r))


def ceil_div(a, b):
    return -((-a) // b)


def feasible_extremes(k):
    # All q solving 128*q + 63*b = k while -508 <= q <= 508, |b| <= 2048.
    first = max(-508, ceil_div(k - 63 * 2048, 128))
    last = min(508, (k + 63 * 2048) // 128)
    residue = (32 * k) % 63
    first += (residue - first) % 63
    last -= (last - residue) % 63
    return first, last


def exchange_widths(k, first, last):
    # Each field below uses units 2^-10 of a true scalar target. All rows of
    # the two regular types use these same shared changes. The private term in
    # an individual row has magnitude at most 7/16, hence at most 448 units.
    bf = (k - 128 * first) // 63
    bl = (k - 128 * last) // 63
    assert -2048 <= bl <= bf <= 2048 and (bf - bl) % 128 == 0
    big_change = 60 * (last - first)
    four_changes = 30 * (bl - bf)
    # Balanced splits of two totals separated by a multiple of four have the
    # same remainders. Thus their squared-sum difference is (bl^2-bf^2)/4.
    squares = 3600 * (last**2 - first**2) + 225 * (bl**2 - bf**2)
    bias = 2 * 59436 * four_changes
    uncertainty = 2 * 448 * (abs(big_change) + abs(four_changes))
    return [max(0, abs(squares + sign * bias) - uncertainty) * 52 * G * (1 << 60)
            for sign in (1, -1)]


def expanded_counts():
    m = alphabet(F(1, 16))
    seed = neutral_interval()
    extent = 128 * 508 + 63 * 2048
    stride = whole(STEP * TICKS)
    first_cube = (m ** G, prod(range(m - G + 1, m + 1)))

    @cache
    def next_faces(gap):
        return tuple(shells(m, gap * stride, distinct) for distinct in (False, True))

    # Sum little baseline counts by the size of the gap, then multiply the
    # large face cardinality once per gap.
    totals = [{}, {}]
    last_k = None
    shifts = 0
    for k in range(-extent, extent + 1):
        low, high = feasible_extremes(k)
        if low > high:
            continue
        widths = exchange_widths(k, low, high)
        gap = None if last_k is None else k - last_k
        for t, w in enumerate(widths):
            totals[t][gap] = totals[t].get(gap, 0) + seed + w
        last_k = k
        shifts += 1
    counts = [sum(n * (first_cube[t] if gap is None else next_faces(gap)[t])
                  for gap, n in row.items()) for t, row in enumerate(totals)]
    # Append shifts on either end. Each of 12 final columns has a zero-coded
    # weight anchor with regular-row weight 7/4 and decoded difference 1016.
    # Moving it through 0, 1/4096, ..., 1/16 gives 256 equal increments.
    tail_step = whole(TICKS * 2 * 52 * 1016 * F(7, 4) / 4096)
    for t in range(2):
        counts[t] += 2 * 12 * 256 * seed * shells(m, tail_step, t == 1)
    return counts, shifts + 2 * 12 * 256


def main():
    print("Published priced and ordered family widths", *published_counts())
    print("Private gain sites with midpoint ties", alphabet(F(1, 16)))
    print("Offset sites after low columns", starting_interval())
    print("Offset sites after compensated early columns", neutral_interval())
    counts, shifts = expanded_counts()
    print("Achieved public shift values", shifts)
    count = prod(counts)
    assert (1 << 15927) < count <= (1 << 15928)
    print("Two-task priced lower bound", bits(count))
    print("Lower count over 2^15927, millionths rounded down", (10**6 * count) >> 15927)


if __name__ == "__main__":
    main()
