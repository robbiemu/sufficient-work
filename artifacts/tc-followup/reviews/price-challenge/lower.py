"""Check the reachable loss intervals and count shifts directly from signed prefixes."""

from array import array
from collections import defaultdict
from functools import cache
from math import prod
import sys

from capacity import BF, G, PRICE, UNIT, bank, code_at, construction, dot, rows


GAIN_TICK = 32
LOSS_TICK = 256
PIXEL = UNIT * UNIT
HIGH = construction.HIGH
OWN = construction.PRIVATE
REGULAR = 52 * G


def integral(a, b):
    quotient, remainder = divmod(a, b)
    assert remainder == 0
    return quotient


def column_data(task):
    result = []
    for sa, x in bank(task):
        deltas, own = [], [0] * 4
        for mult, w, (s7, w7), (s8, w8) in rows(0):
            d = sa * (s7 * dot(w7, x) - s8 * dot(w8, x))
            deltas.append(d)
            for j in range(4):
                own[j] += 2 * mult * d * w.get(OWN + j, 0)
        assert deltas[-1] == 0 and deltas[-2] == deltas[-3]
        result.append((deltas[-2], own))
    return result


def private_words(data):
    rates = []
    for j, lane in enumerate(construction.LANES):
        if j < 2:
            coeff = sum(data[2*j][1][:2]) - sum(data[2*j + 1][1][:2])
        else:
            coeff = sum(data[j + 2][1][:2])
        rate = integral(coeff * (1 << (22 + lane.x_tick)), GAIN_TICK)
        rates.append(rate)
    assert rates == [1 << (7*j) for j in range(11)]
    count = 1 << 77
    peak = UNIT // 16
    levels = [0, *(v for v in BF if v <= peak)]
    gap = max(v - u for u, v in zip(levels, levels[1:]))
    assert gap == UNIT // 4096 and levels[-1] == peak
    for c in range(13, 32):
        sa = bank(0)[c][0]
        assert all(code_at(sign*v, sa, 127) == 0 for sign in (-1, 1) for v in levels)
        for coeff in data[c][1]:
            slope = integral(coeff, GAIN_TICK)
            assert 0 < slope * gap <= count
            count += 2 * peak * slope
    return count


def roots():
    regular = rows(0)[:-1]
    special = rows(0)[-1][1]
    for j in range(28, 540, 2):
        assert all(w.get(j, 0) == w.get(j + 1, 0) for _, w, _, _ in regular)
        assert (special[j], special[j + 1]) == (129 * UNIT // 128, -UNIT)
    assert all(not any(j in w for j in range(540, 556)) for _, w, _, _ in regular)
    w = [special[j] for j in range(540, 556)]
    assert w[0] + w[1] == -w[2] - w[3]
    assert all(w[j] == -w[j + 1] for j in (4, 6, 8, 10)) and w[12:] == [UNIT] * 4
    first = [w[0] + w[1], w[4], w[6], w[8], w[10]]
    fine = 1
    for coeff in first:
        rate = integral(2 * coeff, 16)
        assert rate <= fine
        fine += 127 * rate
    assert fine == (1 << 21) + 2 * 127 * (1 << 19)
    levels = [0, *(m * 2 for m in range(128, 256))]
    for c in range(4):
        sa = bank(0)[c][0]
        assert all(2*v < sa for v in levels)
    drive = [integral((special[28] - special[29]) * v, 16) for v in levels]
    assert max(v - u for u, v in zip(drive, drive[1:])) <= fine
    assert fine + 256 * drive[-1] >= (1 << 36)
    # The separate correction uses five 7-bit fields and a final 3-bit field.
    for j, (coeff, step) in enumerate(zip(first, (2, 2, 2, 8, 1024), strict=True)):
        assert integral(coeff * step, 16) == (1 << (7*j))
        assert all(m * step in BF and 2*m*step < UNIT // 8 for m in range(128, 256))
    assert integral(sum(w[12:]) * (UNIT // 128), 16) == (1 << 35)
    assert all(v * (UNIT // 128) in BF for v in range(1, 8))
    prefix_weight = 0
    largest = 0
    for j in HIGH:
        prefix_weight += special[j]
        largest = max(largest, prefix_weight)
    assert largest == 3 * UNIT and largest * (UNIT // 16) < PIXEL // 4
    return 1 << 72


def early_sites(seed):
    rho = rows(0)[-2][1][28]
    special = rows(0)[-1][1][28]
    for c in range(4, 13):
        n = 32 if c == 4 else 512
        peak = 255 * (2 if c <= 6 else 256 if c <= 11 else 1024)
        levels = [0, *(x for x in BF if x <= peak)]
        assert levels[-1] == peak and code_at(peak, bank(0)[c][0], 127) == 0
        gap = max(b-a for a, b in zip(levels, levels[1:]))
        hidden_max = 255 * (1 << (22 + construction.LANES[c - 2].x_tick))
        y0 = max((w[OWN] + w[OWN + 1]) * hidden_max for _, w, _, _ in rows(0)[-3:-1])
        shared_target = n * rho * peak
        jump = 2 * gap * (REGULAR * rho * (y0 + shared_target) + special**2 * n * peak)
        assert jump <= seed * LOSS_TICK
        seed += integral(REGULAR * shared_target**2, LOSS_TICK)
    return seed


def compensated_sites(early, data):
    rho = rows(0)[-2][1][28]
    private = 7 * PIXEL // 16
    assert all(sum(w[OWN + j] for j in range(4)) * (UNIT // 16) <= private
               for _, w, _, _ in rows(0)[-3:-1])
    for c, base, step, code in ((13, 0, UNIT // 16, 0), (14, 0, UNIT // 16, 0),
                                (15, 8 * UNIT, UNIT // 16, 64),
                                (16, 63 * UNIT // 8, UNIT // 32, 63)):
        for sign in (-1, 1):
            v = base + sign * step
            assert abs(v) in BF and code_at(v, bank(0)[c][0], 127) == code
    coeffs = [data[c][0] for c in (13, 14, 15)]
    for q in range(-508, 509):
        for sign in (-1, 1):
            old = (0, 0, q * rho * (UNIT // 16))
            for d, n13 in enumerate((128, 256, 384, 480), 1):
                n14 = integral(4096*d - n13, 32)
                lengths = (sign * n13, sign * n14, q - sign*d)
                assert all(abs(x) <= bound for x, bound in zip(lengths, (510, 508, 512)))
                new = [v * rho * (UNIT // 16) for v in lengths]
                assert sum(dif * (b-a) for dif, a, b in zip(coeffs, old, new)) == 0
                jump = REGULAR * sum(abs(b-a) * (abs(a+b) + 2*private) for a, b in zip(old, new))
                assert jump <= early * LOSS_TICK
                old = new
    extra = REGULAR * sum((n * rho * (UNIT // 16)) ** 2 for n in (480, 497, 4))
    return early + integral(extra, LOSS_TICK)


def split_fields(q, b):
    quotient, remainder = divmod(b, 4)
    return (60*q, *((quotient + (i < remainder)) * 30 for i in range(4)))


def shift_counts(side, seed, data):
    rho = rows(0)[-2][1][28]
    big, small, tail_step = (integral(2 * 52 * data[c][0] * w * d * 4096, (1 << 88))
                             for c, w, d in ((15, rho, UNIT // 16), (16, rho, UNIT // 32),
                                             (20, rows(0)[-2][1][0], UNIT // 4096)))
    stride = integral(big, 128)
    assert 63 * stride == small and tail_step == 184912
    assert all(x * (UNIT // 4096) in BF for x in range(1, 257))
    # Signed terms use target units of 2^-10. Consecutive q differ by 63.
    bias = 36 * 13 * 127
    jump = 2 * REGULAR * ((30*1024+448)*60*63 + 4*(15*1024+bias+448)*30*32)
    assert (jump << 60) < seed
    extent = 128 * 508 + 63 * 2048
    absent = 32767
    first = array('h', [absent]) * (2 * extent + 1)
    last = array('h', [absent]) * len(first)
    for q in range(-508, 509):
        start = extent + 128*q - 63*2048
        for i in range(start, start + 4096*63 + 1, 63):
            if first[i] == absent:
                first[i] = q
            last[i] = q
    widths = defaultdict(lambda: [0, 0])
    previous = None

    def visit(shift, increments=(0, 0)):
        nonlocal previous
        gap = None if previous is None else (shift - previous) << 71
        assert gap is None or 0 < gap < side - G
        for task, extra in enumerate(increments):
            widths[gap][task] += seed + extra
        previous = shift

    for tail in range(-3072, 0):
        visit(-extent * stride + tail * tail_step)
    core = pairs = 0
    for i, (q0, q1) in enumerate(zip(first, last, strict=True)):
        if q0 == absent:
            continue
        core += 1
        pairs += 1 + integral(q1 - q0, 63)
        k = i - extent
        q0_fields = split_fields(q0, integral(k - 128*q0, 63))
        q1_fields = split_fields(q1, integral(k - 128*q1, 63))
        changes = [b-a for a, b in zip(q0_fields, q1_fields)]
        assert all(abs(v) <= 15*1024 for v in q0_fields[1:] + q1_fields[1:])
        squares = sum((b-a)*(b+a) for a, b in zip(q0_fields, q1_fields))
        shifts = 2 * bias * sum(changes[1:])
        uncertain = 2 * 448 * sum(map(abs, changes))
        increments = [max(0, abs(squares+sign*shifts) - uncertain) * REGULAR << 60
                      for sign in (1, -1)]
        visit(k * stride, increments)
    for tail in range(1, 3073):
        visit(extent * stride + tail * tail_step)
    assert pairs == 1017 * 4097 and first[0] == last[0] and first[-1] == last[-1]

    @cache
    def cube(n, task):
        return n ** G if task == 0 else prod(n - i for i in range(G))

    totals = [0, 0]
    with_ties = 0
    for gap, counts in widths.items():
        for task in (0, 1):
            shell = cube(side, task) - (0 if gap is None else cube(side-gap, task))
            totals[task] += shell * counts[task]
            if task == 0:
                with_ties += shell * counts[1]
    assert with_ties > totals[1]
    return totals[0] * totals[1], totals[0] * with_ties, core, pairs


def main():
    data = column_data(0)
    assert data == column_data(1)
    side = private_words(data)
    early = early_sites(roots())
    seed = compensated_sites(early, data)
    count, tied_count, core, pairs = shift_counts(side, seed, data)
    ppm = (count * 10**6) // (1 << 15927)
    assert ppm == 1013822 and count > (1 << 15927)
    sys.path.insert(0, str(PRICE))
    import counts
    original, shifts = counts.expanded_counts()
    assert prod(original) == count and shifts == core + 6144
    print("Private gain sites, early loss sites, compensated loss sites", side, early, seed)
    print("Enumerated prefix pairs, core shifts, tail shifts", pairs, core, 6144)
    print("Lower count relative to 2^15927, millionths rounded down", ppm)
    assert count < tied_count and (count-1).bit_length() == (tied_count-1).bit_length() == 15928
    print("Both lower counts have bit width", (tied_count-1).bit_length())


if __name__ == "__main__":
    main()
