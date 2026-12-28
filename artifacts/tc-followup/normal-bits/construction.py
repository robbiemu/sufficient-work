"""Exact normal-BF16 witness. Source and decoded scalars use units 2^-22."""

from bisect import bisect_right
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache


def dyadic(numerator, exponent):
    return numerator << (22 + exponent)


def power(exponent):
    return Fraction(2) ** exponent


def nearest(numerator, denominator):
    quotient, remainder = divmod(abs(numerator), denominator)
    quotient += 2 * remainder > denominator or (
        2 * remainder == denominator and quotient % 2 == 1
    )
    return -quotient if numerator < 0 else quotient


def encode(values, divisor):
    """Sparse vector, with zero implicit. Round the scale before the levels."""
    maximum = max(map(abs, values.values()), default=0)
    if not maximum:
        return dyadic(1, 0), {}
    binade = maximum.bit_length() - divisor.bit_length()
    if maximum < divisor << binade:
        binade -= 1
    # Raw scale is normal in the claimed family. The binary16 ulp is integral
    # in these units, including at our smallest permitted scale of 2^-12.
    unit = 1 << (binade - 10)
    scale = unit * nearest(maximum, divisor * unit)
    assert dyadic(1, -12) <= scale <= dyadic(1, 0)
    peak = 127 if divisor == 127 else 7
    codes = {}
    for i, value in values.items():
        code = nearest(value, scale)
        if divisor == 127:
            assert abs(code) <= peak
        if code:
            codes[i] = max(-peak, min(peak, code))
    return scale, codes


def bf16_in(values, low, high):
    for x in values.values():
        if x:
            significand_shift = max(0, abs(x).bit_length() - 8)
            assert x % (1 << significand_shift) == 0
            assert dyadic(1, low) <= abs(x) < dyadic(1, high)


# Each low digit has a separate public drive. A fine weight pair contributes
# one rounded-scale tick. A coarse weight is the midpoint of its two decodes.
@dataclass(frozen=True)
class Lane:
    kind: str
    exponent: int
    multiplier: int
    hidden_weight: int
    a_scale: int
    a_code_power: int
    x_tick: int
    drives: tuple


LANES = (
    Lane("fine", -9, 0, -19, -12, 0, -21, (10, 11, 12, 13)),
    Lane("fine", -9, 0, -12, -12, 0, -21, (14, 15, 16, 17)),
    Lane("fine", -5, 0, -19, -12, 0, -21, (18, 19)),
    Lane("coarse", -9, 2, -19, -12, 0, -21, (20,)),
    Lane("coarse", -9, 2, -12, -12, 0, -21, (21,)),
    Lane("coarse", -9, 2, -12, -5, 0, -21, (22,)),
    Lane("coarse", -9, 4, -12, -5, 6, -21, (23,)),
    Lane("coarse", -2, 4, -12, -5, 6, -21, (24,)),
    Lane("coarse", -2, 4, -5, -5, 6, -21, (25,)),
    Lane("coarse", -2, 4, 0, -5, 6, -19, (26,)),
    Lane("coarse", -2, 4, -2, -3, 6, -12, (27,)),
)

HIGH = range(28, 540)
OFFSET = 540
BIAS = tuple(range(2, 10)) + tuple(range(556, 584))
PRIVATE = 584
HIGH_DRIVES = ((2, dyadic(1, -1)), (4, dyadic(8, 0)), (512, dyadic(8, 0)),
               *((512, dyadic(63, -3)),) * 4, *((512, dyadic(127, -3)),) * 12)
FIELD_WEIGHTS = (90, 90, 76, 91)
COUNT_BIAS = (
    2 * 52 * 512 * Fraction(1776, 64) * 36 * Fraction(13, 128) * Fraction(127, 8)
)
XMAX = dyadic(255, -12)
POSITIVE = tuple(dyadic(m, e - 7) for e in range(-14, -4) for m in range(128, 256))
LEVELS = tuple(-x for x in reversed(POSITIVE)) + (0,) + POSITIVE
assert LEVELS[-1] == XMAX and max(b - a for a, b in zip(LEVELS, LEVELS[1:])) == dyadic(1, -12)

# Units of gain 2^-83 per unit of stored input 2^-22.
RATES = tuple(n * h * w << 37 for n, h in HIGH_DRIVES for w in FIELD_WEIGHTS)
SIZES = [1 << 77]
for rate in RATES:
    assert rate * dyadic(1, -12) <= SIZES[-1]
    SIZES.append(SIZES[-1] + 2 * XMAX * rate)
ALPHABET = SIZES[-1]


@lru_cache(None)
def shifts(rate):
    return tuple(rate * (x + XMAX) for x in LEVELS)


def unpack_word(word):
    """First 11 digits and 76 BF16 levels that fill one contiguous interval."""
    assert 0 <= word < ALPHABET
    values = [0] * len(RATES)
    for j in reversed(range(len(RATES))):
        possible = shifts(RATES[j])
        pos = bisect_right(possible, word) - 1
        values[j] = LEVELS[pos]
        word -= possible[pos]
        assert 0 <= word < SIZES[j]
    return word, values


def weight_rows(tile):
    """The actual 64 rows of a tile, compressed only when identical."""
    address = PRIVATE + 4 * tile
    rows = []
    for lane in LANES:
        e = lane.exponent
        if lane.kind == "fine":
            w = {0: dyadic(33, e - 5)}
            pair = [dyadic(1, e - 1), dyadic(17, e - 5)]
            w.update(zip(lane.drives, pair * (len(lane.drives) // 2), strict=True))
        else:
            w = {0: dyadic(7, e), lane.drives[0]: dyadic(15 * lane.multiplier, e - 4)}
        w[address] = dyadic(1, lane.hidden_weight)
        if lane.hidden_weight < -12:
            w[address] += dyadic(1, -12)
            w[address + 1] = -dyadic(1, -12)
        rows.append((1, w))

    for count, quarters in ((48, (7, 7, 6, 7)), (4, (6, 6, 4, 7))):
        w = dict.fromkeys(HIGH, dyadic(15, -4))
        w.update(dict.fromkeys(BIAS, dyadic(13, -7)))
        w[0] = dyadic(7, -2)
        for i, q in enumerate(quarters):
            w[address + i] = dyadic(q, -2)
        rows.append((count, w))
    if tile == 0:
        w = {0: dyadic(7, -2)}
        for i in HIGH:
            w[i] = dyadic(129, -7) if (i - HIGH.start) % 2 == 0 else -dyadic(1, 0)
        small = dyadic(1, -12)
        tiny = dyadic(1, -19)
        weights = [small + tiny, -small, -small - tiny, small]
        for e in (-12, -5, 0, 0):
            weights.extend([dyadic(1, e), -dyadic(1, e)])
        weights.extend([dyadic(1, 0)] * 4)
        w.update((OFFSET + i, value) for i, value in enumerate(weights))
        rows.append((1, w))
    else:
        rows.append((1, {}))
    assert sum(n for n, _ in rows) == 64
    for _, w in rows:
        bf16_in(w, -12, 1)
    return rows


def set_hidden(column, values, fields):
    for tile, value in enumerate(values):
        for j in range(fields):
            column[PRIVATE + 4 * tile + j] = value


def set_root(column, root):
    """Make the last row's exact target root * 2^-40 in a selected column."""
    assert 0 <= root < 1 << 45
    center = 63 << 38
    step = 257 << 28
    count = max(-256, min(256, (root - center) // step))
    residual = root - center - count * step
    assert 0 <= residual < 1 << 38
    displacement = dyadic(1 if count >= 0 else -1, -5)
    for i in range(abs(count)):
        a = HIGH.start + 2 * i
        column[a] += displacement
        column[a + 1] -= displacement
    extras = []
    for j, e in enumerate((-21, -21, -21, -19, -12)):
        digit = (residual >> (7 * j)) & 127
        base = dyadic(128, e)
        variable = dyadic(128 + digit, e)
        extras.extend([variable, variable, base, base] if j == 0 else [variable, base])
    extras.extend([dyadic(residual >> 35, -7)] * 4)
    column.update((OFFSET + i, x) for i, x in enumerate(extras))


def activation_columns(words, task, roots):
    assert all(0 <= x < ALPHABET for x in words) and task in (0, 1) and len(roots) == 4
    unpacked = [unpack_word(w) for w in words]
    columns = []
    for j, lane in enumerate(LANES):
        values = [dyadic(128 + ((lo >> (7 * j)) & 127), lane.x_tick) for lo, _ in unpacked]
        if j < 2:
            first = {1: dyadic(238, -12)}
            first.update(dict.fromkeys(lane.drives[:2], dyadic(238, -12)))
            set_hidden(first, values, 2)
            second = {1: dyadic(127, -12)}
            second.update(dict.fromkeys(lane.drives[:2], dyadic(127, -12)))
            second.update(dict.fromkeys(lane.drives[2:], dyadic(111, -12)))
            set_hidden(second, [-x for x in values], 2)
            columns.extend([first, second])
        else:
            col = {1: dyadic(127, lane.a_scale)}
            col.update(dict.fromkeys(lane.drives, dyadic(1, lane.a_scale + lane.a_code_power)))
            set_hidden(col, values, 2)
            columns.append(col)

    for c, (active, drive) in enumerate(HIGH_DRIVES):
        col = {1: dyadic(127, -3)}
        col.update(dict.fromkeys(HIGH[:active], drive))
        for tile, (_, fields) in enumerate(unpacked):
            for j in range(4):
                col[PRIVATE + 4 * tile + j] = fields[4 * c + j]
        if c >= 3:
            col.update(dict.fromkeys(BIAS, dyadic(127 if task == 0 else -127, -3)))
        if 3 <= c < 7:
            set_root(col, roots[c - 3])
        columns.append(col)
    assert len(columns) == 32
    for col in columns:
        bf16_in(col, -14, 4)
    return columns


def common_constant():
    answer = sum(128 * power(-83 + 7 * j) for j in range(11))
    for lane in LANES[:2]:
        w = 33 * power(lane.exponent - 5)
        dw = power(lane.exponent - 13)
        a = 238 * power(-12)
        da = power(-22)
        answer += dw * (a + da) * (-2 * w * da - dw * (a + da)) - (dw * a) ** 2
    answer -= power(-60)
    return answer - sum(RATES) * XMAX * power(-83)


def gain(word, task):
    base = COUNT_BIAS if task == 0 else -COUNT_BIAS
    return common_constant() + base + word * power(-83)


def read_gain(value, task):
    word = (value - gain(0, task)) / power(-83)
    assert word.denominator == 1 and 0 <= word < ALPHABET
    return int(word)
