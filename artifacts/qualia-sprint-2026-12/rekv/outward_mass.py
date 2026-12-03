"""Directed fixed-point mass and count floor on a five-level BF16 key alphabet."""

from dataclasses import dataclass
from itertools import accumulate
import struct


UNIT = 1 << 32
PAGE_ROWS = 32
EXP_TERMS = 20
KEY_LEVEL = {0xC000: -2, 0xBF80: -1, 0: 0, 0x8000: 0, 0x3F80: 1, 0x4000: 2}
SIDECAR = struct.Struct("<Bb")
UNSUPPORTED = SIDECAR.pack(255, 0)
# For each key level, accumulate the first moment, second moment and edge imbalance.
CONTRIBUTIONS = ((-2, 4, -1), (-1, 1, 0), (0, 0, 0), (1, 1, 0), (2, 4, 1))


def ceil_div(n, d):
    return -((-n) // d)


@dataclass(frozen=True, slots=True)
class Bounds:
    lo: int
    hi: int

    def __post_init__(self):
        if not -(1 << 63) <= self.lo <= self.hi < (1 << 63):
            raise OverflowError("invalid signed 64-bit fixed-point interval")

    def __add__(self, other):
        return Bounds(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Bounds(self.lo - other.hi, self.hi - other.lo)

    def times_int(self, factor):
        if factor >= 0:
            return Bounds(self.lo * factor, self.hi * factor)
        return Bounds(self.hi * factor, self.lo * factor)

    def divide_int(self, divisor):
        return Bounds(self.lo // divisor, ceil_div(self.hi, divisor))

    def square_positive(self):
        return Bounds(self.lo * self.lo // UNIT, ceil_div(self.hi * self.hi, UNIT))

    def reciprocal_positive(self):
        return Bounds(UNIT * UNIT // self.hi, ceil_div(UNIT * UNIT, self.lo))


ZERO = Bounds(0, 0)
ONE = Bounds(UNIT, UNIT)


def exp_unit(score):
    """Enclose exp(score), with 0 <= score <= 1, in units of 2^-32."""
    if not 0 <= score.lo <= score.hi <= UNIT:
        raise ValueError("Taylor input outside [0,1]")
    term = partial = ONE
    for degree in range(1, EXP_TERMS + 2):
        divisor = degree * UNIT
        term = Bounds(term.lo * score.lo // divisor,
                      ceil_div(term.hi * score.hi, divisor))
        if degree <= EXP_TERMS:
            partial += term
    # Ratios after the first omitted term are <= 1/(EXP_TERMS+2) <= 1/2.
    return Bounds(partial.lo, partial.hi + 2 * term.hi)


def weights_for_bf16(query_code):
    """Read the exact dyadic BF16 input and build the five shifted row weights."""
    if not 0 <= query_code <= 0xFFFF:
        raise ValueError("the query must be one BF16 word")
    magnitude = query_code & 0x7FFF
    if magnitude > 0x3F80:
        raise ValueError("unsupported scalar query")
    exponent = magnitude >> 7
    significand = (magnitude & 127) + (128 if exponent else 0)
    # BF16 has bias 127 and seven fractional bits. UNIT contributes 32 bits.
    shift = max(exponent, 1) - 127 - 7 + 32
    if shift < 0:
        lower, rem = divmod(significand, 1 << -shift)
        score = Bounds(lower, lower + bool(rem))
    else:
        scaled = significand << shift
        score = Bounds(scaled, scaled)
    forward = exp_unit(score)
    backward = forward.reciprocal_positive()
    if query_code & 0x8000:
        forward, backward = backward, forward
    return (backward.square_positive(), backward, ONE, forward, forward.square_positive())


def seal(raw_keys):
    """Scan the original little-endian BF16 keys. Return the sidecar and word reads."""
    if len(raw_keys) % 2 or not 0 < len(raw_keys) <= 2 * PAGE_ROWS:
        raise ValueError("the page must have one through 32 complete BF16 words")
    first = second = edge = 0
    for count, (word,) in enumerate(struct.iter_unpack("<H", raw_keys), start=1):
        key = KEY_LEVEL.get(word)
        if key is None:
            return UNSUPPORTED, count
        k, square, sign = CONTRIBUTIONS[key + 2]
        first += k
        second += square
        edge += sign
    if first != 0:
        return UNSUPPORTED, count
    return SIDECAR.pack(second, edge), count


def coefficients(weights):
    neg_two, neg_one, _, pos_one, pos_two = weights
    # For exp(q k), the quadratic majorizes the even part on |k| in {0,1,2}.
    # The odd cubic interpolates the odd part there. Its k^3 coefficient is odd/6.
    quadratic = (pos_two + neg_two - ONE.times_int(2)).divide_int(8)
    odd = (pos_two - neg_two).divide_int(2) - (pos_one - neg_one)
    return quadratic, odd


def closed_margin(weights, rows, max_abs):
    """Eq. 4 margin since the exact centroid logit and the common shift are zero."""
    if not 0 < rows <= PAGE_ROWS or not 0 <= max_abs <= 2:
        raise ValueError("base header outside the restricted key domain")
    cosh = (weights[2 - max_abs] + weights[2 + max_abs]).divide_int(2)
    margin = (cosh - ONE).times_int(rows)
    return Bounds(max(0, margin.lo), margin.hi)


def mass_upper(packed, rows, terms):
    """Read only the packed metadata and bound exact mass without scoring rows."""
    if not 0 < rows <= PAGE_ROWS:
        raise ValueError("the base header must contain one through 32 rows")
    square, edge = SIDECAR.unpack(packed)
    if square == 255:
        return None
    if square > 4 * rows or 3 * abs(edge) > rows:
        raise ValueError("sidecar violates page bounds")
    quadratic, odd = terms
    contraction = ONE.times_int(rows) + quadratic.times_int(square) + odd.times_int(edge)
    return contraction.hi


def gain_upper(mass_hi, rows, margin):
    if mass_hi is None:
        return margin.hi
    gain = mass_hi - rows * UNIT  # the centroid mass equals the exact count
    if gain < 0:
        raise ArithmeticError("a mass enclosure must dominate the Jensen lower bound")
    return min(gain, margin.hi)


def count_floor(z0_hi, margins, distortions, gains_hi):
    """Return the downward Eq. 4 lower endpoints for k=0,...,P opens."""
    if z0_hi <= 0 or len(margins) != len(distortions) or len(margins) != len(gains_hi):
        raise ValueError("positive mass and equally sized page planes are required")
    if any(g < 0 for g in gains_hi):
        raise ValueError("gain upper endpoints must be nonnegative")
    zs = accumulate(sorted(gains_hi, reverse=True), initial=z0_hi)
    ms = list(accumulate(sorted(max(0, x.lo) for x in margins), initial=0))
    ds = list(accumulate(sorted(max(0, x.lo) for x in distortions), initial=0))
    result = []
    for z, m, d in zip(zs, reversed(ms), reversed(ds), strict=True):
        # Check storage bounds; the products before each division use wider integers.
        Bounds(z + m, z + m)
        Bounds(d, d)
        lo = (2 * m * UNIT) // (z + m) + (2 * d * UNIT) // z
        result.append(Bounds(lo, lo).lo)
    return result
