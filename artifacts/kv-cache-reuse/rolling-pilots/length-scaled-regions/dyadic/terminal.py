"""Shared-mark terminal issuance and deterministic dense completion on original BF16."""
from fractions import Fraction
from math import isqrt, lcm

import numpy as np

from inputs import decode, iv, prior


HEADS, WIDTH = 4, 128
K = 1 << 23
RHO_DEN = 1024
TERMINAL_FAILURE = Fraction(10004, K)
TERMINAL_RMS_UPPER = Fraction(468, 10000)
DENSE_RMS_UPPER = Fraction(541, 100000)
BF16_UNIT_DEN = 1 << 133
DOT_UNIT_DEN = BF16_UNIT_DEN**2
MAX_BF16_FP32 = 0x7F7F0000


def _fp32_units(rank):
    """Positive FP32 word in units of 2^-149."""
    exponent, fraction = divmod(rank, 1 << 23)
    return ((1 << 23 | fraction) << (exponent - 1)) if exponent else fraction


def fp32_word(numerator, denominator):
    """Nearest FP32 word to an exact ratio in the BF16 box, even ties, canonical +0."""
    if denominator <= 0:
        raise ValueError("the denominator must be positive")
    target = abs(numerator) << 149
    low, high = 0, MAX_BF16_FP32
    if target > denominator * _fp32_units(high):
        raise ValueError("the exact coordinate exceeds the finite BF16 box")
    while low < high:
        middle = (low + high + 1) // 2
        if _fp32_units(middle) * denominator <= target:
            low = middle
        else:
            high = middle - 1
    if low < MAX_BF16_FP32:
        midpoint_twice = denominator * (_fp32_units(low) + _fp32_units(low + 1))
        if 2 * target > midpoint_twice or (2 * target == midpoint_twice and low & 1):
            low += 1
    return low | (1 << 31) if numerator < 0 and low else low


def _emit(numerators_in_units, denominator):
    real_denominator = int(denominator) * BF16_UNIT_DEN
    return np.fromiter(
        (fp32_word(int(x), real_denominator) for x in numerators_in_units),
        dtype="<u4", count=WIDTH,
    ).view("<f4")


def _fraction(x):
    if isinstance(x, (int, np.integer)):
        return Fraction(int(x))
    num, den = x.as_integer_ratio()
    return Fraction(int(num), int(den))


def _value_units(values):
    values = np.asarray(values)
    if values.ndim != 2 or values.shape[1] != WIDTH or values.dtype.kind != "f":
        raise ValueError("decoded BF16 values must have shape (rows, 128)")
    return iv._bf16_integer_table()[iv._bf16_indices(values)]


def terminal(known_lo, known_hi, known_v, tau: Fraction, light_v):
    """Issue one head from positive paid mass and the exact light-hit membership.

    The caller establishes the retained enclosure, true terminal threshold and
    strict light condition. Each supplied light row receives coefficient tau.
    This entry reads only the two supplied value matrices and retained endpoints.
    """
    if not isinstance(tau, Fraction) or tau <= 0:
        raise ValueError("tau must be a positive exact Fraction")
    retained = _value_units(known_v)
    sampled = _value_units(light_v)
    lo, hi = np.asarray(known_lo, dtype=object), np.asarray(known_hi, dtype=object)
    if lo.shape != (len(retained),) or hi.shape != lo.shape:
        raise ValueError("supply one lower and upper endpoint per retained value")
    lower = []
    for left, right in zip(lo, hi):
        a, b = _fraction(left), _fraction(right)
        if a < 0 or a > b or RHO_DEN * b > (RHO_DEN + 1) * a:
            raise ValueError("retained interval fails its directed relative-width check")
        lower.append(a)
    if not any(lower):
        raise ValueError("terminal issuance requires a positive retained lower weight")
    common = lcm(tau.denominator, *(a.denominator for a in lower))
    weights = [a.numerator * (common // a.denominator) for a in lower]
    sample_weight = tau.numerator * (common // tau.denominator)
    total = sum(weights) + len(sampled) * sample_weight
    numer = np.asarray(weights, dtype=object) @ retained
    numer += sample_weight * sampled.sum(axis=0, dtype=object)
    return _emit(numer, total)


def _slow_coefficient(dot_difference, precision):
    """Certified lower multiple of 2^-precision within two quanta of exp(score)."""
    distance = -int(dot_difference)
    if distance < 0:
        raise ValueError("a dense score exceeded its purchased maximum")
    unit = 1 << precision
    if distance == 0:
        return unit
    if distance >= 12 * precision * DOT_UNIT_DEN:
        return 0
    # For a=distance/(2^266 sqrt(128)), find an upper t for a/2^k in [0,1].
    k = (2 * precision).bit_length()
    bits = precision + k + 3
    scaled = distance << (bits - k)
    square_den = WIDTH * DOT_UNIT_DEN**2
    square_num = scaled * scaled
    t_floor = isqrt(square_num // square_den)
    t_ceil = t_floor + (t_floor * t_floor * square_den < square_num)
    t = Fraction(t_ceil, 1 << bits)
    # Odd alternating partial sums at t<=1 bound exp(-t) from below.
    term = total = Fraction(1)
    for j in range(1, (bits | 1) + 1):
        term = -term * t / j
        total += term
    low = (total.numerator << bits) // total.denominator
    for _ in range(k):
        low = low * low >> bits
    return low >> (bits - precision)


def _floor_dyadic(x, bits):
    num, den = float(x).as_integer_ratio()
    return (num << bits) // den


def _dense_coefficients(raw, maxima, precision):
    lo, hi = iv.exp_bounds(*iv.shifted_dot_bounds(raw, maxima, WIDTH))
    hi = np.minimum(hi, 1.0)
    # A directed test avoids accepting an upward-rounded product at equality.
    narrow = hi <= iv.down(lo * ((RHO_DEN + 1) / RHO_DEN))
    # Using a downward binary64 threshold also works if the grid underflows.
    quantum = float(Fraction(1, 1 << precision))
    tiny = hi <= quantum
    weights = np.fromiter(
        (_floor_dyadic(x, precision) for x in lo.flat), dtype=object, count=lo.size,
    ).reshape(lo.shape)
    for h, j in zip(*np.nonzero(~(narrow | tiny))):
        weights[h, j] = _slow_coefficient(raw[h, j] - maxima[h], precision)
    return weights


def dense(q, kw, vw):
    """Deterministic certified FP32 completion for four heads over a nonempty cache.

    Pass original finite, little-endian uint16 BF16 key/value words and decoded
    BF16 queries. Each original key and value is fetched once into working
    storage. The four heads share this acquisition.
    """
    q, kw, vw = np.asarray(q), np.asarray(kw), np.asarray(vw)
    if q.shape != (HEADS, WIDTH) or q.dtype.kind != "f" or kw.ndim != 2 or kw.shape[1] != WIDTH:
        raise ValueError("expected four decoded floating queries and native BF16 rows of width 128")
    if not len(kw) or kw.shape != vw.shape or kw.dtype != "<u2" or vw.dtype != "<u2":
        raise ValueError("key and value matrices must be nonempty, matched little-endian uint16")
    # decode first copies the backing key words. exact_dots validates finite BF16.
    raw = prior.exact_dots(q, decode(kw))
    maxima = raw.max(axis=1)
    precision = len(kw).bit_length() + 24
    numer = np.zeros((HEADS, WIDTH), dtype=object)
    denom = np.zeros(HEADS, dtype=object)
    words_to_units = iv._bf16_integer_table()
    for start in range(0, len(kw), 256):
        stop = min(start + 256, len(kw))
        weights = _dense_coefficients(raw[:, start:stop], maxima, precision)
        value_words = vw[start:stop].copy()
        if np.any((value_words & 0x7F80) == 0x7F80):
            raise ValueError("value rows must contain finite BF16 words")
        numer += weights @ words_to_units[value_words]
        denom += weights.sum(axis=1)
    return np.stack([_emit(numer[h], denom[h]) for h in range(HEADS)]).astype("<f4", copy=False)

