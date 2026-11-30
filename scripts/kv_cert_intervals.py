"""Outward IEEE binary64 enclosures for the frozen BF16 KV page replay.

All input elements denote their stored real values. Reductions allow any
ordering of ordinary sums of products. The exponential uses a Decimal table
and a Taylor polynomial so that its guarantee is independent of the system
exponential. Keep all interval endpoints in binary64 until storage rounding.
"""

from decimal import Context, Decimal
from functools import lru_cache
from math import inf, isqrt, ldexp, nextafter, sqrt

import numpy as np


MIN_SUBNORMAL = float.fromhex("0x0.0000000000001p-1022")
_MAX_REDUCTION = 2**25


def down(x):
    """A lower bound after one round-to-nearest binary64 operation."""
    return np.nextafter(np.asarray(x, dtype=np.float64), -np.inf)


def up(x):
    """An upper bound after one round-to-nearest binary64 operation."""
    return np.nextafter(np.asarray(x, dtype=np.float64), np.inf)


def _slack(n):
    # At least 16 n unit roundoffs, represented exactly in binary64.
    if not 0 <= n <= _MAX_REDUCTION:
        raise ValueError(f"unsupported reduction length {n}")
    return ldexp(1.0, (max(n, 1) - 1).bit_length() - 49)


def positive_sum_bounds(x, axis=-1):
    """Enclose the sum of nonnegative binary64 endpoints along one axis."""
    x = np.asarray(x, dtype=np.float64)
    if np.any(x < 0) or np.any(np.isnan(x)):
        raise ValueError("positive_sum_bounds requires nonnegative endpoints")
    s = x.sum(axis=axis)
    slack = _slack(x.shape[axis])
    # Adding nonnegative binary64 numbers is exact in the subnormal range.
    return (np.where((s == 0) | np.isinf(s), 0., np.maximum(0., down(s * (1. - slack)))),
            np.where(s == 0, 0., up(s * (1. + slack))))


def sum_bounds(x, axis=-1):
    """Enclose a sum of signed finite binary64 endpoints along one axis."""
    x = np.asarray(x, dtype=np.float64)
    if not np.all(np.isfinite(x)):
        raise ValueError("sum_bounds requires finite endpoints")
    with np.errstate(over="ignore", invalid="ignore"):
        s = x.sum(axis=axis)
        magnitude = np.abs(x).sum(axis=axis)
        radius = up(magnitude * _slack(x.shape[axis]))
        lo, hi = down(s - radius), up(s + radius)
    finite = np.isfinite(magnitude)
    return (np.where(magnitude == 0, 0., np.where(finite, lo, -np.inf)),
            np.where(magnitude == 0, 0., np.where(finite, hi, np.inf)))


@lru_cache(maxsize=None)
def _inverse_sqrt_bounds(d):
    root = isqrt(d)
    if root * root == d:
        value = 1. / root
    else:
        value = 1. / sqrt(d)
    # Verify the two endpoints with integers, including for nonsquare d.
    lo = hi = value
    while True:
        num, den = lo.as_integer_ratio()
        if d * num * num <= den * den:
            break
        lo = nextafter(lo, -inf)
    while True:
        num, den = hi.as_integer_ratio()
        if d * num * num >= den * den:
            break
        hi = nextafter(hi, inf)
    return lo, hi


def _row_terms(query, keys):
    if query.ndim != 2 or keys.ndim != 2:
        raise ValueError("queries and keys must be matrices")
    if query.shape[1] != keys.shape[1] or query.shape[1] == 0:
        raise ValueError("queries and keys must share a positive head width")
    if not np.all(np.isfinite(query)) or not np.all(np.isfinite(keys)):
        raise ValueError("scores require finite stored inputs")
    return np.max(np.abs(query), axis=1), np.max(np.abs(keys), axis=1)


def _score_enclosure(estimate, query_abs, key_abs, d):
    # Each exact dot has sum of absolute products at most d max|q| max|k|.
    # The box calculation adds its two disjoint dot products at the end.
    # The additive term also covers underflow for general binary64 inputs.
    with np.errstate(over="ignore", invalid="ignore"):
        abs_products = up(query_abs[:, None] * key_abs[None, :])
        magnitude = up(d * abs_products)
        radius = up(up(magnitude * _slack(d + 3)) + (16 * d + 32) * MIN_SUBNORMAL)
        lo, hi = down(estimate - radius), up(estimate + radius)
        scale_lo, scale_hi = _inverse_sqrt_bounds(d)
        lo = down(lo * np.where(lo >= 0, scale_lo, scale_hi))
        hi = up(hi * np.where(hi >= 0, scale_hi, scale_lo))
    finite = np.isfinite(estimate) & np.isfinite(magnitude)
    zero = (query_abs[:, None] == 0) | (key_abs[None, :] == 0)
    return (np.where(zero, 0., np.where(finite, lo, -np.inf)),
            np.where(zero, 0., np.where(finite, hi, np.inf)))


def scores(query, keys):
    """Enclose q @ k.T / sqrt(d) with output shapes (heads, tokens)."""
    query = np.asarray(query, dtype=np.float64)
    keys = np.asarray(keys, dtype=np.float64)
    query_abs, key_abs = _row_terms(query, keys)
    estimate = np.einsum("hd,td->ht", query, keys, optimize=False)
    return _score_enclosure(estimate, query_abs, key_abs, query.shape[1])


def box_scores(query, key_low, key_high):
    """Return intervals for the exact minimizing and maximizing corner scores."""
    query = np.asarray(query, dtype=np.float64)
    key_low, key_high = (np.asarray(x, dtype=np.float64) for x in (key_low, key_high))
    query_abs, low_abs = _row_terms(query, key_low)
    if key_high.shape != key_low.shape or not np.all(np.isfinite(key_high)):
        raise ValueError("key bounds must be finite matrices of the same shape")
    if np.any(key_low > key_high):
        raise ValueError("key box endpoints are inverted")
    key_abs = np.maximum(low_abs, np.max(np.abs(key_high), axis=1))
    pos, neg = np.maximum(query, 0.), np.minimum(query, 0.)
    ell = (np.einsum("hd,pd->hp", pos, key_low, optimize=False)
           + np.einsum("hd,pd->hp", neg, key_high, optimize=False))
    u = (np.einsum("hd,pd->hp", pos, key_high, optimize=False)
         + np.einsum("hd,pd->hp", neg, key_low, optimize=False))
    return (_score_enclosure(ell, query_abs, key_abs, query.shape[1]),
            _score_enclosure(u, query_abs, key_abs, query.shape[1]))


def _decimal_float_bounds(value, context):
    # Decimal.exp is correctly rounded to nearest even. Enclose its result in
    # Decimal first, then enclose the conversion to binary64 at each endpoint.
    dlo, dhi = context.next_minus(value), context.next_plus(value)
    lo, hi = float(dlo), float(dhi)
    if Decimal.from_float(lo) > dlo:
        lo = nextafter(lo, -inf)
    if Decimal.from_float(hi) < dhi:
        hi = nextafter(hi, inf)
    return lo, hi


@lru_cache(maxsize=1)
def _exp_tables():
    context = Context(prec=80)
    def table(args):
        entries = [_decimal_float_bounds(context.exp(x), context) for x in args]
        return np.array(entries, dtype=np.float64).T
    integer = table(Decimal(k) for k in range(-745, 710))
    step = table(context.divide(Decimal(k), Decimal(64)) for k in range(64))
    # Exact endpoints for exp(0) also preserve the zero-shift case.
    integer[:, 745] = 1.
    step[:, 0] = 1.
    return integer, step


def _exp_one(x, upper):
    integer, step = _exp_tables()
    x = np.asarray(x, dtype=np.float64)
    # Work inside the finite table. Beyond it, monotonic endpoints suffice.
    clipped = np.clip(x, -745., 709.)
    grid = np.floor(64. * clipped).astype(np.int32)
    r = clipped - grid * (1. / 64.)
    # The true residual is in [0, 1/64). Rounding r changes it by <= 2^-59.
    # The degree-seven Taylor tail is < 2^-62. Its nonnegative Horner
    # evaluation (including coefficient rounding) takes <= 16 unit roundoffs
    # in relative error up to the harmless subnormal products. 2^-45 exceeds
    # their combined absolute error since exp(r) < 2.
    p = np.full_like(r, 1. / 5040.)
    for c in (1. / 720., 1. / 120., 1. / 24., 1. / 6., .5, 1., 1.):
        p = c + r * p
    index = int(upper)
    direct = up if upper else down
    p = direct(p + (2.**-45 if upper else -(2.**-45)))
    with np.errstate(over="ignore", under="ignore"):
        product = direct(integer[index, grid // 64 + 745] * step[index, grid % 64])
        bound = direct(np.maximum(product, 0.) * p)
    if upper:
        # exp(-745) < 2^-1074, also checked by the outward table.
        bound = np.where(x < -745., integer[1, 0], bound)
        bound = np.where(x > 709., np.inf, bound)
        bound = np.where(x == -np.inf, 0., bound)
    else:
        bound = np.maximum(0., bound)
        bound = np.where(x < -745., 0., bound)
        bound = np.where(x > 709., integer[0, -1], bound)
        bound = np.where(x == np.inf, np.inf, bound)
    return np.where(x == 0., 1., bound)


def exp_bounds(lo, hi):
    """Exponentiate a closed binary64 interval, elementwise and monotonically."""
    lo, hi = np.broadcast_arrays(np.asarray(lo, dtype=np.float64),
                                 np.asarray(hi, dtype=np.float64))
    if not np.all(lo <= hi):
        raise ValueError("invalid exponential interval")
    return _exp_one(lo, False), _exp_one(hi, True)


def sqrt_upper(x):
    """Enclose sqrt(x) and verify the proposed endpoint with a directed square."""
    x = np.asarray(x, dtype=np.float64)
    if np.any(x < 0) or np.any(np.isnan(x)):
        raise ValueError("a square root requires nonnegative ordered endpoints")
    root = up(up(np.sqrt(x)))
    with np.errstate(over="ignore", under="ignore"):
        verified = down(root * root) >= x
    # max(1,x) bounds sqrt(x), even if the proposed square cannot be verified.
    return np.where(x == 0., 0., np.where(verified, root, np.maximum(1., x)))


def norm_bounds(values):
    """Enclose the Euclidean norm along the last axis, including at zero."""
    values = np.asarray(values, dtype=np.float64)
    if values.shape[-1] == 0 or np.any(np.isnan(values)):
        raise ValueError("norm_bounds needs a positive width and ordered inputs")
    peak = np.max(np.abs(values), axis=-1)
    exponent = np.frexp(peak)[1]
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        scaled = np.ldexp(values, -exponent[..., None])
        squared = np.einsum("...d,...d->...", scaled, scaled, optimize=False)
        # The largest scaled component lies in [1/2, 1), so the sum of
        # squares is >= 1/4 whenever the row is nonzero. Per-term underflow
        # in power-of-two scaling or squaring is absorbed by this slack.
        slack = _slack(values.shape[-1] + 2)
        lower = np.maximum(0., down(squared * (1. - slack)))
        upper = up(squared * (1. + slack))
        root_lo = np.maximum(0., down(down(np.sqrt(lower))))
        root_lo = np.where(up(root_lo * root_lo) <= lower, root_lo, 0.)
        lo = np.maximum(0., down(np.ldexp(root_lo, exponent)))
        hi = up(np.ldexp(sqrt_upper(upper), exponent))
    return (np.where(peak == 0., 0., np.where(np.isinf(peak), np.inf, lo)),
            np.where(peak == 0., 0., np.where(np.isinf(peak), np.inf, hi)))


def distance_upper(a, b):
    """Enclose ||a-b|| including the rounding of the component differences."""
    a, b = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    with np.errstate(over="ignore"):
        magnitude = np.where(a == b, 0., up(np.abs(a - b)))
    return norm_bounds(magnitude)[1]


@lru_cache(maxsize=1)
def _bf16_integer_table():
    # In units of 2^-133 the subnormals are 1,...,127. A normal with biased
    # exponent E represents (128+fraction) << (E-1) in those units.
    table = np.empty(65536, dtype=object)
    for code in range(len(table)):
        exponent, fraction = (code >> 7) & 255, code & 127
        magnitude = (128 + fraction) << (exponent - 1) if exponent else fraction
        table[code] = -magnitude if code & 0x8000 else magnitude
    return table


def _bf16_indices(x):
    with np.errstate(over="ignore"):
        stored = np.asarray(x, dtype=np.float32)
    bits = stored.view(np.uint32)
    if (not np.all(np.isfinite(stored)) or np.any(stored != x)
            or np.any(bits & np.uint32(0xffff))):
        raise ValueError("exact fallback requires decoded finite BF16 values")
    return (bits >> np.uint32(16)).astype(np.uint16)


def iter_bf16_dots(query, keys):
    """Yield offset and record-local exact integer dots in units of 2^-266."""
    query, keys = np.asarray(query), np.asarray(keys)
    if query.ndim != 2 or keys.ndim != 2 or query.shape[1] != keys.shape[1]:
        raise ValueError("queries and keys must be matrices of the same width")
    d = query.shape[1]
    if d == 0 or len(keys) == 0:
        raise ValueError("a dense score needs a positive width and at least one key")
    table = _bf16_integer_table()
    qint = table[_bf16_indices(query)]
    for start in range(0, len(keys), 256):
        kint = table[_bf16_indices(keys[start:start + 256])]
        yield start, qint @ kint.T


def shifted_dot_bounds(raw, maximum, d):
    """Scale exact integer differences from a per-head maximum into logits."""
    difference = raw - maximum[:, None]
    delta = np.ldexp(difference.astype(np.float64), -266)
    scale_lo, scale_hi = _inverse_sqrt_bounds(d)
    return (np.where(delta == 0., 0., down(down(delta) * scale_hi)),
            np.where(delta == 0., 0., np.minimum(0., up(up(delta) * scale_lo))))


def scores_shifted_exact(query, keys):
    """Enclose s_i - max(s) by exact integer BF16 dots on a fully read cache.

    Each maximizing row has endpoints exactly zero. This is a slower fallback
    for a vanishing denominator bound or a very large common score offset.
    """
    raw = np.empty((len(query), len(keys)), dtype=object)
    for start, block in iter_bf16_dots(query, keys):
        raw[:, start:start + block.shape[1]] = block
    return shifted_dot_bounds(raw, raw.max(axis=1), np.shape(query)[1])
