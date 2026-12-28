"""Exact W4A8 serving costs for finite BF16 weights and activation columns.

The floating kernels below use binary64 only in ranges where every involved
integer product and sum is exactly representable. Cost comparisons use Python
integers at an explicitly stated common dyadic exponent.
"""
import hashlib
import math
from time import perf_counter

import numpy as np

FP16_MIN = 2.0**-24
FP16_MAX = 65504.0


def checked(x):
    a = np.asarray(x, dtype=np.float64)
    if a.ndim != 2 or 0 in a.shape or not np.isfinite(a).all():
        raise ValueError("need a nonempty finite matrix")
    # A nonzero BF16 value is on the 8-significand-bit grid, with gradual
    # underflow down to 2^-133. This admits only actual BF16 values.
    f, exp = np.frexp(a)
    if (np.any(exp > 128) or np.any(a * (2.0**133) != np.trunc(a * (2.0**133)))
            or np.any(f*256 != np.trunc(f*256))):
        raise ValueError("input is outside BF16")
    return a


def quantize(a, peak, divisor):
    """Matrix rows. Exact nearest ties to even in both scale and integer channel."""
    if (peak, divisor) not in ((7, 7), (7, 8), (127, 127)):
        raise ValueError("unknown grid")
    largest = np.max(np.abs(a), axis=1)
    u = np.where(largest == 0, divisor, largest)
    half = np.clip(u/divisor, FP16_MIN, FP16_MAX).astype(np.float16)
    scale = half.astype(np.float64)
    # Check the proposal in the original units. Neighbor midpoint times a
    # divisor through 127 is an exact short dyadic. Endpoints saturate.
    prev = np.nextafter(half, np.float16(0)).astype(np.float64)
    with np.errstate(over="ignore"):
        nex = np.nextafter(half, np.float16(np.inf)).astype(np.float64)
    lo = (prev + scale)*(divisor*0.5)
    hi = (nex + scale)*(divisor*0.5)
    even = (half.view(np.uint16) & 1) == 0
    valid = ((scale == FP16_MIN) | (u > lo) | (even & (u == lo))) & (
             (scale == FP16_MAX) | (u < hi) | (even & (u == hi)))
    if not valid.all():
        raise ArithmeticError("bad binary16 rounding")
    z = np.clip(np.rint(a/scale[:, None]), -peak, peak)
    # An outer clipping cell has no test on its unbounded side.
    twice = a*2
    lower = (2*z - 1)*scale[:, None]
    upper = (2*z + 1)*scale[:, None]
    ties = (twice == lower) | (twice == upper)
    if (np.any((z > -peak) & (twice < lower)) or np.any((z < peak) & (twice > upper))
            or np.any((twice == lower) & (z > -peak) & (np.remainder(z, 2) != 0))
            or np.any((twice == upper) & (z < peak) & (np.remainder(z, 2) != 0))):
        raise ArithmeticError("bad integer rounding")
    q = z.astype(np.int8)
    units = np.ldexp(scale, 24).astype(np.int64)
    assert np.array_equal(scale, np.ldexp(units.astype(float), -24))
    return q, units, dict(ties=int(ties.sum()), saturated=int((np.abs(a) > peak*scale[:, None]).sum()),
                          zeros=int((largest == 0).sum()), gram_bits=16+q.shape[1]*(4 if peak == 7 else 8))


def lift(a):
    """Return integer-valued binary64 rows times a per-row power of two."""
    low = np.min(np.where(a != 0, np.abs(a), np.inf), axis=1)
    low[~np.isfinite(low)] = 1.
    e = np.maximum(np.frexp(low)[1]-8, -133)
    integers = np.ldexp(a, -e[:, None])
    assert np.array_equal(np.trunc(integers), integers)
    return integers, e


def chunks(a, width):
    # A power-of-two split and subtraction of exact trailing digits.
    while np.any(a):
        high = np.trunc(np.ldexp(a, -width))
        digit = a - np.ldexp(high, width)
        assert np.max(np.abs(digit)) < (1 << width)
        yield np.ascontiguousarray(digit)
        a = high


def exact_target(w, x):
    """x contains one activation column per *row* here and throughout."""
    a, aw = lift(w)
    b, bx = lift(x)
    d = w.shape[1]
    if d != x.shape[1] or d >= 1 << 30:
        raise ValueError("incompatible or excessive width")
    width = (53 - (d-1).bit_length())//2
    assert d*((1 << width)-1)**2 < 1 << 53
    y = np.zeros((len(w), len(x)), dtype=object)
    bc = list(chunks(b, width))
    ops = 0
    for i, left in enumerate(chunks(a, width)):
        for j, right in enumerate(bc):
            prod = left @ right.T
            assert np.max(np.abs(prod)) < 1 << 53
            # astype(object) after int64 is essential before shifting.
            y += prod.astype(np.int64).astype(object) * (1 << ((i+j)*width))
            ops += 1
    e = int(min(-48, int(aw.min()) + int(bx.min())))
    yw = np.array([1 << (int(v)-int(aw.min())) for v in aw], dtype=object)
    yx = np.array([1 << (int(v) + int(aw.min()) - e) for v in bx], dtype=object)
    y *= yw[:, None]
    y *= yx[None, :]
    return y, e, dict(digit_bits=width, exact_gemms=ops)


def decoded(qw, sw, qx, sx, e):
    if qw.shape[1]*7*127 >= 1 << 53 or e > -48:
        raise ValueError("invalid product width or unit")
    prod = qw.astype(np.float64) @ qx.astype(np.float64).T
    y = prod.astype(np.int64).astype(object)
    y *= sw.astype(object)[:, None]
    y *= sx.astype(object)[None, :]
    y *= 1 << (-48-e)
    return y


def code_id(q, units):
    h = hashlib.sha256()
    h.update(q.tobytes(order="C"))
    h.update(np.ldexp(units.astype(np.float64), -24).astype("<f2").tobytes())
    return h.hexdigest()


def costs(w, x1, x2, tile=128, tick=lambda: None):
    """Return one exact common-unit table, row r = [(D1,D2) at each scale]."""
    start = perf_counter()
    x1, x2 = checked(x1), checked(x2)
    x = np.concatenate([x1, x2])
    if len(w.shape) != 2 or w.shape[0] == 0 or w.shape[1] != x.shape[1] or tile < 1:
        raise ValueError("shape mismatch")
    qx, sx, info = quantize(x, 127, 127)
    x_id = code_id(qx, sx)
    init = perf_counter()-start
    charges = dict(activation_s=init, original_s=0., absmax_s=0., clipped_s=0., check_s=0.)
    rows, pieces = [], []
    unit = -96
    for i in range(0, len(w), tile):
        tick()
        start = perf_counter()
        a = checked(w[i:i+tile])
        y, e, rec = exact_target(a, x)
        charges["original_s"] += perf_counter()-start
        losses = []
        piece = dict(first=i, count=len(a), unit=2*e, arithmetic=rec, choices=[])
        for prescription, category in [(7, "absmax_s"), (8, "clipped_s")]:
            start = perf_counter()
            qw, sw, meta = quantize(a, 7, prescription)
            z = decoded(qw, sw, qx, sx, e)
            r = (y-z)**2
            losses.append(np.column_stack([r[:, :len(x1)].sum(1), r[:, len(x1):].sum(1)]))
            charges[category] += perf_counter()-start
            start = perf_counter()
            piece["choices"].append(dict(**meta, code_sha256=code_id(qw, sw)))
            charges["check_s"] += perf_counter()-start
        tab = np.stack(losses, axis=1).tolist()
        assert all(isinstance(v, int) and v >= 0 for row in tab for pair in row for v in pair)
        rows.extend(tab)
        pieces.append(piece)
        unit = min(unit, 2*e)
    start = perf_counter()
    for piece in pieces:
        shift = piece["unit"] - unit
        for i in range(piece["first"], piece["first"]+piece["count"]):
            rows[i] = [[a << shift, b << shift] for a, b in rows[i]]
    # Normalize by the common integer divisor. The encoded losses are
    # in units gcd * 2**unit, across both products and both recipes.
    gcd = math.gcd(*(v for row in rows for pair in row for v in pair)) or 1
    rows = [[[a//gcd, b//gcd] for a, b in row] for row in rows]
    charges["check_s"] += perf_counter()-start
    return dict(rows=rows, unit=unit, gcd=gcd, sizes=[len(w), w.shape[1], len(x1), len(x2)],
                x_sha256=x_id, x_info=info, pieces=pieces, timing=charges)
