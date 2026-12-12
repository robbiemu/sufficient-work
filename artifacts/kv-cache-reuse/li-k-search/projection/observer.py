"""Original-attention observer with an explicit error tolerance.

This is an isolated copy of the independently reviewed dense-enclosure arithmetic
in alternatives/chain_replay.py (frozen SHA-256
41111c84711a98c1ac71a1cb36cee74c1a173f344abb0a58d7799fd4a56dff47).
The projection transfer permits 0.05 original RMS although its proxy certificate
is 0.039. Keeping the tolerance explicit prevents confusing those two contracts.
The observer never provides information to the reader. A score span outside the
binary64 range is reported as a decimal scientific string, not an infinity.
"""
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from math import isfinite, isqrt

import numpy as np

from chain_replay import (BF_UNIT, DIMENSION, FP_UNIT, independent_matrix,
                          outward_sqrt, ticks_for_exponential)


def audit(rows, q, output, tolerance=Fraction(1, 20)):
    """Independent outward dense error on the exact output words, never reader input."""
    tolerance = Fraction(tolerance)
    if not 0 < tolerance < 1:
        raise ValueError("positive subunit exact tolerance required")
    tn, td = tolerance.numerator, tolerance.denominator
    q = tuple(int(a) for a in q)
    keys, ks = independent_matrix(rows["key"])
    values, vs = independent_matrix(rows["value"])
    qshift = min(((abs(v) & -abs(v)).bit_length() - 1 for v in q if v), default=0)
    integer_q = [v >> qshift for v in q]
    max_key = int(np.max(np.abs(keys)))
    safe = (max_key * sum(abs(v) for v in integer_q)).bit_length() < 62
    scores = keys @ np.asarray(integer_q, dtype=np.int64 if safe else object)
    maximum = int(max(scores))
    bits, guard = 92, 384
    root_floor = isqrt(DIMENSION << (2 * guard))
    lookup = {}
    for s in np.unique(scores):
        deficit = (maximum - int(s)) << (qshift + ks)
        lookup[int(s)] = ticks_for_exponential(deficit, bits, root_floor, guard)
    lower = np.asarray([lookup[int(s)][0] for s in scores], dtype=object)
    uncertainty = sum(lookup[int(s)][1] - lookup[int(s)][0] for s in scores)
    lower_mass = sum(lower)
    lower_numer = lower @ values
    coord_max = np.max(np.abs(values), axis=0)
    energy = np.sum(values * values, axis=1)
    shift_to_fp = vs + 16
    energy_lower = int(lower @ energy) << (2 * shift_to_fp)
    output_units = []
    for x in output.view("<f4"):
        num, den = float(x).as_integer_ratio()
        output_units.append(num * (FP_UNIT // den))
    residual_bound = [
        abs((int(n) << shift_to_fp) - lower_mass * x) +
        uncertainty * ((int(m) << shift_to_fp) + abs(x))
        for n, m, x in zip(lower_numer, coord_max, output_units, strict=True)
    ]
    if energy_lower == 0:
        if all(int(z) == 0 for z in energy):
            assert not any(output_units)
            ratio = "0"
        elif not any(output_units):
            # Positive energy can lie below this audit's dyadic weight grid.
            # For a zero output, Cauchy--Schwarz gives ||o||^2 / M^2 <=
            # (mass of rows with nonzero values) / D, without a positive
            # energy lower endpoint.  All exponentials are strictly positive.
            active_mass_upper = sum(lookup[int(s)][1] for s, e in zip(scores, energy, strict=True) if e)
            assert active_mass_upper * td**2 <= tn**2 * lower_mass
            ratio = outward_sqrt(int(active_mass_upper), int(lower_mass))
        else:
            raise ArithmeticError("dense audit precision does not resolve positive value energy")
    else:
        num, den = sum(int(a) ** 2 for a in residual_bound), int(lower_mass) * energy_lower
        assert num * td**2 <= tn**2 * den
        ratio = outward_sqrt(num, den)
    span = (maximum - int(min(scores))) << (qshift + ks)
    with localcontext() as context:
        context.prec = 40
        context.Emax = max(context.Emax, span.bit_length() + 10)
        physical_span = Decimal(span) / (Decimal(BF_UNIT)**2 * Decimal(DIMENSION).sqrt())
        span_float = float(physical_span)
        span_display = round(span_float, 6) if isfinite(span_float) else format(physical_span, ".12E")
    return {
        "RMS_error_ratio_upper": ratio,
        "score_span_approx": span_display,
        "shifted_mass_lower_approx": round(lower_mass / (1 << bits), 6),
        "output_FP32_sha256": sha256(output.tobytes()).hexdigest(),
    }
