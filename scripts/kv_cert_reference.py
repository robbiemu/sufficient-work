"""Independent dense enclosures for sampled frozen BF16 attention groups.

This audit uses exact integer dots, directed Decimal exponential bounds,
integer weighted sums and rational squared errors. The fast certificate
and its page metadata are unnecessary for the dense reference.
"""

from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from math import inf, isqrt, nextafter

import numpy as np


@dataclass(frozen=True)
class DenseReference:
    lower: np.ndarray
    upper: np.ndarray
    peak_square_units: int


def _bf16_units(x):
    """Convert decoded finite BF16 data to exact Python integers in units of 2^-133."""
    x = np.asarray(x, dtype=np.float64)
    with np.errstate(over="ignore"):
        f32 = x.astype(np.float32)
    if (not np.all(np.isfinite(f32)) or np.any(f32 != x)
            or np.any(f32.view(np.uint32) & np.uint32(0xffff))):
        raise ValueError("the independent reference requires finite decoded BF16 inputs")
    return np.frompyfunc(int, 1, 1)(np.ldexp(x, 133))


def _integer_dots(query, keys):
    q = _bf16_units(query)
    result = np.empty((len(q), len(keys)), dtype=object)
    for start in range(0, len(keys), 256):
        k = _bf16_units(keys[start:start + 256])
        dot = np.zeros((len(q), len(k)), dtype=object)
        for j in range(q.shape[1]):
            dot += q[:, j, None] * k[None, :, j]
        result[:, start:start + len(k)] = dot
    return result


def _mass_integers(dots, d, bits):
    if not isinstance(bits, int) or bits < 1:
        raise ValueError("mass_bits must be a positive integer")
    precision = max(70, (bits * 30103 + 99999) // 100000 + 30)
    nearest = Context(prec=precision)
    floor = Context(prec=precision, rounding=ROUND_FLOOR)
    ceiling = Context(prec=precision, rounding=ROUND_CEILING)
    root = isqrt(d)
    if root * root == d:
        root_lo = root_hi = Decimal(root)
    else:
        approx = nearest.sqrt(Decimal(d))
        root_lo, root_hi = nearest.next_minus(approx), nearest.next_plus(approx)
    dot_unit = Decimal(1 << 266)
    divisor_lo = floor.multiply(dot_unit, root_lo)
    divisor_hi = ceiling.multiply(dot_unit, root_hi)
    scale = 1 << bits
    grid = Decimal(scale)
    exponent_cutoff = Decimal(-bits)
    lower = np.empty_like(dots)
    upper = np.empty_like(dots)
    for head, raw in enumerate(dots):
        pivot = max(raw)
        for i, score in enumerate(raw):
            diff = score - pivot
            if diff == 0:
                lower[head, i] = upper[head, i] = scale
                continue
            # The difference is negative. Dividing by the smaller positive
            # denominator gives the lower endpoint of the shifted logit.
            value = Decimal(diff)
            arg_hi = ceiling.divide(value, divisor_hi)
            if arg_hi <= exponent_cutoff:
                # exp(-bits) < 2^-bits, so one mass quantum suffices.
                lower[head, i], upper[head, i] = 0, 1
                continue
            arg_lo = floor.divide(value, divisor_lo)
            w_lo = nearest.next_minus(nearest.exp(arg_lo))
            w_hi = nearest.next_plus(nearest.exp(arg_hi))
            a = floor.multiply(grid, w_lo).to_integral_value(rounding=ROUND_FLOOR)
            b = ceiling.multiply(grid, w_hi).to_integral_value(rounding=ROUND_CEILING)
            lower[head, i], upper[head, i] = max(0, int(a)), min(scale, int(b))
    return lower, upper


def _fraction_float(num, den, upper):
    exact = Fraction(num, den)
    value = float(exact)
    rounded = Fraction.from_float(value)
    if upper and rounded < exact:
        return nextafter(value, inf)
    if not upper and rounded > exact:
        return nextafter(value, -inf)
    return value


def dense_reference_bounds(query, keys, values, *, mass_bits=160):
    """Enclose dense attention and its value scale, including the local pair.

    Inputs are decoded finite BF16 matrices with token-major keys and values.
    Every mass is bounded by two integers times 2^-mass_bits. Weighted
    coordinate sums use the sign of each value to choose its mass endpoint.
    The norm scale squared is exactly peak_square_units times 2^-266.
    """
    query, keys, values = (np.asarray(a) for a in (query, keys, values))
    if (query.ndim != 2 or keys.ndim != 2 or values.ndim != 2
            or query.shape[1] != keys.shape[1] or len(keys) != len(values)
            or min(len(keys), len(query), query.shape[1], values.shape[1]) == 0):
        raise ValueError("incompatible dense reference matrices")
    dots = _integer_dots(query, keys)
    w_lo, w_hi = _mass_integers(dots, query.shape[1], mass_bits)
    z_lo, z_hi = w_lo.sum(axis=1), w_hi.sum(axis=1)
    n_lo = np.zeros((len(query), values.shape[1]), dtype=object)
    n_hi = np.zeros_like(n_lo)
    peak = 0
    for start in range(0, len(values), 256):
        v = _bf16_units(values[start:start + 256])
        sl = slice(start, start + len(v))
        # Use the lower mass for a common term. The remaining interval width
        # multiplies only negative values in the lower sum and only positive
        # values in the upper sum.
        base = w_lo[:, sl] @ v
        width = w_hi[:, sl] - w_lo[:, sl]
        n_lo += base + width @ np.minimum(v, 0)
        n_hi += base + width @ np.maximum(v, 0)
        peak = max(peak, max((v * v).sum(axis=1)))
    y_lo = np.empty(n_lo.shape, dtype=np.float64)
    y_hi = np.empty_like(y_lo)
    for head, coord in np.ndindex(n_lo.shape):
        a, b = n_lo[head, coord], n_hi[head, coord]
        da = z_hi[head] if a >= 0 else z_lo[head]
        db = z_lo[head] if b >= 0 else z_hi[head]
        # One exact maximizing row guarantees z_lo >= 2^mass_bits.
        y_lo[head, coord] = _fraction_float(a, da << 133, False)
        y_hi[head, coord] = _fraction_float(b, db << 133, True)
    return DenseReference(y_lo, y_hi, peak)


def _sqrt_endpoint(rational, upper):
    if rational == 0:
        return 0.
    ctx = Context(prec=80)
    initial = ctx.sqrt(ctx.divide(Decimal(rational.numerator), Decimal(rational.denominator)))
    x = float(initial)
    if x == inf:
        if upper:
            return inf
        x = nextafter(inf, 0.)
    # Certify the binary endpoint against the original rational square.
    if upper:
        while Fraction.from_float(x)**2 < rational:
            x = nextafter(x, inf)
            if x == inf:
                return inf
    else:
        while Fraction.from_float(x)**2 > rational:
            x = nextafter(x, 0.)
    return x


def reference_error_bounds(candidate, reference):
    """Enclose the normalized Euclidean error of each emitted head vector."""
    x = np.asarray(candidate, dtype=np.float64)
    if x.shape != reference.lower.shape or not np.all(np.isfinite(x)):
        raise ValueError("the candidate must contain one finite vector per reference head")
    if reference.peak_square_units == 0:
        exact = np.where(np.any(x != 0, axis=1), np.inf, 0.)
        return exact, exact.copy()
    scale_squared = Fraction(reference.peak_square_units, 1 << 266)
    err_lo, err_hi = np.empty(len(x)), np.empty(len(x))
    for head, vector in enumerate(x):
        s_lo = s_hi = Fraction(0)
        for actual, lo, hi in zip(vector, reference.lower[head], reference.upper[head]):
            point, left, right = map(Fraction.from_float, map(float, (actual, lo, hi)))
            nearest = max(left - point, point - right, Fraction(0))
            farthest = max(abs(left - point), abs(point - right))
            s_lo += nearest * nearest
            s_hi += farthest * farthest
        err_lo[head] = _sqrt_endpoint(s_lo / scale_squared, False)
        err_hi[head] = _sqrt_endpoint(s_hi / scale_squared, True)
    return err_lo, err_hi


def adversarial_fixtures():
    """Small decoded BF16 groups for directed replay and independent checks."""
    def heads(row):
        return np.tile(np.asarray(row, dtype=np.float64), (6, 1))

    q = heads((1., 2.**-27, 0., 0.))
    k = np.array([[1., 2.**-27, 0., 0.], [1., 0., 0., 0.]])
    v = np.array([[2.**-133, 0.], [-2.**-133, 0.]])
    yield "tiny_gap_and_scale", q, k, v
    yield "zero_scale", q, k, np.zeros_like(v)
    # Two raw scores round to the same binary64 number although their exact
    # difference is 3. The ordinary dense traversal also loses this gap.
    yield ("large_common_offset", heads((2.**60, 1., 0., 0.)),
           np.array([[2.**60, 0., 0., 0.], [2.**60, 6., 0., 0.]]),
           np.array([[-1., 0.], [1., 0.]]))
    k = np.tile([[1024., -1024., 0., 0.], [-1024., 1024., 0., 0.]], (17, 1))
    v = np.tile([[1., 0.], [0., 1.]], (17, 1))
    yield "loose_box_with_one_row_tail", heads((1., 1., 0., 0.)), k, v
    c = np.repeat([[1., 0.], [0., 1.], [-1., 0.], [0., -1.]], 32, axis=0)
    yield ("cancelling_centers", heads((0.,) * 4), np.zeros((129, 4)),
           np.vstack((c, np.zeros((1, 2)))))
    # Uniform logits and a retained unit vector give error exactly 1/20.
    yield ("tolerance_equality", heads((0.,) * 4), np.zeros((20, 4)),
           np.r_[np.zeros((1, 2)), np.tile([[1., 0.]], (19, 1))])
    # No BF16 output comes within 0.05 V of the true half-subnormal mean.
    yield ("bf16_output_gap", heads((0.,) * 4), np.zeros((2, 4)),
           np.array([[0., 0.], [2.**-133, 0.]]))
    largest = float.fromhex("0x1.fep+127")
    yield ("binary32_norm_overflow", heads((0.,) * 4), np.zeros((2, 4)),
           np.array([[largest, largest], [-largest, 0.]]))


def _squared_score_check(interval, dot, d):
    lo, hi = map(lambda x: Fraction.from_float(float(x)), interval)
    # x -> x|x| is increasing, so the signed comparison works even for
    # negative dots and nonsquare head widths.
    assert d * lo * abs(lo) <= dot * abs(dot) <= d * hi * abs(hi)


def _audit_primitives():
    from kv_cert_intervals import (
        MIN_SUBNORMAL, box_scores, distance_upper, exp_bounds, norm_bounds,
        positive_sum_bounds, scores, scores_shifted_exact, sum_bounds,
    )
    from replay_kv_key_scan_variants import int8_key_intervals

    rng = np.random.default_rng(20261130)
    count = {"score_intervals": 0, "box_corner_intervals": 0, "exact_shift_intervals": 0,
             "int8_dot_intervals": 0, "exp_intervals": 0, "vector_norms": 0,
             "vector_distances": 0, "sum_intervals": 0}
    def bf16(shape):
        sign = rng.integers(0, 2, size=shape, dtype=np.uint32)
        exponent = rng.integers(0, 255, size=shape, dtype=np.uint32)
        mantissa = rng.integers(0, 128, size=shape, dtype=np.uint32)
        return (sign << 31 | exponent << 23 | mantissa << 16).view(np.float32).astype(np.float64)
    frac = lambda x: Fraction.from_float(float(x))
    for d in (1, 4, 7, 128):
        query, keys = bf16((6, d)), bf16((18, d))
        query[0] = 0.
        keys[0] = 0.
        rows = [list(map(frac, row)) for row in keys]
        s_lo, s_hi = scores(query, keys)
        del_lo, del_hi = scores_shifted_exact(query, keys)
        int8_lo, int8_hi, _ = int8_key_intervals(query, keys)
        for head, q in enumerate(query):
            q = list(map(frac, q))
            dots = [sum(a*b for a, b in zip(q, row)) for row in rows]
            for i, dot in enumerate(dots):
                _squared_score_check((s_lo[head, i], s_hi[head, i]), dot, d)
                _squared_score_check((del_lo[head, i], del_hi[head, i]), dot - max(dots), d)
                _squared_score_check((int8_lo[head, i], int8_hi[head, i]), dot, d)
                for field in ("score_intervals", "exact_shift_intervals", "int8_dot_intervals"):
                    count[field] += 1
        starts = np.array([0, 1, 14])
        low = np.minimum.reduceat(keys, starts, axis=0)
        high = np.maximum.reduceat(keys, starts, axis=0)
        ell, top = box_scores(query, low, high)
        for head, q in enumerate(query):
            for page, (a, b) in enumerate(zip(low, high)):
                pairs = [(frac(qi) * frac(ai), frac(qi) * frac(bi)) for qi, ai, bi in zip(q, a, b)]
                for bounds, endpoint in ((ell, min), (top, max)):
                    corner = sum(endpoint(p) for p in pairs)
                    _squared_score_check([x[head, page] for x in bounds], corner, d)
                    count["box_corner_intervals"] += 1
        low, high = norm_bounds(keys)
        distances = distance_upper(keys, keys[1])
        for i, row in enumerate(rows):
            sq = sum(x*x for x in row)
            assert frac(low[i])**2 <= sq <= frac(high[i])**2
            assert sum((x-y)**2 for x, y in zip(row, rows[1])) <= frac(distances[i])**2
            count["vector_norms"] += 1
            count["vector_distances"] += 1
        for array in (keys, np.abs(keys)):
            low, high = (positive_sum_bounds if array is not keys else sum_bounds)(array)
            for i, row in enumerate(array):
                assert frac(low[i]) <= sum(map(frac, row)) <= frac(high[i])
                count["sum_intervals"] += 1
    extreme = np.array([[MIN_SUBNORMAL, 0.], [1., MIN_SUBNORMAL], [np.finfo(float).max, 0.]])
    lo, hi = norm_bounds(extreme)
    for i, row in enumerate(extreme):
        sq = sum(frac(x)**2 for x in row)
        assert frac(lo[i])**2 <= sq and (hi[i] == inf or sq <= frac(hi[i])**2)
        count["vector_norms"] += 1
    # Independent 120-digit Decimal check at each integer table breakpoint,
    # several fractional boundaries and their neighbors, plus random inputs.
    grids = np.r_[np.arange(-745., 710.), np.arange(-130., 131.) / 64.]
    args = np.unique(np.r_[grids, np.nextafter(grids, -inf), np.nextafter(grids, inf),
                           rng.uniform(-810., 725., size=256), -1000., 1000.])
    lo, hi = exp_bounds(args, args)
    ctx = Context(prec=120)
    for x, a, b in zip(args, lo, hi):
        true = ctx.exp(Decimal.from_float(float(x)))
        left = ctx.next_minus(true) if x else Decimal(1)
        right = ctx.next_plus(true) if x else Decimal(1)
        assert Decimal.from_float(float(a)) <= left <= right <= Decimal.from_float(float(b))
        count["exp_intervals"] += 1
    return count


def audit_adversarial():
    from replay_kv_decoder_certificates import run_group
    from replay_kv_key_scan_variants import run_variants

    result = {}
    for name, q, k, v in adversarial_fixtures():
        ref = dense_reference_bounds(q, k, v)
        zero = np.zeros_like(ref.lower)
        if name == "tiny_gap_and_scale":
            a, b = reference_error_bounds(zero, ref)
            assert np.all((a > 1.38e-17) & (b < 1.39e-17))
        if name == "large_common_offset":
            assert np.all((ref.lower[:, 0] > .905) & (ref.upper[:, 0] < .906))
        if name == "cancelling_centers" or name == "zero_scale":
            assert np.all(ref.lower == 0.) and np.all(ref.upper == 0.)
        if name == "tolerance_equality":
            unit = zero.copy()
            unit[:, 0] = 1.
            a, b = reference_error_bounds(unit, ref)
            assert all(Fraction.from_float(float(x)) <= Fraction(1, 20)
                       <= Fraction.from_float(float(y)) for x, y in zip(a, b))
        if name == "bf16_output_gap":
            lo, hi = reference_error_bounds(zero, ref)
            assert np.all(lo == .5) and np.all(hi == .5)
        if name == "binary32_norm_overflow":
            assert ref.peak_square_units > (int(float(np.finfo(np.float32).max) * 2**133))**2
        pages = run_group(q, k, v, directed_audit=True)
        keys = run_variants(q, k, v, directed_audit=True)
        methods = dict(pages["methods"], **keys["methods"])
        assert all(z["verified"] for z in methods.values())
        result[name] = {"method_groups": len(methods), "head_outputs": len(methods) * len(q),
                        "max_directed_error": max(z["directed_error_upper"] for z in methods.values())}
    return result


if __name__ == "__main__":
    import json
    print(json.dumps({"primitives": _audit_primitives(), "adversarial": audit_adversarial()}, indent=2))
