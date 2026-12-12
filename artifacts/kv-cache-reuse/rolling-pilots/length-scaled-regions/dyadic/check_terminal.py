"""Independent word, moment and dense-completion fixtures. Run from repo root."""
from argparse import ArgumentParser
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
from itertools import product
from math import prod
import json
import random
import struct
from unittest.mock import patch

import numpy as np

import terminal as t


def decoded_word(bits):
    return F.from_float(struct.unpack("<f", struct.pack("<I", bits))[0])


def independent_word(x):
    """Seed a nearby cell with binary64, then compare neighboring exact distances."""
    mag = abs(x)
    approx = struct.unpack("<I", struct.pack("<f", float(mag)))[0]
    choices = range(max(0, approx - 2), min(0x7F7FFFFF, approx + 2) + 1)
    pick = min(choices, key=lambda i: (abs(decoded_word(i) - mag), i & 1))
    return pick | (1 << 31) if pick and x < 0 else pick


def word_fixtures():
    tiny = F(1, 1 << 150)
    eps = F(1, 1 << 24)
    cases = [
        (F(0), 0), (tiny, 0), (-tiny, 0), (3*tiny, 2), (-3*tiny, 0x80000002),
        (5*tiny, 2), (7*tiny, 4), (F(1, 1 << 126) - tiny, 0x00800000),
        (F(1, 1 << 126) - 3*tiny, 0x007FFFFE), (1+eps, 0x3F800000),
        (1+3*eps, 0x3F800002), (2-eps, 0x40000000), (F(1, 3), 0x3EAAAAAB),
        (1+eps+F(1, 1 << 85), 0x3F800001), (F(255 << 120), 0x7F7F0000),
        (-F(255 << 120), 0xFF7F0000),
    ]
    rng = random.Random(133149)
    for _ in range(256):
        rank = rng.randrange(0x7F7F0000)
        left, right = decoded_word(rank), decoded_word(rank + 1)
        fraction = F(rng.choice([0, 1, 2, 3, 4, 5, 6, 7, 8]), 8)
        x = (left + fraction * (right - left)) * rng.choice([-1, 1])
        cases.append((x, independent_word(x)))
    for x, expected in cases:
        assert t.fp32_word(x.numerator, x.denominator) == expected == independent_word(x)
    # This rounded binary64 approximation loses the offset above a normal midpoint.
    assert struct.unpack("<I", struct.pack("<f", float(1+eps+F(1, 1 << 85))))[0] == 0x3F800000
    return len(cases)


def value_rows(columns):
    ans = np.zeros((len(columns), 128), dtype=np.float64)
    for j, row in enumerate(columns):
        ans[j, :len(row)] = row
    return ans


def word_rows(x):
    return (np.asarray(x, dtype="<f4").view("<u4") >> 16).astype("<u2")


def reject(op, phrase):
    try:
        op()
    except ValueError as exc:
        assert phrase in str(exc), str(exc)
    else:
        raise AssertionError("input should have been rejected")


def terminal_fixtures():
    tiny = 2.**-133
    known = value_rows([(1., tiny, 4., 0.), (-1., -tiny, 2., -0.)])
    light = value_rows([(-4., -tiny, 1., tiny), (5., 2*tiny, -3., 0.)])
    tau = F(7, 10)
    lo = [F(1024, 1025), F(3, 16)]
    hi = [1., (1025/1024)*float(lo[1])]
    emitted = t.terminal(lo, hi, known, tau, light)
    rows = np.concatenate([known, light])
    coefficients = lo + [tau, tau]
    assert emitted.shape == (128,) and emitted.dtype.str == "<f4"
    for j in range(128):
        exact = sum(a * F(float(x)) for a, x in zip(coefficients, rows[:, j])) / sum(coefficients)
        assert emitted.view("<u4")[j] == independent_word(exact)
    empty = np.empty((0, 128))
    row = value_rows([(-tiny, tiny, 1.)])
    zero = np.zeros((1, 128))
    # Tiny exact mixtures produce halfway words. The lower interval affects the ratio.
    for odd, ref in ((1, 0), (3, 2), (5, 2)):
        tau = F(odd, (1 << 17) - odd)
        y = t.terminal([1.], [1.], zero, tau, row).view("<u4")
        assert y[:2].tolist() == [ref | (1 << 31) if ref else 0, ref]
    assert not t.terminal([1.], [1.], zero, F(1), empty).view("<u4").any()
    assert np.array_equal(t.terminal([1.], [1.], row, F(1), empty), row[0].astype("<f4"))
    reject(lambda: t.terminal([1.], [np.nextafter(1025/1024, np.inf)], zero, F(1), empty), "relative-width")
    reject(lambda: t.terminal([0.], [0.], zero, F(1), empty), "positive retained")
    reject(lambda: t.terminal([F(1, 2)], [F(1, 3)], zero, F(1), empty), "relative-width")
    reject(lambda: t.terminal([1.], [1.], zero, F(0), empty), "positive exact")
    return dict(exact_coordinates=128, subnormal_ties=6, guard_cases=4)


def moment_fixtures():
    # Charged reference and three independent Bernoulli light rows on a fixed tape.
    tau = F(1, t.K)
    probs = [F(1, 3), F(1, 2), F(3, 4)]
    weights = [F(1)] + [tau*p for p in probs]
    values = [F(1, 2), F(-1), F(4), F(0)]
    den = sum(weights)
    out = sum(w*x for w, x in zip(weights, values)) / den
    energy = sum(w*x*x for w, x in zip(weights, values)) / den
    actual_y2 = actual_d2 = prob_sum = F(0)
    retained_values = value_rows([(float(values[0]),)])
    for mask in product((0, 1), repeat=len(probs)):
        p = prod(q if bit else 1-q for q, bit in zip(probs, mask))
        prob_sum += p
        perturb = [tau*bit-w for bit, w in zip(mask, weights[1:])]
        centered = sum(e * (x - out) for e, x in zip(perturb, values[1:]))
        actual_y2 += p * centered**2
        actual_d2 += p * sum(perturb)**2
        sampled = value_rows([(float(x),) for bit, x in zip(mask, values[1:]) if bit])
        y = t.terminal([F(1024, 1025)], [F(1)], retained_values, tau, sampled)
        assert (F(float(y[0])) - out)**2 < energy / 400
    assert prob_sum == 1
    assert actual_d2 == sum(w*(tau-w) for w in weights[1:]) <= tau*den
    assert actual_y2 == sum(w*(tau-w)*(x-out)**2 for w, x in zip(weights[1:], values[1:])) <= tau*den*energy
    rho = F(1, t.RHO_DEN)
    kappa_upper = F(276214, 10**8)
    missing = F(1, 1 << 23)
    root_missing_upper = F(34527, 10**8)
    assert kappa_upper**2 >= F(1, 1 << 17)
    assert root_missing_upper**2 >= missing
    assert kappa_upper + 2*(F(1, 100)+rho)/(F(1, 2)-rho) < t.TERMINAL_RMS_UPPER < F(1, 20)
    assert kappa_upper + 2*(rho+root_missing_upper)/(1-rho-missing) < t.DENSE_RMS_UPPER < F(1, 100)
    assert t.TERMINAL_FAILURE == F(10004, t.K) < F(1, 480)
    return dict(joint_masks=8, per_terminal_risk=str(t.TERMINAL_FAILURE),
                terminal_rms_upper=str(t.TERMINAL_RMS_UPPER), dense_rms_upper=str(t.DENSE_RMS_UPPER))


def decimal_weight_bounds(delta, power, precision):
    """Independent enclosure of exp(delta * 2^power / sqrt(128)), delta<=0."""
    if delta == 0:
        return F(1), F(1)
    near = Context(prec=precision)
    floor = Context(prec=precision, rounding=ROUND_FLOOR)
    ceil = Context(prec=precision, rounding=ROUND_CEILING)
    root = near.sqrt(Decimal(128))
    assert -1074 <= power <= 1023
    scale = Decimal.from_float(2.**power)
    dlo = floor.multiply(Decimal(delta), scale)
    dhi = ceil.multiply(Decimal(delta), scale)
    slo = floor.divide(dlo, near.next_minus(root))
    shi = ceil.divide(dhi, near.next_plus(root))
    return F(near.next_minus(near.exp(slo))), F(near.next_plus(near.exp(shi)))


def coefficient_fixtures():
    count = 0
    for bits in (2, 9, 25, 52, 91, 160):
        unit = 1 << bits
        for magnitude in (0, 1, 1 << 240, 1 << 266, 13 << 266, 11*bits << 266, 12*bits << 266):
            lower = F(t._slow_coefficient(-magnitude, bits), unit)
            a, b = decimal_weight_bounds(-magnitude, -266, 170)
            assert 0 <= lower <= a <= b <= lower + F(2, unit), (bits, magnitude)
            count += 1
    return count


def dense_fixtures():
    tiny = 2.**-133
    q = value_rows([(0.,)]*4)
    k = np.zeros((2, 128), dtype="<u2")
    v = word_rows(value_rows([(0., -0.), (tiny, -tiny)]))
    y = t.dense(q, k, v)
    assert y.shape == (4, 128) and y.dtype.str == "<f4"
    assert y.view("<u4")[:, :2].tolist() == [[0x00008000, 0x80008000]] * 4
    assert not t.dense(q, k, np.zeros_like(v)).view("<u4").any()
    # A score difference of -16384/sqrt(128) puts the sole nonzero V below binary64.
    q = value_rows([(128.,)]*4)
    k = word_rows(value_rows([(0.,), (-128.,)]))
    assert not t.dense(q, k, v).view("<u4").any()
    # Exact dots survive catastrophic cancellation between maximal BF16 products.
    largest = float(255 << 120)
    q = value_rows([(largest, largest, x) for x in (1., -1., 2., 0.)])
    ks = value_rows([(largest, -largest, s) for s in (-1., 2., 4.)])
    vs = value_rows([(1., -2., tiny), (3., 1., -tiny), (2., -1., tiny)])
    k, v = word_rows(ks), word_rows(vs)
    regular = t.dense(q, k, v)
    # Force the wide-interval recovery for every nonzero difference through dense().
    original = t.iv.exp_bounds
    def loose(lo, hi):
        a, b = original(lo, hi)
        return np.where(lo < 0, 0., a), np.where(lo < 0, 1., b)
    with patch.object(t.iv, "exp_bounds", side_effect=loose), patch.object(t, "_slow_coefficient", wraps=t._slow_coefficient) as exact:
        recovered = t.dense(q, k, v)
        assert exact.call_count == 6
    for h, scale in enumerate((1, -1, 2, 0)):
        dot = [scale*s for s in (-1, 2, 4)]
        intervals = [decimal_weight_bounds(x-max(dot), 0, 65) for x in dot]
        wl = [a for a, b in intervals]
        wu = [b for a, b in intervals]
        for outputs in (regular, recovered):
            residual2 = energy_lower = F(0)
            for j in range(3):
                values = [F(float(x)) for x in vs[:, j]]
                diffs = [x - F(float(outputs[h, j])) for x in values]
                residual = abs(sum(a*diff for a, diff in zip(wl, diffs)))
                residual += sum((b-a)*abs(diff) for a, b, diff in zip(wl, wu, diffs))
                residual2 += residual**2
                energy_lower += sum(a*x*x for a, x in zip(wl, values))
            assert residual2 < F(1, 10000) * sum(wl) * energy_lower
    invalid = np.zeros((1, 128), dtype="<u2")
    invalid[0, 7] = 0x7FC1
    reject(lambda: t.dense(q, k[:1], invalid), "finite BF16")
    reject(lambda: t.dense(word_rows(q), k, v), "decoded floating")
    return dict(minimum_BF16_words=8, below_binary64_nonzero_value_heads=4,
                cancellation_heads=4, forced_rational_recoveries=6)


def rounding_witness():
    n = 1 << 17
    q = value_rows([(0.,)] * 4)
    k = np.broadcast_to(np.zeros((1, 128), dtype="<u2"), (n, 128))
    v = np.zeros((n, 128), dtype="<u2")
    v[0, :2] = (1, 0x8001)
    y = t.dense(q, k, v)
    assert not y.view("<u4").any()
    true_coord = F(1, n << 133)
    rms_squared = F(2, n << 266)
    relative_squared = 2 * true_coord**2 / rms_squared
    assert relative_squared == F(1, 1 << 17)
    return dict(visible=n, canonical_zero_words=int(y.size),
                achieved_relative_rms_squared=str(relative_squared))


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--large-tie", action="store_true", help="run the 131072-row dense midpoint witness")
    args = ap.parse_args()
    result = dict(word_cases=word_fixtures(), terminal=terminal_fixtures(),
                  moments=moment_fixtures(), slow_coefficients=coefficient_fixtures(),
                  dense=dense_fixtures())
    if args.large_tie:
        result["rounding_witness"] = rounding_witness()
    print(json.dumps(result, sort_keys=True))

