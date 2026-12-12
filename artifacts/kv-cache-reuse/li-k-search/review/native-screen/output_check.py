"""Reconstruct the deterministic dense FP32 words and bound their original RMS errors."""
import argparse
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from hashlib import sha256
import json
from math import factorial, isqrt
from pathlib import Path

import numpy as np

from projection_check import SCREEN, dot_wide, integer_grid, physical


def radical_floor(dist, den, shift):
    a = dist << shift
    b = 128 * den**2
    m = isqrt(a*a // b)
    return m, m*m*b == a*a


def weights(dist, den, precision):
    # First reproduce the published deterministic issuer. Recover the initial
    # integer Taylor floor by bounding its remainder with 1/(degree+1)!.
    if not dist:
        return (1 << precision, 1 << 112, 1 << 112)
    if dist >= 12 * precision * den:
        issued = 0
    else:
        k = (2 * precision).bit_length()
        bits = precision + k + 3
        grid = 1 << bits
        m, exact = radical_floor(dist, den, bits - k)
        upper_t = m + int(not exact)
        assert 0 <= upper_t <= grid
        with localcontext() as ctx:
            ctx.prec = 100
            t = -Decimal(upper_t) / Decimal(grid)
            assert Fraction(t) == Fraction(-upper_t, grid)
            e = t.exp()
            ctx.rounding = ROUND_CEILING
            tail = Decimal(grid) / Decimal(factorial((bits | 1) + 1))
            above = (e.next_plus() * grid).to_integral_value(rounding=ROUND_FLOOR)
            ctx.rounding = ROUND_FLOOR
            below = (e.next_minus() * grid - tail).to_integral_value(rounding=ROUND_FLOOR)
            assert above == below
            issued = int(below)
        for _ in range(k):
            issued = issued**2 // grid
        issued >>= bits - precision

    # For the independent observer bracket the nonpositive exponent on a
    # 2^-190 grid. On this half-line exp has derivative at most one.
    z, _ = radical_floor(dist, den, 190)
    with localcontext() as ctx:
        ctx.prec = 240
        arg = -Decimal(z) / Decimal(1 << 190)
        assert Fraction(arg) == Fraction(-z, 1 << 190)
        allowance = Decimal(1) / Decimal(1 << 78)  # 2^-190 times the 2^112 weight scale
        ctx.prec = 86
        v = arg.exp()
        ctx.rounding = ROUND_FLOOR
        below = (v.next_minus() * (1 << 112) - allowance).to_integral_value(rounding=ROUND_FLOOR)
        ctx.rounding = ROUND_CEILING
        above = (v.next_plus() * (1 << 112)).to_integral_value(rounding=ROUND_CEILING)
    lo, hi = max(0, int(below)), min(1 << 112, int(above))
    assert 0 <= lo <= hi and hi - lo <= 2
    return issued, lo, hi


def nearest_fp32(numerator, denominator):
    t = Fraction(int(numerator), int(denominator))
    if t == 0:
        return np.uint32(0)
    center = np.float32(float(t))
    choices = (np.nextafter(center, np.float32(-np.inf)), center, np.nextafter(center, np.float32(np.inf)))
    def distance(v):
        return abs(Fraction(float(v)) - t), int(v.view(np.uint32)) % 2
    return min(choices, key=distance).view(np.uint32)


def audit(layer):
    with np.load(SCREEN / f"capture/layer-{layer:02}.npz", allow_pickle=False) as archive:
        k, v, qs = (physical(archive[key]) for key in ("key_words", "value_words", "query_words"))
        positions = archive["query_positions"]
    stored = json.loads((SCREEN / f"receipts/reader-{layer:02}.json").read_text())
    results = []
    for j, p in enumerate(positions):
        n = int(p) + 1
        ki, kp = integer_grid(k[:n])
        vi, vp = integer_grid(v[:n])
        vmax = np.abs(vi).max(axis=0).astype(object)
        v_for_square = vi if 128 * int(vmax.max())**2 < 2**62 else vi.astype(object)
        energy = (v_for_square**2).sum(axis=1)
        for h, q in enumerate(qs[j]):
            qi, qp = integer_grid(q)
            scores = dot_wide(ki, qi.astype(object))
            delta = max(scores) - scores
            lookup = {d: weights(d, 1 << (kp + qp), n.bit_length() + 32) for d in set(delta)}
            issued, lo, hi = np.array([lookup[d] for d in delta], dtype=object).T
            denominator = int(sum(issued)) << vp
            out = np.array([nearest_fp32(a, denominator) for a in issued @ vi], dtype="<u4")
            digest = sha256(out.tobytes()).hexdigest()
            ref = stored["calls"][j]["heads"][h]
            assert digest == ref["dense_output_FP32_sha256"]
            xo, xp = integer_grid(out.view("<f4").astype(np.float64))
            scale = max(vp, xp)
            xs = xo.astype(object) << (scale - xp)
            mass = sum(lo)
            residual = abs(((lo @ vi) << (scale-vp)) - mass * xs)
            residual += sum(hi-lo) * ((vmax << (scale-vp)) + abs(xs))
            a = int(residual @ residual)
            b = int(mass * (lo @ energy)) << (2 * (scale-vp))
            assert b > 0
            allowed = Fraction(ref["approximate_order"]["dense_observer"]["RMS_error_ratio_upper"])
            assert a * allowed.denominator**2 <= b * allowed.numerator**2
            ceiling = 0 if a == 0 else isqrt((a * 10**30 - 1) // b) + 1
            results.append({"rows": n, "head": h, "FP32_sha256": digest,
                            "independent_original_RMS_upper": f"{ceiling // 10**15}.{ceiling % 10**15:015d}"})
    return {"layer": layer, "heads": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps([audit(layer) for layer in (0, 13, 27)], indent=2) + "\n")
