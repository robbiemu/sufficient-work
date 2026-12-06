"""Check page fields near cancellation, magnitude, and lattice boundaries."""

import argparse
from fractions import Fraction
from pathlib import Path

import numpy as np

from native import NativeSealer
from replay import oracle
from seal import MODES, bf16_words, merge_scales, seal_tiles, widen


def fixtures():
    rng = np.random.default_rng(20261206)
    shape = (128, 128)
    integers = rng.integers(-128, 128, shape).astype(np.float32)
    scales = [np.ldexp(integers, scale) for scale in (-55, -34, -12, 0, 8)]
    offset = 2.**15 + 2.**8 * np.sign(integers)
    mixed = scales[0].copy()
    mixed[:, 0] = np.where(integers[:, 0] < 0, -2.**16, 2.**16)
    zero = np.zeros(shape, dtype=np.float32)
    # This channel encodes a zero proxy for the tiny input while another
    # row has a sizable normalized error, exercising the truncation floor.
    tiny = zero.copy()
    tiny[:3, 0] = [-504., 6.3125, 2.**-55]
    raw = bf16_words(np.stack([zero, offset, mixed, tiny, *scales]).astype(np.float32))
    return raw, raw[::-1].copy()


def upper_rows(values):
    return oracle.norm_bounds(values.reshape(-1, 32, 128))[1].max(1)


def check_geometry(k, v, result):
    k, v = [widen(x).astype(np.float64) for x in (k, v)]
    km, ks, vm, vs = [widen(x).astype(np.float64) for x in (result.km, result.ks, result.vm, result.vs)]
    k_code = 4*result.key_high.astype(np.int16) + (result.shared & 3)
    v_code = result.shared // 4
    kp, vp = km[:, None, :] + ks[:, None, :]*k_code, vm[:, None, :] + vs[:, None, :]*v_code
    geometry = result.metadata
    intercept = np.repeat(oracle.norm_bounds(km)[1], 4)
    checks = [(0, np.maximum(intercept, upper_rows(kp))), (1, upper_rows(k))]
    for row, matrix in ((2, v), (4, k - kp), (6, v - vp), (8, k_code)):
        checks.append((row, upper_rows(matrix)))
        # SVD is an independent numerical check of the operator fields.
        op = np.linalg.svd(matrix.reshape(-1, 32, 128), compute_uv=False)[:, 0]
        checks.append((row + 1, op))
    if geometry.shape[0] == 12:
        scaled = (k - kp) / np.maximum(ks[:, None, :], 2.**-34)
        checks.append((10, upper_rows(scaled)))
        checks.append((11, np.linalg.svd(scaled.reshape(-1, 32, 128), compute_uv=False)[:, 0]))
        if np.any(geometry[11] > 8.*geometry[10]):
            raise ArithmeticError("scaled operator field exceeds its row cap")
    for field, reference in checks:
        if np.any(reference > geometry[field]):
            raise ArithmeticError(f"tile field {field} failed its independent check")
    if np.any(oracle.norm_bounds(v)[0].max(1) < result.value_lower):
        raise ArithmeticError("value lower endpoint exceeded the directed lower norm")
    if np.any(np.maximum(upper_rows(v), upper_rows(vp)).reshape(-1, 4).max(1) > result.value_upper):
        raise ArithmeticError("value upper endpoint failed its independent check")
    upper, lower, tolerance = merge_scales(result)
    if not 2.**-34 <= lower <= upper <= 2.**22 or Fraction(tolerance) < Fraction(lower)/20:
        raise ArithmeticError("value scale aggregation failed")


def check_domains(sealer):
    raw = np.zeros((1, 128, 128), dtype=np.uint16)
    zero = sealer(raw, raw)
    if np.any(zero.metadata) or merge_scales(zero) != (0., 0., 0.):
        raise ArithmeticError("zero must retain zero endpoints")
    prior_lower, prior_upper = 1. + 3.*2.**-25, 1. + 5.*2.**-25
    upper, lower, _ = merge_scales(zero, prior_lower, prior_upper)
    if upper < prior_upper or lower > prior_lower:
        raise ArithmeticError("previous scales must round outward on storage")
    for word in (0x2381, 0x2401, 0x4781, 0x7F80, 0x7FC0):
        bad = raw.copy()
        bad[0, 0, 0] = word
        try:
            sealer(raw, bad)
        except ValueError:
            continue
        raise ArithmeticError(f"unsupported BF16 operand admitted: {word:#06x}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path)
    parser.add_argument("--slope", action="store_true", help="verify the native slope layout and its default prefix")
    args = parser.parse_args()
    if args.slope and not args.native:
        parser.error("--slope requires --native")
    k, v = fixtures()
    arms = {mode: lambda x, y, mode=mode: seal_tiles(x, y, mode) for mode in MODES}
    if args.native:
        arms["native_four"] = NativeSealer(args.native)
    if args.slope:
        arms["native_four_slope"] = NativeSealer(args.native, slope=True)
    for mode, sealer in arms.items():
        check_geometry(k, v, sealer(k, v))
        check_domains(sealer)
        print(f"{mode} passed")
    if args.slope:
        ordinary, scaled = [arms[mode](k, v) for mode in ("native_four", "native_four_slope")]
        for field in ordinary.__dataclass_fields__:
            lhs, rhs = getattr(ordinary, field), getattr(scaled, field)
            if field == "metadata":
                rhs = rhs[:10]
            if lhs.tobytes() != rhs.tobytes():
                raise ArithmeticError(f"native slope changed the original field {field}")


if __name__ == "__main__":
    main()
