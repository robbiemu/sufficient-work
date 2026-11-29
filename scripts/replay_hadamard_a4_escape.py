#!/usr/bin/env python3
"""Certify a row's activation-induced linear output error before its projection.

For the block-orthogonal signed Walsh map R, a packed code c and a stored
binary32 group scale h represent q=c*h exactly in real arithmetic. The target is

    ||W(R.T q - x)||² <= tau ||x||².

A4 uses a fixed, independently supplied policy. Escapes repeat quantization at
A8 absmax and use unquantized x if the A8 check also fails. The input and
rounding-residual energies use binary32 as in a fused packer. One optional
binary32 dot with a folded right singular vector tightens the spectral bound.
All bound endpoints after these reductions use outward-rounded binary64.

The replay's forward transform is binary64 Walsh plus a single cast to
binary32. It assumes finite IEEE arithmetic, round-to-nearest, gradual
underflow and no overflow in admitted reductions. The output guarantee
concerns the stored weight and the exact linear map on the represented grid.
Weights folded or multiplied in a lower precision need their own allowance.
"""

import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from replay_hadamard_layers import squared_norm
from replay_hadamard_output_guard import (
    controlled_matmul, dense_squared_norm_interval, down, frobenius_upper,
    norm_square_interval, offline_enclosure, up,
)
from replay_hadamard_practical import Q, WIDTH, prepared_groups, quantized_groups
from replay_hadamard_signs import walsh


U32 = 2.0**-24
U64 = 2.0**-53
MIN32 = 2.0**-149
NORMAL32 = 2.0**-126
A8 = 127
CAL_QUANTILES = (0.50, 0.90, 0.95, 0.99)
DOMAINS = ("prose", "code")


def rotation_allowance(n):
    # One exact signed load and log2(WIDTH) binary64 butterflies. At each
    # stage the Euclidean rounding error is <= u times the stage norm.
    # The rounded square root, division and final binary32 cast give
    # ||fl32(R x)-R x|| <= 2*u32 ||x|| + sqrt(n)*minsubnormal32.
    if WIDTH > 2**20:
        raise ValueError("recheck the binary64 Walsh error for this width")
    return 2 * U32, up(np.sqrt(n)) * MIN32


def energy_norm_interval(estimate, n):
    # Each path in a conventional nonnegative sum of squares has <= 2*n
    # roundings. The additive term allows for tiny products/partial sums.
    coefficient = 4 * n * U32
    if coefficient >= 0.5:
        raise ValueError("row is too wide for the binary32 reduction bound")
    absolute = 8 * n * MIN32
    low = np.maximum(0, down(down(estimate - absolute) / up(1 + coefficient)))
    high = up(up(estimate + absolute) / down(1 - coefficient))
    return np.maximum(0, down(np.sqrt(low))), up(np.sqrt(high))


def energy32(values):
    return np.sum(values * values, axis=-1, dtype=np.float32).astype(np.float64)


def weight_constants(weight, signs):
    start = perf_counter()
    left, singular, right = np.linalg.svd(weight, full_matrices=False)
    if len(singular) < 2:
        raise ValueError("the optional leading-direction guard needs two singular values")
    # Checked once per stored matrix. No SVD accuracy assumption is needed.
    enclosure = offline_enclosure(weight, left, singular, right, controlled_matmul)
    elapsed = perf_counter() - start
    n = weight.shape[1]
    rho, tiny = rotation_allowance(n)
    alpha, delta = enclosure["alpha"], enclosure["delta"]
    leading = right[0]
    direction = (walsh(leading.reshape(-1, WIDTH) * signs) / np.sqrt(WIDTH)).astype(np.float32).ravel()
    leading_norm = up(np.sqrt(alpha))
    direction_error = up(up(rho * leading_norm) + tiny)
    # G <= (delta + alpha*s1²) I + (s0²-s1²) v0 v0.T, where s0,s1
    # are the first two supplied singular values and v0 is the first row of Vt.
    return {
        "weight_norm": enclosure["weight_norm"],
        "tail": up(delta + up(alpha * up(singular[1]**2))),
        "gap": up(up(singular[0]**2) - down(singular[1]**2)),
        "direction": direction, "direction_error": direction_error,
        "direction_norm": up(leading_norm + direction_error),
        "weight_frobenius": frobenius_upper(weight), "offline_seconds": elapsed,
    }


def upper_ratios(groups, decoded, constants, *, with_direction=True):
    """Use only rounded pack input, represented grid values and weight metadata."""
    a = groups.reshape(len(groups), -1)
    n = a.shape[1]
    rho, tiny = rotation_allowance(n)
    with np.errstate(over="ignore", invalid="ignore"):
        low_a, high_a = energy_norm_interval(energy32(a), n)
        residual = decoded.astype(np.float32).reshape(a.shape) - a
        _, high_e = energy_norm_interval(energy32(residual), n)
    low_x = np.maximum(0, down(down(low_a - tiny) / up(1 + rho)))
    high_x = up(up(high_a + tiny) / down(1 - rho))
    rotation_error = up(up(rho * high_x) + tiny)
    # q is the exact product of a small integer and a binary32 scale.
    # For e32=fl32(fl32(q)-a), the two roundings cost at most
    # 8*u32*(||e32||+||a||)+8*sqrt(n)*minsubnormal32. This also
    # covers a single FMA for the residual.
    residual_error = up(up((8 * U32) * up(high_e + high_a)) + up(8 * tiny))
    source_error = up(rotation_error + residual_error)
    weight_norm = constants["weight_norm"]
    global_norm = up(weight_norm * up(high_e + source_error))
    valid = (low_x > 0) & np.isfinite(low_x) & np.isfinite(high_x)

    def normalize(bound):
        ratio = np.full(len(a), np.inf)
        use = valid & np.isfinite(bound)
        ratio[use] = up(up(bound[use] / low_x[use])**2)
        return ratio

    if not with_direction:
        return normalize(global_norm), None
    with np.errstate(over="ignore", invalid="ignore"):
        dot = np.sum(residual * constants["direction"], axis=1, dtype=np.float32).astype(np.float64)
    dot_round = up(up((4 * n * U32) * constants["direction_norm"]) + constants["direction_error"])
    dot_upper = up(up(abs(dot) + up(dot_round * high_e)) + 8 * n * MIN32)
    leading_sse = up(up(constants["tail"] * up(high_e**2)) + up(constants["gap"] * up(dot_upper**2)))
    leading_norm = up(up(np.sqrt(leading_sse)) + up(weight_norm * source_error))
    # Either enclosure is available when paying for the direction stream.
    leading_norm = np.fmin(global_norm, leading_norm)
    return normalize(global_norm), normalize(leading_norm)


def a8_limits(weight_norm, n):
    # In ideal arithmetic the largest-magnitude coordinate is exact, while
    # each other squared error is bounded by both its input square and
    # (peak/(2*A8))². The exact worst-case ratio is (w-1)/(4*A8²+w-1).
    ideal = up(up(weight_norm**2) * up((WIDTH - 1) / (4 * A8**2 + WIDTH - 1)))
    # For regular binary32 groups h/peak lies in (1+-u32)^2 / A8.
    # The peak code is exact (+-A8), so its decoded error is <=3u32*peak.
    # Other coordinates have error <= peak*(1/(2*A8)+10u32), allowing
    # the rounded reciprocal, multiplication, nearest-integer and clamp.
    # If at least one peak >= 128*minnormal and every nonzero peak is
    # this large, h and its reciprocal are normal. Then ||Rx|| >=
    # (128*minnormal - tiny)/(1+rho).
    rho, tiny = rotation_allowance(n)
    low_x = down(down(128 * NORMAL32 - tiny) / up(1 + rho))
    if low_x <= 0:
        raise ValueError("the regular A8 bound requires a narrower row")
    relative = up(rho + up(tiny / low_x))
    per_nonpeak = up(up(1 / (2 * A8)) + 10 * U32)
    amp = up(np.sqrt(up(up((3 * U32)**2) + up((WIDTH - 1) * up(per_nonpeak**2)))))
    total = up(up(amp * up(1 + relative)) + relative)
    return float(ideal), float(up(up(weight_norm * total)**2))


def audit_output(rows, decoded, signs, weight, constants, product):
    # Reconstruct from actual integer codes times their stored FP32 scale,
    # independently of the rounded pack residual used to make the decision.
    n = weight.shape[1]
    decoded = decoded.reshape(len(rows), -1, WIDTH)
    inverse = (walsh(decoded) * (signs / np.sqrt(WIDTH))).reshape(len(rows), n)
    error = inverse - rows
    observed = product(error, weight.T)
    observed_sse = squared_norm(observed)
    _, dense_high = dense_squared_norm_interval(observed, error, constants["weight_frobenius"])
    _, quant2 = norm_square_interval(decoded.reshape(len(rows), n))
    _, error2 = norm_square_interval(error)
    # The emitted grid is on the binary32 lattice, so nonzero Walsh
    # intermediate values comfortably exceed binary64's normal floor.
    inverse_round = up(up((4 * (WIDTH.bit_length() + 2) * U64) * up(np.sqrt(quant2)))
                       + up((4 * U64) * up(np.sqrt(error2))))
    error_norm_upper = up(up(np.sqrt(dense_high)) + up(constants["weight_norm"] * inverse_round))
    input_low = norm_square_interval(rows.astype(np.float64))[0]
    ratio = np.full(len(rows), np.inf)
    nonzero = input_low > 0
    ratio[nonzero] = up(up(error_norm_upper[nonzero]**2) / input_low[nonzero])
    ratio[(observed_sse == 0) & ~nonzero] = 0.0
    return observed_sse, ratio


def metrics(sse, reference, input_energy):
    relative = np.divide(sse, reference, out=np.zeros_like(sse), where=reference > 0)
    if np.any((reference == 0) & (sse > 0)):
        raise ValueError("a relative diagnostic is undefined on a zero layer output")
    absolute = np.divide(sse, input_energy, out=np.zeros_like(sse), where=input_energy > 0)
    return {"layer_nmse": float(sse.sum() / reference.sum()) if reference.sum() else 0.0,
            "p99_relative_sse": float(np.quantile(relative, .99)),
            "max_relative_sse": float(relative.max()),
            "max_sse_per_input_energy": float(absolute.max())}


def run_projection(x, weight, bias, cal, domains, test, signs, clip, caps, batch, explicit):
    constants = weight_constants(weight, signs)
    ideal, regular = a8_limits(constants["weight_norm"], weight.shape[1])
    product = controlled_matmul if explicit else np.matmul
    output = {"alpha": clip, "group_width": WIDTH, "weight_norm_upper": constants["weight_norm"],
              "offline_enclosure_seconds": constants["offline_seconds"],
              "a8_ideal_cap": ideal, "a8_regular_cap": regular,
              "one_direction_metadata_bytes": 4 * weight.shape[1],
              "one_direction_macs_per_dense_mac": 1 / len(weight)}
    subset = np.flatnonzero(cal | test)
    cal, test, domains = cal[subset], test[subset], domains[subset]
    pieces = []
    for start in range(0, len(subset), batch):
        indices = subset[start:start + batch]
        rows = x[indices]
        with np.errstate(over="ignore"):
            _, groups, peak = prepared_groups(rows, signs)
        overflow = ~np.isfinite(peak).all(axis=(1, 2))
        # A finite input can overflow when cast to binary32 after rotation.
        # Such rows always use x, including in the unconditional A4/A8
        # comparison. Zero placeholders keep the batch computations finite.
        if np.any(overflow):
            groups[overflow] = 0
            peak[overflow] = 0
        peaks = peak.reshape(len(rows), -1)
        regular8 = np.any(peaks > 0, axis=1) & np.all((peaks == 0) | (peaks >= 128 * NORMAL32), axis=1)
        record = {"input_energy": squared_norm(rows.astype(np.float64)), "overflow": overflow,
                  "reference": squared_norm(rows @ weight.T + bias), "regular8": regular8}
        for bits, levels, alpha in ((4, Q, clip), (8, A8, 1.0)):
            decoded, _ = quantized_groups(groups, peak, alpha, levels=levels)
            global_bound, leading = upper_ratios(groups, decoded, constants, with_direction=bits == 4)
            record[f"global{bits}"] = global_bound
            if bits == 4:
                record["rank1_4"] = leading
            record[f"sse{bits}"], record[f"audit{bits}"] = audit_output(
                rows, decoded, signs, weight, constants, product)
            record[f"sse{bits}"][overflow] = 0
            record[f"audit{bits}"][overflow] = 0
        pieces.append(record)
    data = {key: np.concatenate([piece[key] for piece in pieces]) for key in pieces[0]}
    if (np.any(data["audit4"] > data["rank1_4"]) or np.any(data["audit4"] > data["global4"])
            or np.any(data["audit8"] > data["global8"])
            or np.any(data["audit8"][data["regular8"]] > regular)):
        raise ArithmeticError("independent dense output audit exceeded a certificate endpoint")
    output["calibration_rows"] = int(cal.sum())
    output["domains"] = {}
    for domain in DOMAINS:
        use = test & (domains == domain)
        output["domains"][domain] = {"rows": int(use.sum()),
                                     "rotation_overflow_to_reference": int(np.sum(data["overflow"][use])),
                                     "regular_a8_rows": int(np.sum(data["regular8"][use])),
                                     "a4": metrics(data["sse4"][use], data["reference"][use], data["input_energy"][use]),
                                     "a8": metrics(data["sse8"][use], data["reference"][use], data["input_energy"][use])}
    for label, key in (("global", "global4"), ("rank1", "rank1_4")):
        thresholds = {f"fixed_{cap:g}": cap for cap in caps}
        thresholds.update({f"cal_q{int(100*q)}": float(np.quantile(data[key][cal], q, method="higher"))
                           for q in CAL_QUANTILES})
        output[label] = {}
        for desc, threshold in thresholds.items():
            if not np.isfinite(threshold):
                raise ValueError("calibration contains too many rows needing the reference path")
            admitted4 = data[key] <= threshold
            # Even after paying for the optional leading dot on A4, A8
            # only requires the global energy guard or its regular-group bound.
            a8_bound = np.where(data["regular8"], np.minimum(data["global8"], regular), data["global8"])
            admitted8 = ~admitted4 & (a8_bound <= threshold)
            out_sse = np.where(admitted4, data["sse4"], np.where(admitted8, data["sse8"], 0))
            audited = np.where(admitted4, data["audit4"], np.where(admitted8, data["audit8"], 0))
            if np.any(audited > threshold):
                raise ArithmeticError("a routed output exceeds its threshold in the independent dense audit")
            result = {"tau": threshold}
            for domain in DOMAINS:
                use = test & (domains == domain)
                result[domain] = {"a4_rows": int(np.count_nonzero(use & admitted4)),
                                  "a8_rows": int(np.count_nonzero(use & admitted8)),
                                  "reference_rows": int(np.count_nonzero(use & ~(admitted4 | admitted8))),
                                  "cascade_direction_checks": int(np.count_nonzero(
                                      use & ~data["overflow"] & (data["global4"] > threshold))) if label == "rank1" else 0,
                                  "a8_regular_shortcuts": int(np.count_nonzero(
                                      use & admitted8 & data["regular8"] & (regular <= threshold))),
                                  "max_audited_sse_per_input_energy": float(audited[use].max()),
                                  **metrics(out_sse[use], data["reference"][use], data["input_energy"][use])}
            output[label][desc] = result
    return output


def check_primitives():
    from fractions import Fraction
    w = np.array([[1., .25, -.5], [0., -.75, .125]])
    weight = np.pad(w, ((0, 0), (0, WIDTH - w.shape[1])))
    signs = np.ones(WIDTH, dtype=np.int64)
    const = weight_constants(weight, signs)
    x = np.array([[0] * WIDTH, [1, -1] + [0] * (WIDTH - 2),
                  [2.0**-149] + [0] * (WIDTH - 1), [2.0**-30] * WIDTH], dtype=np.float32)
    _, groups, peaks = prepared_groups(x, signs)
    decoded, _ = quantized_groups(groups, peaks, .875, levels=Q)
    global_upper, tighter = upper_ratios(groups, decoded, const)
    actual, high = audit_output(x, decoded, signs, weight, const, controlled_matmul)
    if np.any(high > global_upper) or np.any(high > tighter) or actual[0] != 0:
        raise ArithmeticError("the guard failed on zero, cancellation or tiny inputs")
    ideal, _ = a8_limits(1.0, WIDTH)
    if Fraction(ideal) < Fraction(WIDTH - 1, 4 * A8**2 + WIDTH - 1):
        raise ArithmeticError("ideal bound rounded inward")
    # One minimum subnormal vanishes on the binary32 normalized transform;
    # the regular-group shortcut must exclude it.
    if np.any(groups[2]) or not np.isinf(global_upper[2]):
        raise ArithmeticError("a subnormal input escaped the conservative fallback")
    # Each other coordinate straddles a half step. Include the first
    # permitted normal scale and large peaks which can overflow FP32 sums.
    peaks = np.exp2(np.array([-119, -90, 0, 50, 120], dtype=np.float32))
    near = np.repeat((peaks / (2 * A8))[:, None], WIDTH, axis=1)
    near[:, ::2] = np.nextafter(near[:, ::2], np.float32(0))
    near[:, 1::2] = np.nextafter(near[:, 1::2], np.float32(np.inf))
    near[:, 0] = peaks
    near = near[:, None, :]
    decoded, _ = quantized_groups(near, peaks[:, None, None], 1.0, levels=A8)
    relative = squared_norm((decoded - near)[:, 0]) / squared_norm(near[:, 0].astype(np.float64))
    if np.any(relative > a8_limits(1.0, WIDTH)[1]):
        raise ArithmeticError("regular A8 bound failed at a rounding boundary")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("fixture", type=Path)
    parser.add_argument("--policies", type=Path, help="deployed static-policy JSON; default plain absmax")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--caps", default=(.05, .1, .15, .2), type=float, nargs="+")
    parser.add_argument("--batch", default=96, type=int)
    parser.add_argument("--projection", type=int, nargs="+")
    parser.add_argument("--controlled-audit", action="store_true", help="explicit binary64 products for the dense output audit")
    args = parser.parse_args()
    if args.batch <= 0 or any(cap < 0 or not np.isfinite(cap) for cap in args.caps):
        parser.error("batch must be positive and caps must be finite and nonnegative")
    check_primitives()
    policies = json.loads(args.policies.read_text())["projections"] if args.policies else {}
    out = {"group_width": WIDTH, "calibration_quantiles": CAL_QUANTILES, "fixed_caps": args.caps,
           "dense_audit": "explicit_binary64" if args.controlled_audit else "binary64_blas_model",
           "projections": {}}
    with np.load(args.fixture, allow_pickle=False) as fixture:
        split, names = fixture["splits"], fixture["projection_names"]
        if set(split) == {"cal", "in", "shift"}:
            domains = np.where(split == "shift", "code", "prose")
            test = split != "cal"
        elif set(split) == {"cal", "val", "test"}:
            domains, test = fixture["domains"], split == "test"
        else:
            raise ValueError("expected the frozen layer or corpus split")
        for i in (args.projection if args.projection is not None else range(len(names))):
            name = str(names[i])
            print(f"Auditing A4 and A8 routes for {name}", flush=True)
            if args.policies:
                deployed = policies[name]["deployed"]
                policy = policies[name]["policies"][deployed]
                signs, clip = np.asarray(policy["signs"], dtype=np.int8), float(policy["alpha"])
            else:
                deployed, clip, signs = "plain_absmax", 1.0, np.ones(WIDTH, dtype=np.int8)
            weight = np.asarray(fixture[f"p{i}_w"], dtype=np.float64, order="C")
            x = fixture[f"p{i}_x"]
            if (x.dtype != np.float32 or x.ndim != 2 or weight.ndim != 2 or len(x) != len(split)
                    or x.shape[1] != weight.shape[1] or x.shape[1] % WIDTH or signs.shape != (WIDTH,)
                    or np.any(abs(signs) != 1) or not 0 < clip <= 1
                    or not np.isfinite(x).all() or not np.isfinite(weight).all()):
                raise ValueError(f"invalid arrays or static policy for {name}")
            bias = fixture[f"p{i}_b"] if f"p{i}_b" in fixture else 0
            result = run_projection(x, weight, bias, split == "cal", domains, test, signs, clip,
                                    args.caps, args.batch, args.controlled_audit)
            out["projections"][name] = {"policy": deployed, **result}
            args.output.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
