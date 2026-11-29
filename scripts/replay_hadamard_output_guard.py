#!/usr/bin/env python3
"""Replay a paired Walsh INT4 output guard on frozen held-out layer rows.

Write a = e_candidate + e_baseline and b = e_candidate - e_baseline.
The exact difference in layer SSE is a.T @ G @ b, with G = W.T @ W.

For any thin factors U, s, V, with s nonnegative, let alpha bound
1 + ||V.T @ V - I||_2 and delta bound ||G - V diag(s**2) V.T||_2.
Write V_r for the retained columns and set L = alpha * I - V_r @ V_r.T.
The omitted matrix C obeys 0 <= C <= 2*tau*L in PSD order, where 2*tau
is the largest omitted s**2. On the support of L, conjugate C - tau*L
by the inverse square root of L to get a symmetric operator of norm at
most tau. Thus the omitted bilinear form is at most

    tau * (a.T @ L @ b + sqrt((a.T @ L @ a) * (b.T @ L @ b))).

The retained bilinear form plus this bound plus delta*||a||*||b|| is an
upper bound on the exact paired SSE difference. The replay defaults to
binary64 BLAS products and assumes conventional IEEE multiply/add or
FMA dot accumulation. With --controlled-products, the enclosure uses
only explicit elementwise products and sums. The residuals and weights
are treated as the binary64 values supplied to the guard. The replay
does not bound error from quantizer construction or deployed inference.
"""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import statistics
from time import perf_counter

import numpy as np

from replay_hadamard_layers import clipped_residual, quantization_residual, squared_norm
from replay_hadamard_signs import dyadic_signs, walsh

WIDTH = 128
RANKS = (0, 8, 32, 64, 128, 256, 512, 768, 896)
UNIT_ROUNDOFF = 2.0**-53
TINY_ROUNDOFF = 2.0**-1018


def upper_guard(left, right, right_vectors, singular_values, rank):
    # Approximate spectral quantities; this is the fast unverified diagnostic.
    left_norm2 = squared_norm(left)
    right_norm2 = squared_norm(right)
    inner = np.einsum('ij,ij->i', left, right)
    if rank:
        basis = right_vectors[:rank].T
        left_top = left @ basis
        right_top = right @ basis
        leading = np.einsum('ij,ij->i', left_top * singular_values[:rank] ** 2, right_top)
        left_norm2 -= squared_norm(left_top)
        right_norm2 -= squared_norm(right_top)
        inner -= np.einsum('ij,ij->i', left_top, right_top)
    else:
        leading = 0
    center = singular_values[rank] ** 2 / 2 if rank < len(singular_values) else 0
    radius = np.sqrt(np.maximum(0, left_norm2) * np.maximum(0, right_norm2))
    return leading + center * (inner + radius)


def up(value):
    return np.nextafter(value, np.inf)


def down(value):
    return np.nextafter(value, -np.inf)


def dot_roundoff(length):
    # Each term passes through at most 2*k roundings in a conventional dot.
    # gamma_{2*k} <= 4*k*u for 2*k*u <= 1/2. The absolute allowance covers
    # per-operation subnormal error and its amplification by those roundings.
    return 4 * length * UNIT_ROUNDOFF, length * TINY_ROUNDOFF


def controlled_matmul(left, right):
    """Compute dot products via binary64 ufuncs independent of BLAS."""
    columns = np.ascontiguousarray(right.T)
    block_width = 16
    depth = left.shape[1]
    block_rows = max(1, 262144 // (block_width * depth))
    result = np.empty((len(left), len(columns)), dtype=np.float64)
    for row in range(0, len(left), block_rows):
        row_range = slice(row, row + block_rows)
        for column in range(0, len(columns), block_width):
            column_range = slice(column, column + block_width)
            terms = left[row_range, None, :] * columns[None, column_range, :]
            result[row_range, column_range] = np.add.reduce(terms, axis=-1)
    return result


def norm_square_interval(vectors):
    estimate = np.add.reduce(vectors * vectors, axis=-1)
    coefficient, absolute = dot_roundoff(vectors.shape[-1])
    lower = np.maximum(0, down(down(estimate - absolute) / up(1 + coefficient)))
    upper = up(up(estimate + absolute) / down(1 - coefficient))
    return lower, upper


def frobenius_upper(matrix):
    return up(np.sqrt(norm_square_interval(matrix.ravel())[1]))


def inner_interval(left, right, left_norm, right_norm):
    estimate = np.add.reduce(left * right, axis=-1)
    coefficient, absolute = dot_roundoff(left.shape[-1])
    error = up(up(up(left_norm * right_norm) * coefficient) + absolute)
    return down(estimate - error), up(estimate + error)


def product_error_upper(left_error, right_error, left_norm, right_norm):
    return up(up(up(left_error * right_norm) + up(left_norm * right_error))
              + up(left_error * right_error))


def gram_error_upper(columns, product):
    norm = frobenius_upper(columns)
    dimension, rank = columns.shape
    coefficient, absolute = dot_roundoff(dimension)
    gram = product(columns.T, columns)
    gram.flat[::rank + 1] -= 1
    estimate = frobenius_upper(gram)
    # Diagonal subtraction is enclosed by a relative 4u padding.
    estimate = up(up(estimate * up(1 + 4 * UNIT_ROUNDOFF)) + rank * TINY_ROUNDOFF)
    rounding = up(up(up(norm * norm) * coefficient) + rank * absolute)
    return up(estimate + rounding)


def reconstruction_error_upper(weight, left, s, right_transpose, product):
    weighted = left * s
    estimate = product(weighted, right_transpose)
    error = frobenius_upper(weight - estimate)
    error = up(up(error * up(1 + 4 * UNIT_ROUNDOFF)) + weight.size * TINY_ROUNDOFF)
    weighted_norm = frobenius_upper(weighted)
    right_norm = frobenius_upper(right_transpose)
    coefficient, absolute = dot_roundoff(len(s))
    matrix_roundoff = up(up(up(weighted_norm * right_norm) * coefficient)
                         + weight.size * absolute)
    scale_error = up(up(weighted_norm * (4 * UNIT_ROUNDOFF)) + weighted.size * TINY_ROUNDOFF)
    return up(up(error + matrix_roundoff) + up(scale_error * right_norm))


def offline_enclosure(weight, left, s, right_transpose, product):
    u_error = gram_error_upper(left, product)
    v_error = gram_error_upper(right_transpose.T, product)
    epsilon = reconstruction_error_upper(weight, left, s, right_transpose, product)
    alpha = up(1 + v_error)
    left_norm = up(np.sqrt(up(1 + u_error)))
    right_norm = up(np.sqrt(alpha))
    largest = float(np.max(s))
    approximate_norm = up(up(left_norm * largest) * right_norm)
    weight_norm = up(approximate_norm + epsilon)
    # With X = U diag(s) V.T, split G - V diag(s**2) V.T at X.T @ X.
    # The two factors in the first error term need norms of both W and X.
    delta = up(up(epsilon * up(approximate_norm + weight_norm))
               + up(up(up(largest * largest) * alpha) * u_error))
    return dict(alpha=float(alpha), delta=float(delta), weight_norm=float(weight_norm),
                u_error=float(u_error), v_error=float(v_error), reconstruction_error=float(epsilon))


def projected_enclosures(vectors, vector_norm, basis, singular_values, alpha, product):
    raw = product(vectors, basis)
    rank = basis.shape[1]
    coefficient, absolute = dot_roundoff(vectors.shape[1])
    basis_frobenius = up(np.sqrt(up(rank * alpha)))
    raw_error = up(up(up(vector_norm * basis_frobenius) * coefficient) + rank * absolute)
    raw_norm_lower2, raw_norm_upper2 = norm_square_interval(raw)
    raw_norm_lower = np.maximum(0, down(down(np.sqrt(raw_norm_lower2)) - raw_error))
    raw_norm_upper = up(np.sqrt(raw_norm_upper2))
    scaled = raw * singular_values
    scaled_norm_upper = up(np.sqrt(norm_square_interval(scaled)[1]))
    scale_norm = float(np.max(singular_values))
    scaled_error = up(up(up(scale_norm * raw_error) + up(scaled_norm_upper * (4 * UNIT_ROUNDOFF)))
                      + rank * TINY_ROUNDOFF)
    return raw, raw_norm_lower, raw_norm_upper, raw_error, scaled, scaled_norm_upper, scaled_error


def enclosed_guard(left, right, right_vectors, s, rank, enclosure, product):
    alpha, delta, weight_norm = (enclosure[key] for key in ('alpha', 'delta', 'weight_norm'))
    _, left_norm2 = norm_square_interval(left)
    _, right_norm2 = norm_square_interval(right)
    left_norm = up(np.sqrt(left_norm2))
    right_norm = up(np.sqrt(right_norm2))
    _, inner_high = inner_interval(left, right, left_norm, right_norm)
    left_tail = up(alpha * left_norm2)
    right_tail = up(alpha * right_norm2)
    inner_high = up(alpha * inner_high)
    if rank:
        basis = right_vectors[:rank].T
        a, a_low, a_norm, a_error, a_s, a_s_norm, a_s_error = projected_enclosures(
            left, left_norm, basis, s[:rank], alpha, product)
        b, b_low, b_norm, b_error, b_s, b_s_norm, b_s_error = projected_enclosures(
            right, right_norm, basis, s[:rank], alpha, product)
        left_tail = np.maximum(0, up(left_tail - np.maximum(0, down(a_low * a_low))))
        right_tail = np.maximum(0, up(right_tail - np.maximum(0, down(b_low * b_low))))
        abi_low, _ = inner_interval(a, b, a_norm, b_norm)
        correction = product_error_upper(a_error, b_error, a_norm, b_norm)
        inner_high = up(inner_high - down(abi_low - correction))
        _, leading = inner_interval(a_s, b_s, a_s_norm, b_s_norm)
        leading = up(leading + product_error_upper(a_s_error, b_s_error, a_s_norm, b_s_norm))
    else:
        leading = 0
    next_sigma = float(np.max(s[rank:])) if rank < len(s) else 0
    center = up(up(next_sigma * next_sigma) / 2) if next_sigma else 0
    radius = up(np.sqrt(up(left_tail * right_tail)))
    tail = up(center * np.maximum(0, up(inner_high + radius)))
    spectral_error = up(up(delta * left_norm) * right_norm)
    # Input arrays are fl(e_c + e_b) and fl(e_c - e_b) for stored e_c,e_b.
    dimensions = left.shape[1]
    left_error = up(up(left_norm * (4 * UNIT_ROUNDOFF)) + dimensions * TINY_ROUNDOFF)
    right_error = up(up(right_norm * (4 * UNIT_ROUNDOFF)) + dimensions * TINY_ROUNDOFF)
    input_error = up(up(weight_norm * weight_norm) * product_error_upper(
        left_error, right_error, left_norm, right_norm))
    return up(up(leading + tail) + up(spectral_error + input_error))


def quantized_residuals(rows, signs):
    groups, peak, baseline = quantization_residual(rows, signs)
    candidate, clipped = clipped_residual(groups, baseline, peak)
    original_scale = signs / np.sqrt(len(signs))
    baseline = (walsh(baseline) * original_scale).reshape(len(rows), -1)
    candidate = (walsh(candidate) * original_scale).reshape(len(rows), -1)
    actual_changes = np.any(candidate != baseline, axis=1)
    np.testing.assert_equal(actual_changes, np.any(clipped, axis=1))
    return baseline, candidate, actual_changes


def elapsed(run, repetitions):
    if not repetitions:
        return None
    run()
    samples = []
    for _ in range(repetitions):
        start = perf_counter()
        run()
        samples.append(perf_counter() - start)
    return 1e3 * statistics.median(samples)


def error_metrics(values, reference):
    ratio = values / reference
    return {
        'nmse': float(values.sum() / reference.sum()),
        'mean': float(ratio.mean()),
        'p95': float(np.quantile(ratio, 0.95)),
        'p99': float(np.quantile(ratio, 0.99)),
        'max': float(ratio.max()),
    }


def dense_squared_norm_interval(out, residual, weight_frobenius):
    coefficient, absolute = dot_roundoff(residual.shape[1])
    residual_norm = up(np.sqrt(norm_square_interval(residual)[1]))
    output_roundoff = up(up(up(residual_norm * weight_frobenius) * coefficient)
                         + out.shape[1] * absolute)
    norm_lower2, norm_upper2 = norm_square_interval(out)
    norm_lower = np.maximum(0, down(down(np.sqrt(norm_lower2)) - output_roundoff))
    norm_upper = up(up(np.sqrt(norm_upper2)) + output_roundoff)
    return np.maximum(0, down(norm_lower * norm_lower)), up(norm_upper * norm_upper)


def compare(rows, mask, weight, right, singular, ranks, enclosure, product, repetitions):
    reference = squared_norm(rows @ weight.T)
    baseline, candidate, changed = quantized_residuals(rows, mask)
    baseline_out = baseline @ weight.T
    candidate_out = candidate @ weight.T
    b_sse = squared_norm(baseline_out)
    c_sse = squared_norm(candidate_out)
    difference = c_sse[changed] - b_sse[changed]
    b_changed = baseline[changed]
    c_changed = candidate[changed]
    weight_frobenius = frobenius_upper(weight)
    if product is np.matmul:
        dense_baseline = baseline_out[changed]
        dense_candidate = candidate_out[changed]
    else:
        dense_baseline = product(b_changed, weight.T)
        dense_candidate = product(c_changed, weight.T)
    b_sse_lower, b_sse_upper = dense_squared_norm_interval(
        dense_baseline, b_changed, weight_frobenius)
    c_sse_lower, c_sse_upper = dense_squared_norm_interval(
        dense_candidate, c_changed, weight_frobenius)
    verified_wins = c_sse_upper < b_sse_lower
    verified_losses = c_sse_lower > b_sse_upper
    left = c_changed + b_changed
    right_pair = c_changed - b_changed
    oracle = np.minimum(b_sse, c_sse)
    oracle_gain = b_sse.sum() - oracle.sum()
    dense_ms = elapsed(lambda: b_changed @ weight.T, repetitions)
    dense_all_ms = elapsed(lambda: baseline @ weight.T, repetitions)
    prep_pair_ms = elapsed(lambda: (c_changed + b_changed, c_changed - b_changed), repetitions)
    results = {
        'rows': len(rows), 'changed': int(changed.sum()),
        'dense_wins': int(np.count_nonzero(difference < 0)),
        'dense_losses': int(np.count_nonzero(difference > 0)),
        'dense_ties': int(np.count_nonzero(difference == 0)),
        'verified_wins': int(verified_wins.sum()), 'verified_losses': int(verified_losses.sum()),
        'dense_sign_undecided': int(np.count_nonzero(~(verified_wins | verified_losses))),
        'absmax': error_metrics(b_sse, reference), 'two_scale': error_metrics(c_sse, reference),
        'oracle': error_metrics(oracle, reference), 'one_dense_changed_ms': dense_ms,
        'one_dense_full_ms': dense_all_ms, 'prep_pair_ms': prep_pair_ms,
        'ranks': {},
    }
    for rank in ranks:
        if rank > len(singular):
            continue

        def fast():
            return upper_guard(left, right_pair, right, singular, rank)

        def bound():
            return enclosed_guard(left, right_pair, right, singular, rank, enclosure, product)

        upper_fast, upper_safe = fast(), bound()
        accept = upper_fast <= 0
        accept_safe = upper_safe <= 0
        guarded = b_sse.copy()
        guarded[changed] = np.where(accept_safe, c_sse[changed], b_sse[changed])
        if np.any(down(c_sse_lower - b_sse_upper) > upper_safe):
            raise ArithmeticError(f'paired and dense enclosures disagree at rank {rank}')
        fast_ms = elapsed(fast, repetitions)
        safe_ms = elapsed(bound, repetitions)
        results['ranks'][rank] = {
            'accepted_diagnostic': int(accept.sum()),
            'false_positive_diagnostic': int(np.count_nonzero(accept & (difference > 0))),
            'accepted_enclosed': int(accept_safe.sum()),
            'false_positive_enclosed': int(np.count_nonzero(accept_safe & (difference > 0))),
            'accepted_confirmed_wins': int(np.count_nonzero(accept_safe & verified_wins)),
            'accepted_confirmed_losses': int(np.count_nonzero(accept_safe & verified_losses)),
            'oracle_gain_fraction': (
                float((b_sse.sum() - guarded.sum()) / oracle_gain) if oracle_gain else None),
            'guarded': error_metrics(guarded, reference),
            'helper_fast_ms': fast_ms, 'helper_enclosed_ms': safe_ms,
            'projection_flops_per_dense_projection': 2 * rank / len(weight),
        }
    return results


def check_primitives(product):
    weight = np.array([[0.5, 0.25, -0.125], [0.75, -0.5, 0.0]])
    left, singular, right = np.linalg.svd(weight, full_matrices=False)
    left[0, 0] += 2.0**-24
    right[1, 0] -= 2.0**-25
    enclosure = offline_enclosure(weight, left, singular, right, product)
    base = np.array([[2.0, 0.25, -0.5], [1.0, 2.0, 3.0], [-2.0, 1.0, 0.0]])
    trial = np.array([[np.nextafter(2.0, np.inf), 0.25, -0.5], [-1.0, -2.0, -3.0], [0.0, 1.0, 1.0]])

    def exact_sse(vector):
        return sum(sum(Fraction(w) * Fraction(v) for w, v in zip(row, vector)) ** 2
                   for row in weight)

    exact = [exact_sse(c) - exact_sse(b) for c, b in zip(trial, base)]
    for rank in range(len(singular) + 1):
        upper = enclosed_guard(trial + base, trial - base, right, singular, rank, enclosure, product)
        if any(Fraction(result) < expected for result, expected in zip(upper, exact)):
            raise ArithmeticError(f'guard enclosure failed its exact check at rank {rank}')


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('fixture', type=Path, help='captured layer activation NPZ')
    parser.add_argument('--output', type=Path, required=True, help='report JSON')
    parser.add_argument('--mask', choices=('plain', 'dyadic'), default=['plain', 'dyadic'], nargs='+')
    parser.add_argument('--ranks', nargs='+', type=int, default=RANKS)
    parser.add_argument('--repetitions', type=int, default=5)
    parser.add_argument('--controlled-products', action='store_true',
                        help='use explicit binary64 multiplication and summation for enclosures')
    args = parser.parse_args()
    if min(args.ranks) < 0 or args.repetitions < 0:
        parser.error('ranks and repetitions must be nonnegative')
    np.seterr(over='raise', invalid='raise', under='ignore')
    product = controlled_matmul if args.controlled_products else np.matmul
    check_primitives(product)
    results = {}
    with np.load(args.fixture, allow_pickle=False) as fixture:
        split = fixture['splits']
        for index, name in enumerate(fixture['projection_names']):
            matrix = np.asarray(fixture[f'p{index}_w'], dtype=np.float64, order='C')
            rows = fixture[f'p{index}_x']
            if (matrix.ndim != 2 or rows.ndim != 2 or len(rows) != len(split)
                    or matrix.shape[1] != rows.shape[1] or rows.shape[1] % WIDTH
                    or not np.isfinite(rows).all() or not np.isfinite(matrix).all()):
                raise ValueError(f'invalid activations or weights for {name}')
            start = perf_counter()
            u, singular, right = np.linalg.svd(matrix, full_matrices=False)
            svd_seconds = perf_counter() - start
            start = perf_counter()
            enclosure = offline_enclosure(matrix, u, singular, right, product)
            enclosure_seconds = perf_counter() - start
            print(f'{name}: SVD {svd_seconds:.4f}s, spectral enclosure {enclosure_seconds:.4f}s', flush=True)
            output = {'svd_seconds': svd_seconds, 'enclosure_seconds': enclosure_seconds,
                      'weight_shape': matrix.shape, 'enclosure': enclosure,
                      'squared_singular_values': {rank: float(singular[rank] ** 2)
                                                 for rank in args.ranks if rank < len(singular)},
                      'masks': {}}
            calibration = rows[split == 'cal'].reshape(-1, WIDTH)
            for mask in args.mask:
                if mask == 'plain':
                    signs = np.ones(WIDTH, dtype=np.int64)
                else:
                    temperature = np.sqrt(2 * np.log(2 * calibration.size))
                    signs = dyadic_signs(calibration, temperature)
                output['masks'][mask] = {}
                for stratum in ('in', 'shift'):
                    print(f'{name} [{mask} / {stratum}]', flush=True)
                    output['masks'][mask][stratum] = compare(
                        rows[split == stratum], signs, matrix, right, singular, args.ranks,
                        enclosure, product, args.repetitions)
            results[name] = output
    report = {
        'block': WIDTH,
        'numpy_version': np.__version__,
        'enclosure_products': 'explicit_binary64' if args.controlled_products else 'binary64_blas_model',
        'timing_repetitions': args.repetitions,
        'projections': results,
    }
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
