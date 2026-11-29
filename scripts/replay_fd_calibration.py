#!/usr/bin/env python3
"""Replay covariance sketches on a scale bank and fixed-grid weight rounding."""

from time import perf_counter

import numpy as np


ROWS = 2048
WIDTH = 96
OUTPUTS = 24
LEVELS = 3
SCALES = np.linspace(0.45, 1.20, 11)
RANKS = (8, 16, 32)
REGIMES = ("rank_four", "thin_tail", "decaying", "isotropic")
SEEDS = (0, 1, 2)
GUARD = 1e-10


def activations_and_weights(regime, seed):
    rng = np.random.default_rng(seed)
    axes, _ = np.linalg.qr(rng.normal(size=(WIDTH, WIDTH)))
    if regime == "rank_four":
        scales = np.r_[np.ones(4), np.zeros(WIDTH - 4)]
    elif regime == "thin_tail":
        scales = np.r_[np.ones(4), np.full(WIDTH - 4, 0.03)]
    elif regime == "decaying":
        scales = 1 / np.sqrt(np.arange(1, WIDTH + 1))
    else:
        scales = np.ones(WIDTH)
    inputs = (rng.normal(size=(ROWS, WIDTH)) * scales) @ axes.T / np.sqrt(ROWS)
    return inputs, rng.normal(size=(OUTPUTS, WIDTH))


def frequent_directions(inputs, rank):
    block = np.empty((0, inputs.shape[1]))
    delta = 0.0
    for start in range(0, len(inputs), rank):
        block = np.concatenate((block, inputs[start:start + rank]), axis=0)
        if len(block) <= rank:
            continue
        _, singular, basis = np.linalg.svd(block, full_matrices=False)
        shift = singular[rank - 1] ** 2
        delta += shift
        block = np.sqrt(np.maximum(singular[:rank - 1] ** 2 - shift, 0))[:, None] * basis[:rank - 1]
    return block, delta


def codes(prediction, step):
    return np.clip(np.rint(prediction / step), -LEVELS, LEVELS).astype(np.int8)


def bank_residuals(weights, step):
    bank_steps = step[:, None, None] * SCALES[None, :, None]
    return weights[:, None, :] - bank_steps * codes(weights[:, None, :], bank_steps)


def bank_scores(residuals, gram):
    return np.sum((residuals @ gram) * residuals, axis=-1)


def streaming_gram(inputs, block_rows):
    width = inputs.shape[1]
    gram = np.zeros((width, width))
    for start in range(0, len(inputs), block_rows):
        batch = inputs[start:start + block_rows]
        gram += batch.T @ batch
    return gram


def certificate_counts(residuals, scores, delta):
    output_rows = np.arange(len(residuals))
    chosen = scores.argmin(axis=1)
    winners = residuals[output_rows, chosen]
    difference = winners[:, None, :] - residuals
    total = winners[:, None, :] + residuals
    trace = np.sum(difference * total, axis=-1)
    diameter = np.linalg.norm(difference, axis=-1) * np.linalg.norm(total, axis=-1)
    positive_trace = np.maximum((trace + diameter) / 2, 0)
    upper_gaps = scores[output_rows, chosen, None] - scores + delta * positive_trace
    upper_gaps[output_rows, chosen] = -np.inf
    return chosen, np.all(upper_gaps < -GUARD, axis=1)


def dense_round(weights, step, gram, damping):
    hessian = gram + damping * np.eye(weights.shape[1])
    inverse_factor = np.linalg.cholesky(np.linalg.inv(hessian)).T
    working = weights.copy()
    predicted = np.empty_like(weights)
    rounded = np.empty(weights.shape, dtype=np.int8)
    for col in range(weights.shape[1]):
        predicted[:, col] = working[:, col]
        rounded[:, col] = codes(predicted[:, col], step)
        removal = (predicted[:, col] - step * rounded[:, col]) / inverse_factor[col, col]
        working[:, col:] -= removal[:, None] * inverse_factor[col, col:]
    return rounded, predicted


def solve_from_cholesky(factor, column):
    solved = column.copy()
    for row in range(len(solved)):
        solved[row] = (solved[row] - factor[row, :row] @ solved[:row]) / factor[row, row]
    for row in range(len(solved) - 1, -1, -1):
        solved[row] = (solved[row] - factor[row + 1:, row] @ solved[row + 1:]) / factor[row, row]
    return solved


def update_cholesky(factor, column):
    """Update the lower factor for adding the outer product of column."""
    remaining = column.copy()
    for row in range(len(remaining)):
        old_diagonal = factor[row, row]
        new_diagonal = np.hypot(old_diagonal, remaining[row])
        cosine_scale = new_diagonal / old_diagonal
        sine_scale = remaining[row] / old_diagonal
        factor[row, row] = new_diagonal
        below = factor[row + 1:, row]
        tail = remaining[row + 1:]
        below[:] = (below + sine_scale * tail) / cosine_scale
        tail[:] = cosine_scale * tail - sine_scale * below


def suffix_system(sketch, ridge):
    height, width = sketch.shape
    factor = np.eye(height) * np.sqrt(ridge)
    updates = np.empty_like(sketch)
    diagonal = np.empty(width)
    for col in range(width - 1, -1, -1):
        key = sketch[:, col]
        update = solve_from_cholesky(factor, key)
        updates[:, col] = update
        denominator = 1 + key @ update
        diagonal[col] = 1 / (ridge * denominator)
        update_cholesky(factor, key)
    return updates, diagonal


def sketch_round(weights, step, sketch, damping, delta, sharp=False):
    height, width = sketch.shape
    use_interval = sharp and delta > GUARD * damping
    ridges = (damping, damping + delta) if use_interval else (damping + delta / 2,)
    systems = [suffix_system(sketch, ridge) for ridge in ridges]
    moment = np.zeros((len(weights), height))
    solved = [np.zeros_like(moment) for _ in ridges]
    prefix_sq = np.zeros(len(weights))
    rounded = np.empty(weights.shape, dtype=np.int8)
    predicted = np.empty_like(weights)
    safe_here = np.empty(weights.shape, dtype=bool)
    boundary = step[:, None] * (np.arange(-LEVELS, LEVELS) + 0.5)

    for col in range(width):
        key = sketch[:, col]
        corrections = [solution @ key for solution in solved]
        predicted[:, col] = weights[:, col] - sum(corrections) / len(corrections)
        rounded[:, col] = codes(predicted[:, col], step)
        if use_interval:
            diagonal_drop = (systems[0][1][col] - systems[1][1][col]) / delta
            projected = np.sum(solved[0] * (moment - ridges[1] * solved[1]), axis=1)
            residual_sq = max(diagonal_drop, 0) * np.maximum(prefix_sq + projected, 0)
            radius = delta * np.sqrt(residual_sq) / 2
        else:
            residual_sq = prefix_sq + np.sum(solved[0] * (moment - ridges[0] * solved[0]), axis=1)
            radius = delta * np.sqrt(np.maximum(residual_sq, 0)) / (2 * damping)
        margin = np.min(abs(predicted[:, col, None] - boundary), axis=1)
        safe_here[:, col] = margin > radius + GUARD

        residual = step * rounded[:, col] - weights[:, col]
        for solution, correction, (updates, _) in zip(solved, corrections, systems):
            solution += (residual + correction)[:, None] * updates[:, col]
        moment += residual[:, None] * key
        prefix_sq += residual ** 2
    return rounded, predicted, np.logical_and.accumulate(safe_here, axis=1)


def check_interval_endpoints():
    rng = np.random.default_rng(17)
    sketch = rng.normal(size=(3, 6))
    prefix = np.array([0.25, -0.3])
    suffix = sketch[:, len(prefix):]
    damping, eta = 0.1, 0.27
    center_gram = sketch.T @ sketch + (damping + eta) * np.eye(sketch.shape[1])
    h = suffix.T @ (sketch[:, :len(prefix)] @ prefix)
    d = suffix.T @ suffix + (damping + eta) * np.eye(suffix.shape[1])
    inverse = np.linalg.inv(d @ d - eta ** 2 * np.eye(len(d)))
    center = -inverse @ d @ h
    ellipsoid_radius = eta * np.sqrt(prefix @ prefix + h @ inverse @ h)
    for sign in (-1, 1):
        end = center + sign * ellipsoid_radius * inverse[:, 0] / np.sqrt(inverse[0, 0])
        point = np.r_[prefix, end]
        target = np.r_[np.zeros_like(prefix), -(d @ end + h)]
        np.testing.assert_allclose(np.linalg.norm(target), eta * np.linalg.norm(point))
        direction = point / np.linalg.norm(point) - target / np.linalg.norm(target)
        reflection = np.eye(len(point)) - 2 * np.outer(direction, direction) / (direction @ direction)
        trial = center_gram + eta * reflection
        np.testing.assert_allclose((trial @ point)[len(prefix):], 0, atol=1e-11)


def check_exact_path():
    rng = np.random.default_rng(53)
    inputs = rng.normal(size=(31, 9))
    weights = rng.normal(size=(4, 9))
    step = np.full(4, 0.45)
    damping = 0.1
    sketch, delta = frequent_directions(inputs, 4)
    gram = sketch.T @ sketch
    ridge = damping + delta / 2
    rounded, predicted = dense_round(weights, step, gram, ridge)
    tested, recorded, _ = sketch_round(weights, step, sketch, damping, delta)
    np.testing.assert_allclose(predicted, recorded, atol=1e-11)
    np.testing.assert_array_equal(rounded, tested)

    hessian = gram + ridge * np.eye(gram.shape[1])
    for col in range(weights.shape[1]):
        prefix = rounded[:, :col] * step[:, None] - weights[:, :col]
        complement = np.linalg.solve(hessian[col:, col:], -hessian[col:, :col] @ prefix.T).T
        np.testing.assert_allclose(predicted[:, col], weights[:, col] + complement[:, 0], atol=1e-11)

    # Subtracting a rank-one inverse update from the identity loses
    # accuracy here, enough to misclassify the second rounding cell.
    narrow_sketch = np.array([[1e6, 1e6]])
    narrow_weights = np.array([[0.25, 0.250002]])
    narrow_codes, narrow_predictions, narrow_prefix = sketch_round(
        narrow_weights, np.ones(1), narrow_sketch, 1.0, 0.0
    )
    exact_second = 0.250002 + 0.25 * 1e12 / (1 + 1e12)
    np.testing.assert_allclose(narrow_predictions[0, 1], exact_second, atol=1e-14, rtol=1e-14)
    np.testing.assert_array_equal(narrow_codes, [[0, 1]])
    assert np.all(narrow_prefix)


def check_indistinguishable_grams():
    weights = np.array([[0.25, 1.25, 0.0, 0.0]])
    step = np.array([1.0, 1.5])[:, None]
    residuals = weights - step * np.clip(np.rint(weights / step), -1, 1)
    for sign, expected in ((1, (0.5, 0)), (-1, (0, 0.5))):
        inputs = np.array([[1, sign, 0, 0], [-1, -sign, 0, 0], [0, 0, 1, 1], [0, 0, -1, -1]])
        sketch, delta = frequent_directions(inputs, 2)
        np.testing.assert_allclose(delta, 4)
        np.testing.assert_allclose(sketch, 0, atol=1e-7)
        np.testing.assert_allclose(np.sum((inputs @ residuals.T) ** 2, axis=0), expected)


def check_close_bank_witness():
    inputs = np.array([[0.5, -0.5], [-0.5, 0.5], [1.0, 0.25]])
    residuals = np.array([[[1.0, 0.0], [1.0, 1e-9]]])
    sketch, delta = frequent_directions(inputs, 1)
    exact = bank_scores(residuals, inputs.T @ inputs)
    approximate = np.sum((residuals @ sketch.T) ** 2, axis=-1)
    chosen, certified = certificate_counts(residuals, approximate, delta)
    assert chosen[0] == 0 and exact.argmin(axis=1)[0] == 1
    assert not certified[0]


def compare(regime, seed):
    inputs, weights = activations_and_weights(regime, seed)
    step = np.max(abs(weights), axis=1) / LEVELS
    damping = 0.02 * np.sum(inputs ** 2) / WIDTH
    residuals = bank_residuals(weights, step)

    begin = perf_counter()
    gram = inputs.T @ inputs
    dense_build = perf_counter() - begin
    exact = bank_scores(residuals, gram)
    direct = inputs @ residuals.reshape(-1, WIDTH).T
    np.testing.assert_allclose(exact.ravel(), np.sum(direct ** 2, axis=0), atol=1e-11)
    exact_codes, _ = dense_round(weights, step, gram, damping)
    winners = exact.argmin(axis=1)
    output_rows = np.arange(len(weights))

    for rank in RANKS:
        begin = perf_counter()
        exact_stream = streaming_gram(inputs, rank)
        stream_build = perf_counter() - begin
        np.testing.assert_allclose(exact_stream, gram, atol=1e-11)
        begin = perf_counter()
        sketch, delta = frequent_directions(inputs, rank)
        sketch_build = perf_counter() - begin
        sketch_residual = gram - sketch.T @ sketch
        eigen = np.linalg.eigvalsh(sketch_residual)
        assert eigen[0] >= -GUARD and eigen[-1] <= delta + GUARD

        approximate = np.sum((residuals @ sketch.T) ** 2, axis=-1)
        chosen, certified = certificate_counts(residuals, approximate, delta)
        assert np.all(chosen[certified] == winners[certified])
        exact_cost = exact[output_rows, winners]
        regret = (exact[output_rows, chosen] - exact_cost) / exact_cost
        approximate_codes, _, prefix = sketch_round(weights, step, sketch, damping, delta)
        sharp_codes, _, sharp_prefix = sketch_round(weights, step, sketch, damping, delta, sharp=True)
        assert np.all(approximate_codes[prefix] == exact_codes[prefix])
        assert np.all(sharp_codes[sharp_prefix] == exact_codes[sharp_prefix])
        yield (
            rank, delta / (2 * damping), np.mean(chosen == winners), np.mean(certified),
            np.max(regret), np.mean(approximate_codes == exact_codes), np.mean(prefix),
            np.mean(sharp_codes == exact_codes), np.mean(sharp_prefix), dense_build, stream_build, sketch_build,
        )


def main():
    check_exact_path()
    check_interval_endpoints()
    check_indistinguishable_grams()
    check_close_bank_witness()
    print("regime,rank,median_delta_over_2lambda,bank_match,bank_certified,worst_rel_regret,"
          "code_match,certified_prefix,sharp_code_match,sharp_certified_prefix,"
          "median_gram_ms,median_streaming_gram_ms,median_fd_ms")
    for regime in REGIMES:
        trials = np.array([list(compare(regime, seed)) for seed in SEEDS])
        for column, rank in enumerate(RANKS):
            data = trials[:, column, :]
            print(
                f"{regime},{rank},{np.median(data[:, 1]):.6g},{np.mean(data[:, 2]):.6f},"
                f"{np.mean(data[:, 3]):.6f},{np.max(data[:, 4]):.6g},{np.mean(data[:, 5]):.6f},"
                f"{np.mean(data[:, 6]):.6f},{np.mean(data[:, 7]):.6f},{np.mean(data[:, 8]):.6f},"
                f"{1000 * np.median(data[:, 9]):.4f},{1000 * np.median(data[:, 10]):.4f},"
                f"{1000 * np.median(data[:, 11]):.4f}"
            )


if __name__ == "__main__":
    main()
