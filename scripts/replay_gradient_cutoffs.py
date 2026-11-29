#!/usr/bin/env python3
"""Compare exact and certified gradient cutoff decisions at frozen checkpoints."""

import argparse
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np


SEEDS = (19, 37, 83)
GUARD = 1e-12


def log_normalizers(logits):
    peak = np.max(logits, axis=1, keepdims=True)
    return (peak + np.log(np.sum(np.exp(logits - peak), axis=1, keepdims=True)))[:, 0]


def forward(inputs, labels, weights, biases):
    layer_inputs = [inputs]
    for weight, bias in zip(weights[:-1], biases[:-1]):
        layer_inputs.append(np.maximum(layer_inputs[-1] @ weight.T + bias, 0))
    logits = layer_inputs[-1] @ weights[-1].T + biases[-1]
    normalizer = log_normalizers(logits)
    cotangent = np.exp(logits - normalizer[:, None])
    cotangent[np.arange(len(labels)), labels] -= 1
    return layer_inputs, cotangent, normalizer


def fit(inputs, labels, seed):
    rng = np.random.default_rng(seed)
    widths = (inputs.shape[1], 48, 48, 32, 10)
    weights = [
        rng.normal(size=(outgoing, incoming)) * np.sqrt(2 / incoming)
        for incoming, outgoing in zip(widths, widths[1:])
    ]
    biases = [np.zeros(len(weight)) for weight in weights]
    for _ in range(160):
        history, cotangent, _ = forward(inputs, labels, weights, biases)
        cotangent /= len(inputs)
        for layer in range(len(weights) - 1, -1, -1):
            if layer:
                previous = (cotangent @ weights[layer]) * (history[layer] > 0)
            weights[layer] -= 0.2 * cotangent.T @ history[layer]
            biases[layer] -= 0.2 * cotangent.sum(axis=0)
            if layer:
                cotangent = previous
    return weights, biases


def exact_alignment(features, residual, direction):
    return np.sum(residual * (features @ direction.T), axis=1)


def measured(operation):
    result = operation()
    durations = []
    for _ in range(7):
        begin = perf_counter()
        operation()
        durations.append(perf_counter() - begin)
    return result, 1000 * median(durations)


def low_rank_alignment(features, residual, direction, factors, rank, cutoff):
    left, singular, right = factors
    feature_projection = features @ right[:rank].T
    residual_projection = residual @ left[:, :rank]
    center = np.sum(feature_projection * residual_projection * singular[:rank], axis=1)
    feature_tail = np.maximum(np.sum(features ** 2, axis=1) - np.sum(feature_projection ** 2, axis=1), 0)
    residual_tail = np.maximum(np.sum(residual ** 2, axis=1) - np.sum(residual_projection ** 2, axis=1), 0)
    radius = singular[rank] * np.sqrt(feature_tail * residual_tail)
    undecided = abs(center - cutoff) <= radius + GUARD
    decisions = center > cutoff
    decisions[undecided] = exact_alignment(features[undecided], residual[undecided], direction) > cutoff
    return decisions, undecided, center, radius


def softmax_alignment(features, labels, normalizer, weight, bias, reference, columns, cutoff):
    reference_feature, reference_residual = reference
    similarity = 1 + features @ reference_feature
    known = np.exp(features @ weight[columns].T + bias[columns] - normalizer[:, None])
    partial = known @ reference_residual[columns] - reference_residual[labels]
    hidden_mass = np.maximum(1 - known.sum(axis=1), 0)
    other = np.setdiff1d(np.arange(len(weight)), columns)
    a, b = np.min(reference_residual[other]), np.max(reference_residual[other])
    ends = (similarity * (partial + hidden_mass * a), similarity * (partial + hidden_mass * b))
    lower, upper = np.minimum(*ends), np.maximum(*ends)
    undecided = (lower <= cutoff + GUARD) & (upper >= cutoff - GUARD)
    decisions = lower > cutoff
    hidden = np.exp(features[undecided] @ weight[other].T + bias[other] - normalizer[undecided, None])
    score = similarity[undecided] * (partial[undecided] + hidden @ reference_residual[other])
    decisions[undecided] = score > cutoff
    return decisions, undecided, lower, upper


def exact_softmax_alignment(features, labels, normalizer, weight, bias, reference):
    reference_feature, reference_residual = reference
    probability = np.exp(features @ weight.T + bias - normalizer[:, None])
    return (1 + features @ reference_feature) * (
        probability @ reference_residual - reference_residual[labels]
    )


def cold_softmax_alignment(features, labels, weight, bias, reference, columns, cutoff):
    reference_feature, reference_residual = reference
    similarity = 1 + features @ reference_feature
    target = reference_residual[labels]
    other = np.setdiff1d(np.arange(len(weight)), columns)
    observed = features @ weight[columns].T + bias[columns]
    coefficient = similarity[:, None] * (reference_residual[columns] - target[:, None]) - cutoff
    partial = np.sum(np.exp(observed - observed.max(axis=1, keepdims=True)) * coefficient, axis=1)
    a, b = np.min(reference_residual[other]), np.max(reference_residual[other])
    ends = (similarity * (a - target) - cutoff, similarity * (b - target) - cutoff)
    lower, upper = np.minimum(*ends), np.maximum(*ends)
    yes = (partial > GUARD) & (lower >= 0)
    no = (partial < -GUARD) & (upper <= 0)
    undecided = ~(yes | no)
    hidden = features[undecided] @ weight[other].T + bias[other]
    all_logits = np.c_[observed[undecided], hidden]
    remaining_coefficient = similarity[undecided, None] * (
        reference_residual[other] - target[undecided, None]
    ) - cutoff
    all_coefficients = np.c_[coefficient[undecided], remaining_coefficient]
    yes[undecided] = np.sum(
        np.exp(all_logits - all_logits.max(axis=1, keepdims=True)) * all_coefficients, axis=1
    ) > 0
    return yes, undecided


def exact_cold_alignment(features, labels, weight, bias, reference, cutoff):
    reference_feature, reference_residual = reference
    logits = features @ weight.T + bias
    coefficient = (1 + features @ reference_feature)[:, None] * (
        reference_residual - reference_residual[labels, None]
    ) - cutoff
    return np.sum(np.exp(logits - logits.max(axis=1, keepdims=True)) * coefficient, axis=1) > 0


def exact_norms(history, cotangent, weights):
    squared = np.zeros(len(cotangent))
    for layer in range(len(weights) - 1, -1, -1):
        squared += (1 + np.sum(history[layer] ** 2, axis=1)) * np.sum(cotangent ** 2, axis=1)
        if layer:
            cotangent = (cotangent @ weights[layer]) * (history[layer] > 0)
    return squared


def norm_bound_factors(history, norms):
    factors = []
    previous = np.zeros(len(history[0]))
    for layer, inputs in enumerate(history):
        previous = 1 + np.sum(inputs ** 2, axis=1) + norms[layer] ** 2 * previous
        factors.append(previous)
    return factors


def screened_norms(history, cotangent, weights, norms, cutoff):
    factors = norm_bound_factors(history, norms)
    saved = np.zeros(len(cotangent))
    active = np.arange(len(cotangent))
    decisions = np.zeros(len(cotangent), dtype=bool)
    work = 0
    for layer in range(len(weights) - 1, -1, -1):
        back_sq = np.sum(cotangent ** 2, axis=1)
        upper = saved[active] + factors[layer][active] * back_sq
        saved[active] += (1 + np.sum(history[layer][active] ** 2, axis=1)) * back_sq
        if not layer:
            decisions[active] = saved[active] > cutoff
            break
        yes = saved[active] > cutoff + GUARD
        no = upper <= cutoff - GUARD
        decisions[active[yes]] = True
        keep = ~(yes | no)
        active = active[keep]
        if not len(active):
            break
        work += len(active) * weights[layer].size
        cotangent = (cotangent[keep] @ weights[layer]) * (history[layer][active] > 0)
    full_work = len(decisions) * sum(weights[layer].size for layer in range(1, len(weights)))
    return decisions, work / full_work


def compare_low_rank(features, residual, direction, ranks, name):
    factors, build = measured(lambda: np.linalg.svd(direction, full_matrices=False))
    exact, baseline = measured(lambda: exact_alignment(features, residual, direction))
    for rank in ranks:
        (decisions, undecided, center, radius), elapsed = measured(
            lambda: low_rank_alignment(features, residual, direction, factors, rank, 0)
        )
        np.testing.assert_array_equal(decisions, exact > 0)
        assert np.all(abs(exact - center) <= radius + GUARD)
        dense_width = direction.size
        sketch_width = rank * sum(direction.shape)
        fraction = sketch_width / dense_width + np.mean(undecided)
        print(f"low_rank,{name},{rank},{np.mean(undecided):.6f},{fraction:.6f},"
              f"{elapsed:.4f},{baseline:.4f},{build:.4f}")


def run_synthetic():
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        features = rng.normal(size=(2048, 128))
        head = rng.normal(size=(32, 128)) / np.sqrt(features.shape[1])
        labels = rng.integers(len(head), size=len(features))
        _, residual, _ = forward(features, labels, [head], [np.zeros(len(head))])
        left, _ = np.linalg.qr(rng.normal(size=(len(head), len(head))))
        right, _ = np.linalg.qr(rng.normal(size=(features.shape[1], len(head))))
        for name, scale in (("thin", np.r_[np.ones(4), np.full(28, 0.02)]), ("flat", np.ones(32))):
            direction = (left * scale) @ right.T
            compare_low_rank(features, residual, direction, (2, 4, 8), f"{name}_{seed}")


def run_digits(path):
    data = np.loadtxt(path, delimiter=",")
    for seed in SEEDS:
        order = np.random.default_rng(seed).permutation(len(data))
        train, validation, pool = np.split(order, (900, 1200))
        features = data[:, :-1] / 16
        features -= features[train].mean(axis=0)
        labels = data[:, -1].astype(int)
        weights, biases = fit(features[train], labels[train], seed)
        val_history, val_residual, _ = forward(features[validation], labels[validation], weights, biases)
        history, residual, normalizer = forward(features[pool], labels[pool], weights, biases)
        head = history[-1]
        val_head = val_history[-1]
        augmented = np.c_[head, np.ones(len(head))]
        val_augmented = np.c_[val_head, np.ones(len(val_head))]
        direction = val_residual.T @ val_augmented / len(validation)
        compare_low_rank(augmented, residual, direction, (1, 2, 4), f"digits_{seed}")

        reference = (val_head[0], val_residual[0])
        order = np.argsort(-abs(reference[1]), kind="stable")
        truth = (1 + head @ reference[0]) * (residual @ reference[1])
        full_scores, baseline = measured(
            lambda: exact_softmax_alignment(head, labels[pool], normalizer, weights[-1], biases[-1], reference)
        )
        np.testing.assert_allclose(full_scores, truth, atol=GUARD)
        cold_truth, cold_baseline = measured(
            lambda: exact_cold_alignment(head, labels[pool], weights[-1], biases[-1], reference, 0)
        )
        np.testing.assert_array_equal(cold_truth, truth > 0)
        for count in (1, 2, 4):
            (decisions, undecided, low, high), elapsed = measured(
                lambda: softmax_alignment(
                    head, labels[pool], normalizer, weights[-1], biases[-1], reference, order[:count], 0
                )
            )
            np.testing.assert_array_equal(decisions, truth > 0)
            assert np.all((low - GUARD <= truth) & (truth <= high + GUARD))
            read_fraction = (count + np.mean(undecided) * (len(weights[-1]) - count)) / len(weights[-1])
            print(f"softmax,digits_{seed},{count},{np.mean(undecided):.6f},{read_fraction:.6f},"
                  f"{elapsed:.4f},{baseline:.4f},0")
            (decisions, undecided), elapsed = measured(
                lambda: cold_softmax_alignment(
                    head, labels[pool], weights[-1], biases[-1], reference, order[:count], 0
                )
            )
            np.testing.assert_array_equal(decisions, cold_truth)
            read_fraction = (count + np.mean(undecided) * (len(weights[-1]) - count)) / len(weights[-1])
            print(f"cold_softmax,digits_{seed},{count},{np.mean(undecided):.6f},{read_fraction:.6f},"
                  f"{elapsed:.4f},{cold_baseline:.4f},0")

        norms, build = measured(lambda: [np.linalg.norm(weight, 2) for weight in weights])
        true_norm, baseline = measured(lambda: exact_norms(history, residual, weights))
        validation_norm = exact_norms(val_history, val_residual, weights)
        for quantile in (0.1, 0.5, 0.9):
            cutoff = np.quantile(validation_norm, quantile)
            (decisions, work), elapsed = measured(
                lambda: screened_norms(history, residual, weights, norms, cutoff)
            )
            np.testing.assert_array_equal(decisions, true_norm > cutoff)
            print(f"grad_norm,digits_{seed},{quantile},{np.mean(decisions):.6f},{work:.6f},"
                  f"{elapsed:.4f},{baseline:.4f},{build:.4f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, help="optional scikit-learn digits.csv.gz")
    args = parser.parse_args()
    print("method,fixture,rank_or_k_or_quantile,fallback_or_accepted,estimated_work_fraction,"
          "query_ms,exact_query_ms,summary_build_ms")
    run_synthetic()
    if args.digits:
        run_digits(args.digits)


if __name__ == "__main__":
    main()
