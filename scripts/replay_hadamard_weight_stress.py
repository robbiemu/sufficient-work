#!/usr/bin/env python3
"""Measure whether frozen A4 clip ratios transfer to folded RTN INT4 weights."""

import argparse
import json
from pathlib import Path

import numpy as np

from replay_hadamard_practical import DOMAINS, prepared_groups, quantized_groups, squared_norm


def stress(rows, weights, bias, signs, alphas, domains):
    full, cast, peak = prepared_groups(rows, signs)
    rotated, cast_weight, weight_peak = prepared_groups(weights, signs)
    rounded_weight, _ = quantized_groups(cast_weight, weight_peak, 1.0)
    error_weight = (rounded_weight - rotated).reshape(weights.shape)
    weight_term = full.reshape(rows.shape) @ error_weight.T
    rounded_weight = rounded_weight.reshape(weights.shape)
    energy = squared_norm(rows @ weights.T + bias)
    weight_squared = squared_norm(weight_term)
    results = {}
    for name, alpha in alphas.items():
        rounded, _ = quantized_groups(cast, peak, alpha)
        activation_term = (rounded - full).reshape(rows.shape) @ rounded_weight.T
        activation_squared = squared_norm(activation_term)
        total_squared = squared_norm(weight_term + activation_term)
        results[name] = {}
        for domain in DOMAINS:
            use = domains == domain
            denominator = energy[use].sum()
            n_weight = weight_squared[use].sum() / denominator
            n_activation = activation_squared[use].sum() / denominator
            n_total = total_squared[use].sum() / denominator
            results[name][domain] = {
                "layer_nmse": float(n_total), "weight_component": float(n_weight),
                "activation_component": float(n_activation), "cross_component": float(n_total - n_weight - n_activation),
                "token_p99": float(np.quantile(total_squared[use] / energy[use], 0.99)),
            }
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("policy", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    policy = json.loads(args.policy.read_text())
    results = {}
    with np.load(args.fixture, allow_pickle=False) as fixture:
        test = fixture["splits"] == "test"
        for index, label in enumerate(fixture["projection_names"]):
            name = str(label)
            spec = policy["projections"][name]
            arms = {key: spec["policies"][method] for key, method in
                    (("absmax", "reference_absmax"), ("reference", "reference"), ("deployed", spec["deployed"]))}
            signs = arms["reference"]["signs"]
            if any(arm["signs"] != signs for arm in arms.values()):
                raise ValueError(f"{name} stress comparison needs one fixed folded weight")
            x = fixture[f"p{index}_x"][test]
            w = fixture[f"p{index}_w"].astype(np.float64)
            bias = fixture[f"p{index}_b"] if f"p{index}_b" in fixture else 0
            results[name] = stress(x, w, bias, np.asarray(signs, dtype=np.int64),
                                   {k: v["alpha"] for k, v in arms.items()}, fixture["domains"][test])
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
