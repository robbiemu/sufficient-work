#!/usr/bin/env python3
"""Audit deterministic head/full top-k conditions at trained digits checkpoints."""

import argparse
import json
from pathlib import Path

import torch
from torch.nn.functional import linear

from replay_tc_t3 import digit_fixtures


def logits_and_inputs(model, x):
    weights, biases = model
    layer_inputs = []
    for j, (weight, bias) in enumerate(zip(weights, biases, strict=True)):
        layer_inputs.append(x)
        x = linear(x, weight, bias)
        if j + 1 < len(weights):
            x = x.relu()
    return x, layer_inputs


def losses(model, x, y):
    output, _ = logits_and_inputs(model, x)
    return output.logsumexp(-1) - output.gather(-1, y[..., None]).squeeze(-1)


def gradients(model, x, y):
    derivative = torch.func.vmap(torch.func.grad(losses), in_dims=(None, 0, 0))
    heads, bodies = [], []
    for features, labels in zip(x.split(32), y.split(32), strict=True):
        weights, biases = derivative(model, features, labels)
        flatten = lambda blocks: torch.cat([block.flatten(1) for block in blocks], dim=1)
        heads.append(flatten((weights[-1], biases[-1])))
        bodies.append(flatten((*weights[:-1], *biases[:-1])))
    return torch.cat(heads), torch.cat(bodies)


def forward_norm_bound(model, x, y):
    weights, _ = model
    output, layer_inputs = logits_and_inputs(model, x)
    residual = output.softmax(1) - torch.nn.functional.one_hot(y, output.shape[1])
    squared = output.new_zeros(len(x))
    cotangent_squared = residual.square().sum(dim=1)
    # Frobenius norms dominate operator norms. A ReLU gate does not amplify a norm.
    for j in range(len(weights) - 1, 0, -1):
        cotangent_squared *= weights[j].square().sum()
        squared += (1 + layer_inputs[j - 1].square().sum(dim=1)) * cotangent_squared
    return squared.sqrt()


def mean_model_direction(model, x, y):
    return torch.func.grad(lambda params: losses(params, x, y).mean())(model)


def top_index(score, k):
    return torch.argsort(score, descending=True, stable=True)[:k]


def finite_threshold(gaps, radius):
    ratios = torch.where(radius > 0, gaps / radius, torch.inf)
    value = float(ratios.min())
    return value if value != torch.inf else None


def reflect_validation(body, validation, i, j):
    mean = validation.mean(0)
    difference = body[i] - body[j]
    if float(difference.norm()) == 0 or float(mean.norm()) == 0:
        return mean, 0.0
    target = -mean.norm() * (difference / difference.norm())
    axis = mean - target
    if float(axis.norm()) > 0:
        axis /= axis.norm()
        rotated = validation - 2 * (validation @ axis)[:, None] * axis
    else:
        rotated = validation
    gram_error = float((rotated @ rotated.T - validation @ validation.T).abs().max())
    return rotated.mean(0), gram_error


def pivot_projections(body, max_pivots):
    """Build a nested basis using only entries of the candidate Gram."""
    gram = body @ body.T
    norm_square = gram.diagonal().clone()
    projections = gram.new_empty((len(gram), max_pivots))
    pivots = []
    for col in range(max_pivots):
        pivot = int(norm_square.argmax())
        if float(norm_square[pivot]) <= float(gram.diagonal().max()) * 1e-12:
            break
        known = projections[:, :col]
        direction = (gram[:, pivot] - known @ known[pivot]) / norm_square[pivot].sqrt()
        norm_square -= direction.square()
        norm_square[pivot] = 0
        projections[:, col] = direction
        pivots.append(pivot)
    return gram, pivots, projections[:, :len(pivots)]


def subspace_measurements(pivots, projection, body_scores):
    if not pivots:
        return body_scores.new_empty(0)
    # Pivot scores measure the missing cross-cohort products. Cholesky coordinates
    # express those measurements in the orthonormal basis built from the Gram.
    basis = projection[pivots]
    return torch.linalg.solve_triangular(basis, body_scores[pivots, None], upper=False).ravel()


def diagnostic(head, body, validation_head, validation_body, bound, geometry, ks, rates, probe_counts):
    a = head @ validation_head.mean(0)
    mean_body = validation_body.mean(0)
    gram, pivots, projections = geometry
    norm = gram.diagonal().clamp_min(0).sqrt()
    beta = mean_body.norm()
    hidden = body @ mean_body
    coefficients = subspace_measurements(pivots, projections, hidden)
    if not bool((norm <= bound + 1e-11 * bound.clamp_min(1)).all()):
        raise AssertionError("Forward-only body norm bound excluded autograd")
    cases = []
    for k in ks:
        inside = top_index(a, k)
        outmask = torch.ones(len(a), device=a.device, dtype=torch.bool)
        outmask[inside] = False
        outside = torch.where(outmask)[0]
        gaps = a[inside, None] - a[outside][None, :]
        cross = gram[inside[:, None], outside[None, :]]
        pair_square = (norm[inside, None].square() + norm[outside][None, :].square()
                       - 2 * cross).clamp_min(0)
        pair_norm = pair_square.sqrt()
        radius = beta * pair_norm
        norm_radius = beta * (norm[inside, None] + norm[outside][None, :])
        forward_radius = beta * (bound[inside, None] + bound[outside][None, :])
        pair_excess = float(((hidden[inside, None] - hidden[outside][None, :]).abs() - radius).amax())
        if pair_excess > 1e-10:
            raise AssertionError("Cross-set score exceeded the pair bound")
        pos = int((gaps - radius).argmin())
        i, j = int(inside[pos // len(outside)]), int(outside[pos % len(outside)])
        reflected, gram_error = reflect_validation(body, validation_body, i, j)
        reflected_slack = float(a[i] - a[j] + (body[i] - body[j]) @ reflected)
        predicted_slack = float((gaps - radius).min())
        if abs(reflected_slack - predicted_slack) > 1e-10 or gram_error > 1e-10:
            raise AssertionError("Adversarial reflection failed to attain a pair endpoint")
        probes = []
        for count in probe_counts:
            used = min(count, len(pivots))
            left, right = projections[inside, :used], projections[outside, :used]
            known = coefficients[:used]
            projection_gap = (left @ known)[:, None] - (right @ known)[None, :]
            known_square = (left.square().sum(1)[:, None] + right.square().sum(1)[None, :]
                            - 2 * (left @ right.T))
            residual_pair = (pair_square - known_square).clamp_min(0).sqrt()
            residual_mean = (beta.square() - known.square().sum()).clamp_min(0).sqrt()
            residual_radius = residual_pair * residual_mean
            truth = hidden[inside, None] - hidden[outside][None, :]
            excess = float(((truth - projection_gap).abs() - residual_radius).max())
            if excess > 1e-9:
                raise AssertionError("Cross-set score fell outside the projected bound")
            probes.append({
                "measured_pivots": used,
                "per_rate": [
                    {
                        "relative_body_rate": rate,
                        "same_certified": bool((gaps + rate * (projection_gap - residual_radius)
                                                > 1e-11).all()),
                        "different_certified": bool((gaps + rate * (projection_gap + residual_radius)
                                                     < -1e-11).any()),
                    }
                    for rate in rates
                ],
            })
        cases.append({
            "k": k, "head_cutoff_gap": float(gaps.min()),
            "body_gradient_rate_limit": {
                "pair_gram": finite_threshold(gaps, radius),
                "exact_row_norm": finite_threshold(gaps, norm_radius),
                "forward_row_norm": finite_threshold(gaps, forward_radius),
            },
            "worst_pair": [i, j], "reflected_margin": reflected_slack,
            "predicted_margin": predicted_slack, "reflection_gram_error": gram_error,
            "cross_cohort_probes": probes,
            "rates": [
                {
                    "relative_body_rate": rate,
                    "head_full_overlap": int(torch.isin(inside, top_index(a + rate * hidden, k)).sum()),
                    "certified_pair_gram": bool((gaps > rate * radius + 1e-11).all()),
                    "certified_exact_row_norm": bool((gaps > rate * norm_radius + 1e-11).all()),
                    "certified_forward_row_norm": bool((gaps > rate * forward_radius + 1e-11).all()),
                }
                for rate in rates
            ],
        })
    return {
        "validation_rows": len(validation_head), "mean_body_gradient_norm": float(beta),
        "observed_max_body_score": float(hidden.abs().max()),
        "median_forward_to_true_body_norm": float((bound / norm.clamp_min(1e-20)).median()),
        "cases": cases,
    }


def evaluate(fixture, args):
    model = tuple(tuple(p.to(args.device, dtype=torch.float64) for p in group)
                  for group in (fixture.weights, fixture.biases))
    x, y = fixture.pool[0].to(args.device).double(), fixture.pool[1].to(args.device)
    v, vy = fixture.validation[0].to(args.device).double(), fixture.validation[1].to(args.device)
    head, body = gradients(model, x, y)
    validation_head, validation_body = gradients(model, v, vy)
    bound = forward_norm_bound(model, x, y)
    geometry = pivot_projections(body, max(args.probes, default=0))
    groups = dict(all=torch.arange(len(v), device=v.device), first16=torch.arange(16, device=v.device))
    for label in (0, 7):
        groups[f"label{label}"] = torch.where(vy == label)[0]
    results = {}
    for name, select in groups.items():
        direction = mean_model_direction(model, v[select], vy[select])
        _, tangent = torch.func.jvp(lambda params: losses(params, x, y), (model,), (direction,))
        gv_head, gv_body = validation_head[select], validation_body[select]
        body_dot = body @ gv_body.mean(0)
        explicit = head @ gv_head.mean(0) + body_dot
        error = float((tangent - explicit).abs().max())
        if error > 1e-10:
            raise AssertionError("JVP failed the independent explicit-gradient check")
        result = diagnostic(head, body, gv_head, gv_body, bound, geometry, args.ks, args.rates, args.probes)
        for case in result["cases"]:
            for row in case["rates"]:
                if row["certified_pair_gram"] and row["head_full_overlap"] != case["k"]:
                    raise AssertionError("A certified top-k differed from explicit gradients")
            for probe in case["cross_cohort_probes"]:
                for status, row in zip(probe["per_rate"], case["rates"], strict=True):
                    agrees = row["head_full_overlap"] == case["k"]
                    if (status["same_certified"] and not agrees or
                            status["different_certified"] and agrees):
                        raise AssertionError("A cross-cohort certificate contradicted explicit gradients")
        result["max_jvp_error"] = error
        results[name] = result
    print(json.dumps({
        "fixture": fixture.name, "device": args.device, "torch": torch.__version__,
        "input_metadata": fixture.details, "candidate_rows": len(x), "dtype": "float64",
        "head_params": head.shape[1], "body_params": body.shape[1],
        "validation_accuracy": float((logits_and_inputs(model, v)[0].argmax(1) == vy).double().mean()),
        "groups": results,
    }, allow_nan=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=Path, required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument("--ks", type=int, nargs="+", default=[1, 5, 16, 64])
    parser.add_argument("--rates", type=float, nargs="+", default=[1, .01, .001])
    parser.add_argument("--probes", type=int, nargs="*", default=[1, 4, 16, 64, 128])
    parser.add_argument("--quick", action="store_true")
    args = parser.parse_args()
    if min(args.ks) < 1 or max(args.ks) >= 597 or min(args.rates) < 0:
        parser.error("Expected 1 <= k < 597 and nonnegative relative body rates")
    if any(count < 1 or count > 597 for count in args.probes):
        parser.error("Expected 1 <= probe count <= 597")
    torch.set_num_threads(1)
    torch.set_float32_matmul_precision("highest")
    for fixture in digit_fixtures(args.digits, args.quick):
        evaluate(fixture, args)
