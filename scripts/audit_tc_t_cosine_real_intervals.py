#!/usr/bin/env python3
"""Enclose true real gradient-cosine ranks for one frozen binary checkpoint."""

import argparse
from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_HALF_EVEN
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
import torch

import replay_tc_t_cosine_staged as replay
import replay_tc_t3 as t3


PINNED_CHECKPOINT = "4c7c358c459af11532c3da4095838f9b9e7e8504a22e26266960e6f70b073c14"
UNIT_ROUNDOFF = 2.0 ** -53
TINY = np.finfo(np.float64).tiny
ASSUMPTIONS = (
    "Stored binary32 parameters/features and integer labels are exact inputs to the real network.",
    "NumPy elementwise add, subtract, multiply, divide, and square root round to nearest-even "
    "binary64. nextafter gives adjacent binary64 values.",
    "Dense contraction and reduction kernels evaluate the standard products and sums in binary64, "
    "with any association or FMA and at most 2n+2 roundings per length-n entry. There is no "
    "lower-precision contraction, input flushing, overflow, or nonfinite intermediate.",
    "The additive normal-tiny allowance per primitive rounding covers subnormal-result effects "
    "as well as the usual relative error. Bounds are widened outwards at each scalar arithmetic step.",
    "Decimal.exp is correctly rounded to nearest-even in its 80-digit context. Its adjacent "
    "decimals bound each exponential, and a Decimal comparison directs conversion to binary64.",
    "The network uses the ReLU derivative zero at an exact kink. Any uncertain interval gate is "
    "allowed to vary over the entire interval [0,1].",
)


def up(x):
    return np.nextafter(x, np.inf)


def down(x):
    return np.nextafter(x, -np.inf)


@dataclass(frozen=True)
class Box:
    lo: np.ndarray
    hi: np.ndarray

    @classmethod
    def point(cls, x):
        exact = np.asarray(x, dtype=np.float64)
        return cls(exact, exact)

    def transpose(self):
        return Box(self.lo.T, self.hi.T)

    def center_radius(self):
        if self.lo is self.hi:
            return self.lo, None
        exact = self.lo == self.hi
        center = np.where(exact, self.lo, 0.5 * self.lo + 0.5 * self.hi)
        radius = up(np.maximum(center - self.lo, self.hi - center))
        return center, np.where(exact, 0.0, radius)


def add(a, b):
    return Box(down(a.lo + b.lo), up(a.hi + b.hi))


def product(a, b):
    corners = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
    return Box(down(np.minimum.reduce(corners)), up(np.maximum.reduce(corners)))


def square(a):
    near = np.maximum(np.maximum(a.lo, -a.hi), 0.0)
    far = np.maximum(np.abs(a.lo), np.abs(a.hi))
    return Box(np.maximum(down(near * near), 0.0), up(far * far))


def sqrt(a):
    if np.any(a.hi < 0):
        raise ArithmeticError("negative upper endpoint for a known squared norm")
    return Box(np.maximum(down(np.sqrt(np.maximum(a.lo, 0.0))), 0.0),
               up(np.sqrt(np.maximum(a.hi, 0.0))))


def divide(a, positive):
    if np.any(positive.lo <= 0):
        raise ArithmeticError("a denominator has no positive interval lower bound")
    reciprocal = Box(down(1.0 / positive.hi), up(1.0 / positive.lo))
    return product(a, reciprocal)


def divide_exact_positive(a, scalar):
    return Box(down(a.lo / scalar), up(a.hi / scalar))


def round_bound(n):
    rounded_ops = 2 * n + 2
    relative_total = up(rounded_ops * UNIT_ROUNDOFF)
    if relative_total >= 0.5:
        raise ArithmeticError("contraction too long for the prescribed rounding envelope")
    gamma = up(relative_total / down(1.0 - relative_total))
    absolute = up(2 * rounded_ops * TINY)
    return gamma, absolute


def magnitude_upper(nonnegative_reduction, n):
    gamma, absolute = round_bound(n)
    if not np.isfinite(nonnegative_reduction).all() or np.any(nonnegative_reduction < 0):
        raise ArithmeticError("a nonnegative reduction produced an invalid result")
    return up(up(nonnegative_reduction + absolute) / down(1.0 - gamma))


def positive_matmul(a, b):
    return magnitude_upper(a @ b, a.shape[-1])


def matmul(a, b):
    center_a, radius_a = a.center_radius()
    center_b, radius_b = b.center_radius()
    n = center_a.shape[-1]
    gamma, absolute = round_bound(n)
    approximate = center_a @ center_b
    if not np.isfinite(approximate).all():
        raise ArithmeticError("nonfinite center contraction")
    abs_a, abs_b = np.abs(center_a), np.abs(center_b)
    error = up(up(gamma * positive_matmul(abs_a, abs_b)) + absolute)
    if radius_a is not None:
        error = up(error + positive_matmul(radius_a, abs_b))
    if radius_b is not None:
        a_upper = abs_a if radius_a is None else up(abs_a + radius_a)
        error = up(error + positive_matmul(a_upper, radius_b))
    return Box(down(approximate - error), up(approximate + error))


def sum_point(a, axis):
    n = a.size if axis is None else a.shape[axis]
    gamma, absolute = round_bound(n)
    signed = np.sum(a, axis=axis, dtype=np.float64)
    magnitude = magnitude_upper(np.sum(np.abs(a), axis=axis, dtype=np.float64), n)
    error = up(up(gamma * magnitude) + absolute)
    return Box(down(signed - error), up(signed + error))


def total(a, axis=None):
    return Box(sum_point(a.lo, axis).lo, sum_point(a.hi, axis).hi)


DECIMAL_CONTEXT = Context(prec=80, rounding=ROUND_HALF_EVEN)


def as_binary_bound(value, *, lower):
    result = float(value)
    if not math.isfinite(result):
        raise ArithmeticError("the decimal exponential is outside finite binary64")
    while (Decimal.from_float(result) > value if lower else Decimal.from_float(result) < value):
        result = math.nextafter(result, -math.inf if lower else math.inf)
    return result


def exp_bound(value, *, lower):
    arg = Decimal.from_float(float(value))
    rounded = DECIMAL_CONTEXT.exp(arg)
    neighbor = (DECIMAL_CONTEXT.next_minus(rounded) if lower
                else DECIMAL_CONTEXT.next_plus(rounded))
    return as_binary_bound(neighbor, lower=lower)


def bounded_exp(x):
    lo = np.fromiter((exp_bound(value, lower=True) for value in x.lo.flat),
                     dtype=np.float64, count=x.lo.size).reshape(x.lo.shape)
    hi = np.fromiter((exp_bound(value, lower=False) for value in x.hi.flat),
                     dtype=np.float64, count=x.hi.size).reshape(x.hi.shape)
    return Box(lo, hi)


def cross_entropy_residual(logits, labels):
    # A fixed exact real shift per row leaves every softmax unchanged.
    shift = logits.hi.max(axis=1, keepdims=True)
    variations = Box(down(logits.lo - shift), up(logits.hi - shift))
    exponents = bounded_exp(variations)
    lo, hi = np.empty_like(exponents.lo), np.empty_like(exponents.hi)
    rows = np.arange(len(labels))
    for cls in range(exponents.lo.shape[1]):
        other = np.arange(exponents.lo.shape[1]) != cls
        others = total(Box(exponents.lo[:, other], exponents.hi[:, other]), axis=1)
        others_low = np.maximum(others.lo, 0.0)
        e_lo, e_hi = exponents.lo[:, cls], exponents.hi[:, cls]
        # p_c is increasing in its own exponential and decreasing in the other mass.
        lo[:, cls] = np.maximum(down(e_lo / up(e_lo + others.hi)), 0.0)
        hi[:, cls] = np.minimum(up(e_hi / down(e_hi + others_low)), 1.0)
        target = rows[labels == cls]
        # p_y - 1 = -others/(others + e_y), evaluated monotonically.
        lo[target, cls] = -up(others.hi[target] / down(others.hi[target] + e_lo[target]))
        hi[target, cls] = -down(others_low[target] / up(others_low[target] + e_hi[target]))
    return Box(lo, hi)


def relu_state(z):
    on = z.lo > 0
    off = z.hi <= 0
    uncertain = ~(on | off)
    margins = np.where(on, z.lo, np.where(off, -z.hi, 0.0))
    report = dict(uncertain_gate_bits=int(uncertain.sum()),
                  uncertain_gate_rows=int(uncertain.any(axis=1).sum()),
                  minimum_certified_distance_to_zero=float(margins.min()),
                  max_preactivation_interval_width=float(up(z.hi - z.lo).max()))
    return Box(np.maximum(z.lo, 0.0), np.maximum(z.hi, 0.0)), (on, off), report


def gated(delta, flags):
    on, off = flags
    return Box(np.where(on, delta.lo, np.where(off, 0.0, np.minimum(delta.lo, 0.0))),
               np.where(on, delta.hi, np.where(off, 0.0, np.maximum(delta.hi, 0.0))))


def forward(model, dataset):
    weights, biases = model
    features, labels = dataset
    activation = Box.point(features)
    activations, gates, trace = [], [], []
    for layer, (weight, bias) in enumerate(zip(weights, biases, strict=True)):
        activations.append(activation)
        logits = add(matmul(activation, weight.transpose()), bias)
        if layer + 1 < len(weights):
            activation, flags, diagnostics = relu_state(logits)
            gates.append(flags)
            trace.append(diagnostics)
    return activations, gates, cross_entropy_residual(logits, labels), trace


def mean_gradient(weights, activations, gates, residual):
    rows = len(residual.lo)
    dweights, dbiases = [], []
    for layer in reversed(range(len(weights))):
        dweights.append(divide_exact_positive(matmul(residual.transpose(), activations[layer]), rows))
        dbiases.append(divide_exact_positive(total(residual, axis=0), rows))
        if layer:
            residual = gated(matmul(residual, weights[layer]), gates[layer - 1])
    dweights.reverse()
    dbiases.reverse()
    return dweights, dbiases


def direction_norm(direction):
    squared = Box.point(0)
    for block in (*direction[0], *direction[1]):
        squared = add(squared, total(square(block)))
    return sqrt(squared)


def candidate_scores(weights, activations, gates, residual, direction):
    dweights, dbiases = direction
    dots = Box.point(np.zeros(len(residual.lo), dtype=np.float64))
    squared = Box.point(np.zeros(len(residual.lo), dtype=np.float64))
    for layer in reversed(range(len(weights))):
        local = add(matmul(activations[layer], dweights[layer].transpose()), dbiases[layer])
        dots = add(dots, total(product(residual, local), axis=1))
        coefficient = add(Box.point(1), total(square(activations[layer]), axis=1))
        squared = add(squared, product(coefficient, total(square(residual), axis=1)))
        if layer:
            residual = gated(matmul(residual, weights[layer]), gates[layer - 1])
    norm = sqrt(squared)
    return divide(dots, norm), norm


def check_primitives():
    # Each product's endpoints and the exact independent dot extrema are rational.
    a = Box(np.array([[-0.75, 0.25, -2], [0, -1.25, 2.75]]),
            np.array([[-0.25, 0.75, 0.5], [1.25, -0.5, 3.125]]))
    b = Box(np.array([[0, -0.25], [-0.5, -2], [0.75, -0.25]]),
            np.array([[0.25, 0.75], [0.5, 0.125], [1.25, 0.125]]))
    c = matmul(a, b)
    for row in range(2):
        for col in range(2):
            products = [[Fraction(float(x)) * Fraction(float(y))
                         for x in (a.lo[row, k], a.hi[row, k])
                         for y in (b.lo[k, col], b.hi[k, col])] for k in range(3)]
            lower = sum(min(term) for term in products)
            upper = sum(max(term) for term in products)
            if not Fraction(float(c.lo[row, col])) <= lower <= upper <= Fraction(float(c.hi[row, col])):
                raise ArithmeticError("rational check of the matrix interval failed")
    zeros = Box.point(np.zeros((2, 2), dtype=np.float64))
    expected = np.array([[-0.5, 0.5], [0.5, -0.5]])
    residual = cross_entropy_residual(zeros, np.array([0, 1]))
    if not bool(((residual.lo <= expected) & (residual.hi >= expected)).all()):
        raise ArithmeticError("exact binary zero-logit softmax residual was excluded")


def sha_data(data):
    checksum = sha256()
    for tensor in data:
        checksum.update(tensor.contiguous().numpy().tobytes())
    return checksum.hexdigest()


def endpoints(a):
    return [float(a.lo), float(a.hi)]


def boundaries(k, order, scaled, normalized):
    inside, outside = order[:k], order[k:]
    selected_lower = float(scaled.lo[inside].min())
    excluded_upper = float(scaled.hi[outside].max())
    membership_gap = float(down(selected_lower - excluded_upper))
    if k > 1:
        adjacent = down(scaled.lo[inside[:-1]] - scaled.hi[inside[1:]])
        ordered_gap = float(adjacent.min())
    else:
        ordered_gap = None
    boundary_row = inside[-1]
    return dict(
        k=k, proved_real_membership=membership_gap > 0,
        proved_real_ordered_top_k=membership_gap > 0 and (ordered_gap is None or ordered_gap > 0),
        kth_row_id=int(boundary_row), kth_score_interval=endpoints(Box(normalized.lo[boundary_row],
                                                                         normalized.hi[boundary_row])),
        best_excluded_score_interval=[float(normalized.lo[outside].max()),
                                      float(normalized.hi[outside].max())],
        scaled_membership_separation_lower=membership_gap, scaled_internal_adjacent_separation_lower=ordered_gap,
        full_reference_order_top_k_sha256=sha256(np.asarray(inside, dtype="<i8").tobytes()).hexdigest(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--intervals", type=Path)
    parser.add_argument("--ks", type=int, nargs="+", default=(1, 5, 16, 64))
    args = parser.parse_args()
    if min(args.ks) < 1 or max(args.ks) >= 597:
        parser.error("expected 1 <= k < 597")
    if sha256(args.digits.read_bytes()).hexdigest() != t3.DIGITS_SHA256:
        parser.error("the input does not match the pinned scikit-learn 1.7.2 digits.csv.gz")
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    check_primitives()

    fixture = next(replay.fixture_list(args.digits, ("wide384",)))
    frozen_hash = replay.checkpoint_hash(fixture)
    if frozen_hash != PINNED_CHECKPOINT:
        raise ArithmeticError(f"regenerated checkpoint does not match the reviewed Spark snapshot: {frozen_hash}")
    model = tuple(tuple(Box.point(t.numpy()) for t in group) for group in (fixture.weights, fixture.biases))
    validation, candidates = (tuple(t.numpy() for t in dataset) for dataset in (fixture.validation, fixture.pool))
    start = perf_counter()
    av, gv, validation_residual, validation_gates = forward(model, validation)
    direction = mean_gradient(model[0], av, gv, validation_residual)
    mean_norm = direction_norm(direction)
    a, g, residual, candidate_gates = forward(model, candidates)
    scaled, candidate_norm = candidate_scores(model[0], a, g, residual, direction)
    normalized = divide(scaled, mean_norm)
    audit_seconds = perf_counter() - start

    with torch.no_grad():
        reference, _, order, oracle = replay.fp64_reference(fixture, args.ks, 24)
    reference, order = reference.numpy(), order.numpy()
    report = dict(
        fixture=fixture.name, checkpoint_sha256=frozen_hash, pinned_data_sha256=t3.DIGITS_SHA256,
        validation_binary_data_sha256=sha_data(fixture.validation),
        candidate_binary_data_sha256=sha_data(fixture.pool),
        split_sha256=fixture.details["split_sha256"],
        script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        python=platform.python_version(), numpy=np.__version__, torch=torch.__version__,
        assumptions=ASSUMPTIONS, decimal_precision=DECIMAL_CONTEXT.prec,
        validation_gate_intervals=validation_gates, candidate_gate_intervals=candidate_gates,
        mean_validation_norm_interval=endpoints(mean_norm),
        smallest_certified_candidate_norm_lower=float(candidate_norm.lo.min()),
        max_normalized_cosine_interval_width=float(up(normalized.hi - normalized.lo).max()),
        normalized_intervals_containing_fp64_reference=int(
            ((normalized.lo <= reference) & (reference <= normalized.hi)).sum()),
        independent_fp64_autograd_oracle=oracle, audit_wall_seconds=audit_seconds,
        cases=[boundaries(k, order, scaled, normalized) for k in args.ks],
    )
    if args.intervals:
        np.savez_compressed(args.intervals, normalized_lower=normalized.lo, normalized_upper=normalized.hi,
                            scaled_lower=scaled.lo, scaled_upper=scaled.hi,
                            reference_scores=reference, reference_order=order,
                            candidate_norm_lower=candidate_norm.lo, candidate_norm_upper=candidate_norm.hi,
                            mean_validation_norm=np.asarray(endpoints(mean_norm)))
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    for row in report["cases"]:
        print(f"k={row['k']} exact membership={row['proved_real_membership']} "
              f"exact order={row['proved_real_ordered_top_k']} "
              f"gap≥{row['scaled_membership_separation_lower']:.9g}")


if __name__ == "__main__":
    main()
