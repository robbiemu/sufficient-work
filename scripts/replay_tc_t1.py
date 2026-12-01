#!/usr/bin/env python3
"""Time matched dense and certified low-rank cutoff checks at a frozen head.

The common inputs are stored features h, stored softmax residuals d, and one
validation direction V. The target is the strict decision d @ V @ h > t on
those represented arrays, using the exact validation product for a trace. A trace uses float32 NPZ arrays W, optional b,
candidate_h, validation_h, optional tune_h, and the corresponding integer
*_labels arrays. Bias appends one to h. A trace with no tune split uses t=0.
Synthetic heads use one matched candidate/tune pool and either a thin or flat
controlled spectrum. Extra cutoffs are quantiles from the separate tune split.

The certificate audits the stored full factors U, s, T, including their
reconstruction E = V - U diag(s) T.T and Gram defects. For Q = U or T write
delta >= ||Q.T Q - I||_2, L = sqrt(1+delta), and p = Q_r.T x. Then
  ||Q_tail.T x|| <= L (sqrt(||x||^2 - (1-delta)||p||^2) + delta ||x||).
This follows by subtracting Q_r p, bounding the remaining norm with the Gram
defect, and using ||Q_tail.T Q_r||_2 <= delta. The radius is the product of
these two bounds times s[r], plus ||E||_F ||d|| ||h|| and a center error bound.
The Frobenius audits and roundoff envelopes are described at their definitions.

Query timing includes projections, norms, dynamic compaction, exact fallback
and cutoff comparisons. A trace also times the full validation-product
contraction and uses it for fallback. A synthetic screen uses dense fallback.
All timings are synchronized wall-clock medians. Each repeat uses resident
input arrays and directions, and recomputes every projection and score.
Trace setup reports dense V formation separately because the exact validation
product can query with only the validation factors. The screened trace incurs
dense formation during its a posteriori audit. FP64 candidate oracle checks
are outside timing.
"""

import argparse
import json
import math
import os
from dataclasses import dataclass
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
import torch


U64 = 2**-53


@dataclass
class Rows:
    features: torch.Tensor
    residual: torch.Tensor

    def batches(self, batch_size):
        return [
            Rows(h, d)
            for h, d in zip(self.features.split(batch_size), self.residual.split(batch_size))
        ]


@dataclass
class Factors:
    left: torch.Tensor
    singular: torch.Tensor
    right: torch.Tensor
    reconstruction: float
    left_defect: float
    right_defect: float
    dense_norm: float
    reference_roundoff: float


@dataclass
class Projection:
    basis: torch.Tensor
    gamma_norm: float
    dot_error: float
    norm_error: float
    defect: float
    op: float
    floor: float


@dataclass
class Screen:
    left: Projection
    right: Projection
    singular: torch.Tensor
    next_singular: float
    reconstruction_and_center_error: float


def gamma(count, unit):
    # The guards use order-independent summation bounds for IEEE operations.
    ku = count * unit
    if ku >= 0.25:
        raise ValueError("dimension exceeds the supported roundoff envelope")
    return ku / (1 - ku)


def synchronized(device, operation):
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    begin = perf_counter()
    result = operation()
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    return result, 1e3 * (perf_counter() - begin)


def interleaved_times(device, operations, warmups, repeats):
    for _ in range(warmups):
        for operation in operations:
            operation()
    times = [[] for _ in operations]
    for repeat in range(repeats):
        for offset in range(len(operations)):
            index = (repeat + offset) % len(operations)
            _, elapsed = synchronized(device, operations[index])
            times[index].append(elapsed)
    return tuple(median(measurements) for measurements in times)


def make_rows(weight, bias, h, labels, chunk_rows):
    h = h.contiguous()
    residual = torch.empty((len(h), len(weight)), device=h.device, dtype=h.dtype)
    for start in range(0, len(h), chunk_rows):
        stop = start + chunk_rows
        logits = h[start:stop] @ weight.mT
        if bias is not None:
            logits.add_(bias)
        block = torch.softmax(logits, dim=1)
        block.scatter_add_(1, labels[start:stop, None], -torch.ones_like(block[:, :1]))
        residual[start:stop] = block
    if bias is not None:
        h = torch.cat((h, torch.ones_like(h[:, :1])), dim=1)
    return Rows(h, residual)


def dense_scores(rows, direction):
    # One batched GEMM, followed by row reductions. Keep no gradient matrices.
    return (rows.features @ direction.mT).mul_(rows.residual).sum(dim=1)


def validation_scores(rows, validation):
    per_validation_class = rows.residual @ validation.residual.mT
    per_validation_feature = rows.features @ validation.features.mT
    return per_validation_class.mul_(per_validation_feature).sum(dim=1) / len(validation.features)


def verify_scale(name, values):
    # Limits all working intermediates to a safe range for the stated guards.
    magnitude = values.abs().amax().item()
    if not math.isfinite(magnitude) or magnitude > 1e6:
        raise ValueError(f"{name} must be finite with magnitude at most 1e6")


def norm_upper_64(values):
    computed = torch.linalg.vector_norm(values).item()
    return computed * (1 + gamma(2 * values.numel() + 8, U64)) + 1e-140


def audited_factors(direction, dtype, decomposition, matrix_block, validation):
    left, singular, right = [item.to(dtype).contiguous() for item in decomposition()]
    # Exact widening of stored factors, followed by an a posteriori check.
    u, s, t = left.double(), singular.double(), right.double()
    rank = len(s)
    verify_scale("factor singular values", s)
    eye = torch.eye(rank, device=direction.device, dtype=torch.float64)

    def gram_defect(q):
        # Frobenius dominates operator norm. A componentwise error bound for
        # q.T @ q also has Frobenius norm <= gamma(2*m+8) ||q||_F^2.
        measured = norm_upper_64(q.mT @ q - eye)
        arithmetic = gamma(2 * len(q) + 8, U64) * norm_upper_64(q) ** 2
        return (measured + arithmetic) * (1 + 16 * U64)

    u_defect, t_defect = gram_defect(u), gram_defect(t)
    if max(u_defect, t_defect) >= 0.01:
        raise ValueError("factor Gram defect exceeds supported range")
    residual_norm = 0.0
    dense_norm = 0.0
    for start in range(0, len(u), matrix_block):
        stop = start + matrix_block
        dense = direction[start:stop].double()
        approx = (u[start:stop] * s) @ t.mT
        residual_norm = math.hypot(residual_norm, norm_upper_64(dense - approx))
        dense_norm = math.hypot(dense_norm, norm_upper_64(dense))
    arithmetic = gamma(2 * rank + 8, U64) * norm_upper_64(u) * s[0].item() * norm_upper_64(t)
    aggregate_guard = 1 + gamma(4 * math.ceil(len(u) / matrix_block) + 8, U64)
    reference_roundoff = 0.0
    if validation is not None:
        n = len(validation.features)
        # FP64 GEMM followed by division to form the trace audit matrix.
        reference_roundoff = (
            gamma(2 * n + 8, U64) * norm_upper_64(validation.residual.double())
            * norm_upper_64(validation.features.double()) / n * (1 + 16 * U64)
        )
    reconstruction = (residual_norm + arithmetic) * aggregate_guard + reference_roundoff
    return Factors(left, singular, right, reconstruction * (1 + 16 * U64),
                   u_defect, t_defect, dense_norm * aggregate_guard, reference_roundoff)


def build_screen(factors, rank):
    unit = torch.finfo(factors.left.dtype).eps / 2
    # Pad the row squared norm and center with a small absolute floor, also
    # covering effects around zero for the supported magnitude/range limits.
    floor = 1e-24 if factors.left.dtype == torch.float32 else 1e-200

    def make_projection(q, defect):
        op = math.sqrt(1 + defect)
        norm_guard = gamma(2 * len(q) + 8, unit)
        # ||fl(x@Q_r)-x@Q_r|| <= gamma * ||Q_r||_F ||x||.
        dot_error = norm_guard * math.sqrt(rank * (1 + defect))
        # Difference of squared projection norms plus the reduction error.
        squared_error = (2 * op + dot_error) * dot_error
        squared_error += gamma(2 * rank + 8, unit) * (op + dot_error) ** 2
        return Projection(q[:, :rank].contiguous(), norm_guard, dot_error,
                          squared_error, defect, op, floor)

    left = make_projection(factors.left, factors.left_defect)
    right = make_projection(factors.right, factors.right_defect)
    # Perturbing the two projection vectors and evaluating the weighted
    # contraction costs this multiple of s[0] ||d|| ||h||.
    center_error = (
        left.dot_error * right.op
        + (left.op + left.dot_error) * right.dot_error
        + gamma(2 * rank + 8, unit)
        * (left.op + left.dot_error) * (right.op + right.dot_error)
    )
    return Screen(left, right, factors.singular[:rank].contiguous(),
                  factors.singular[rank].item(),
                  factors.reconstruction + center_error * factors.singular[0].item())


def projected(rows, rule):
    projection = rows @ rule.basis
    # The two large reductions run in working precision; bounds on their
    # errors and all scalar-row guard algebra use FP64.
    norm_sq = rows.square().sum(dim=1).double()
    projected_sq = projection.square().sum(dim=1).double()
    norm_sq_upper = norm_sq / (1 - rule.gamma_norm) + rule.floor
    norm_upper = norm_sq_upper.sqrt()
    # Pad before the subtraction to cover cancellation in the bound itself.
    base = (1 + rule.norm_error + 32 * U64) * norm_sq_upper
    credit = (1 - rule.defect) * (1 - 16 * U64) * projected_sq
    perp = ((base - credit).clamp_min_(0) + rule.floor).sqrt_()
    tail = rule.op * (perp + rule.defect * norm_upper)
    return projection, norm_upper, tail


def screen_query(rows, exact_scores, packed, cutoff):
    dh, d_norm, d_tail = projected(rows.residual, packed.left)
    hh, h_norm, h_tail = projected(rows.features, packed.right)
    center = (dh * hh * packed.singular).sum(dim=1).double()
    radius = packed.next_singular * d_tail * h_tail
    radius += packed.reconstruction_and_center_error * d_norm * h_norm
    radius = radius * (1 + 128 * U64) + packed.left.floor
    gap = center - cutoff
    decisions = gap > radius
    fallback = ~(decisions | (gap < -radius))
    # nonzero compacts to a dynamic shape and synchronizes CUDA. Its cost,
    # the gathers, exact score calculation, and scatter are all timed.
    unresolved = torch.nonzero(fallback).flatten()
    if len(unresolved) == len(decisions):
        decisions = exact_scores(rows) > cutoff
    elif len(unresolved):
        subset = Rows(rows.features.index_select(0, unresolved),
                      rows.residual.index_select(0, unresolved))
        decisions.index_copy_(0, unresolved, exact_scores(subset) > cutoff)
    return decisions, fallback, center, radius


def dense_oracle(rows, direction, batch_size):
    widened = direction.double()
    return torch.cat([
        dense_scores(Rows(batch.features.double(), batch.residual.double()), widened)
        for batch in rows.batches(batch_size)
    ])


def quantiles(values, probabilities):
    return torch.quantile(values, torch.tensor(probabilities, dtype=values.dtype,
                                               device=values.device)).tolist()


def cutoff_values(tune, direction, dtype, args):
    cutoffs = [("zero", 0.0)]
    if tune is not None and args.quantiles:
        scores = dense_oracle(tune, direction, args.oracle_batch)
        for q, value in zip(args.quantiles, quantiles(scores, args.quantiles)):
            # Dense and screened executions compare to the same represented cutoff.
            cutoff = torch.tensor(value, dtype=dtype).item()
            cutoffs.append((f"tune_q{q:g}", cutoff))
    return cutoffs


def factor_svd(matrix):
    # thin U, s, T on either device. CUDA gesvd is a deterministic QR driver.
    kwargs = {"driver": "gesvd"} if matrix.device.type == "cuda" else {}
    u, s, right_t = torch.linalg.svd(matrix, full_matrices=False, **kwargs)
    return u, s, right_t.mT


def trace_decomposition(validation):
    # V = D_val.T H_val / n. The orthogonal changes of basis reduce the
    # SVD to at most n-by-n while retaining the full vocabulary and width.
    u, du = torch.linalg.qr(validation.residual.double().mT)
    t, ht = torch.linalg.qr(validation.features.double().mT)
    small_u, s, small_t = factor_svd((du @ ht.mT) / len(validation.features))
    order = len(s)
    return u @ small_u[:, :order], s, t @ small_t[:, :order]


def replay(name, rows, tune, direction, decomposition, common, args,
           validation=None, oracle_direction=None):
    device = direction.device
    oracle_direction = direction if oracle_direction is None else oracle_direction
    classes, width = direction.shape
    for label, tensor in (("features", rows.features), ("residual", rows.residual),
                          ("direction", direction)):
        verify_scale(label, tensor)
    if classes > 2**18 or width > 2**14:
        raise ValueError("matrix exceeds the supported roundoff envelope")

    cutoffs, cutoff_setup_ms = synchronized(
        device, lambda: cutoff_values(tune, oracle_direction, direction.dtype, args))
    oracle = dense_oracle(rows, oracle_direction, args.oracle_batch)
    if not torch.isfinite(oracle).all():
        raise ValueError("dense oracle scores must be finite")
    factors, setup_ms = synchronized(
        device, lambda: audited_factors(oracle_direction, direction.dtype, decomposition,
                                        args.matrix_block, validation))
    trace_rank = len(validation.features) if validation is not None else 0
    dense_work = classes * width
    exact_factor_work = trace_rank * (classes + width)
    element_bytes = direction.element_size()

    def exact_batch(batch):
        if validation is not None:
            return validation_scores(batch, validation)
        return dense_scores(batch, direction)
    ranks = [rank for rank in args.ranks if rank < len(factors.singular)]
    if not ranks:
        raise ValueError(f"need at least one rank below {len(factors.singular)} for {name}")
    batches = sorted({min(batch, len(oracle)) for batch in args.batch_sizes})
    fixture = {
        "name": name,
        "classes": classes,
        "features": width,
        "candidates": len(oracle),
        "tune_rows": len(tune.features) if tune is not None else 0,
        "factor_prep_ms": setup_ms,
        "cutoff_prep_ms": cutoff_setup_ms,
        "dense_direction_frobenius_upper": factors.dense_norm,
        "full_reconstruction_frobenius_upper": factors.reconstruction,
        "trace_reference_roundoff_frobenius_upper": factors.reference_roundoff,
        "shared_candidate_bytes": len(oracle) * (classes + width) * element_bytes,
        "dense_direction_bytes": dense_work * element_bytes,
        "exact_validation_factor_bytes": exact_factor_work * element_bytes if trace_rank else None,
        "screen_fallback": "validation_product" if trace_rank else "dense",
        "left_gram_defect_upper": factors.left_defect,
        "right_gram_defect_upper": factors.right_defect,
        "singular_values_of_factorization": factors.singular.tolist(),
        **common,
        "results": [],
    }
    # Standard FP64 dense-contraction error bound, used only in the audit.
    oracle_scale = (gamma(2 * (classes + width) + 8, U64) * factors.dense_norm
                    + factors.reference_roundoff)
    h64 = rows.features.double()
    h_norm = h64.norm(dim=1)
    del h64
    d_norm = torch.cat([block.double().norm(dim=1)
                        for block in rows.residual.split(args.oracle_batch)])
    oracle_error = oracle_scale * h_norm * d_norm * (1 + 1e-8) + 1e-140

    for rank in ranks:
        packed, pack_ms = synchronized(device, lambda: build_screen(factors, rank))
        for cutoff_name, cutoff in cutoffs:
            truth = oracle > cutoff
            abs_margin = (oracle - cutoff).abs()
            margin_p10, margin_median, margin_p90 = quantiles(abs_margin, (0.1, 0.5, 0.9))
            oracle_uncertain = (abs_margin <= oracle_error) & (h_norm != 0) & (d_norm != 0)
            if oracle_uncertain.any():
                raise AssertionError(f"{name}/{cutoff_name}: FP64 oracle too close to cutoff")
            for size in batches:
                chunks = rows.batches(size)

                def dense():
                    return [dense_scores(batch, direction) > cutoff for batch in chunks]

                def exact_factor():
                    return [validation_scores(batch, validation) > cutoff for batch in chunks]

                def screen():
                    return [screen_query(batch, exact_batch, packed, cutoff) for batch in chunks]

                operations = (dense, screen, exact_factor) if trace_rank else (dense, screen)
                dense_ms, screen_ms, *factor_time = interleaved_times(
                    device, operations, args.warmups, args.repeats)
                exact_factor_ms = factor_time[0] if trace_rank else None
                d = torch.cat(dense())
                decision, fallback, center, radius = map(torch.cat, zip(*screen()))
                checked = [d, decision]
                if trace_rank:
                    checked.append(torch.cat(exact_factor()))
                if any(not torch.equal(decisions, truth) for decisions in checked):
                    raise AssertionError(
                        f"{name}/{rank}/{cutoff_name}/{size}: disagreement with FP64 dense oracle; "
                        "retry with --precision float64 if a working-precision score rounds across cutoff")
                excess = (oracle - center).abs() - radius - oracle_error
                if torch.any(excess > 0):
                    raise AssertionError(f"{name}/{rank}/{cutoff_name}/{size}: invalid interval")
                fraction = fallback.double().mean().item()
                prep_vs_dense = setup_ms + pack_ms
                prep_vs_factor = prep_vs_dense + common["dense_direction_prep_ms"]
                best_baseline = "dense"
                best_ms, prep = dense_ms, prep_vs_dense
                if exact_factor_ms is not None and exact_factor_ms < dense_ms:
                    best_baseline = "validation_product"
                    best_ms, prep = exact_factor_ms, prep_vs_factor
                delta = best_ms - screen_ms
                reuse = math.floor(prep / delta) + 1 if delta > 0 else None
                fallback_work = exact_factor_work if trace_rank else dense_work
                screening_work = rank * (classes + width) + fraction * fallback_work
                fixture["results"].append({
                    "rank": rank,
                    "next_factor_singular": packed.next_singular,
                    "cutoff_name": cutoff_name,
                    "cutoff": cutoff,
                    "absolute_margin_p10": margin_p10,
                    "absolute_margin_median": margin_median,
                    "absolute_margin_p90": margin_p90,
                    "median_radius": torch.median(radius).item(),
                    "selected_rows": truth.sum().item(),
                    "certified_rows": len(oracle) - fallback.sum().item(),
                    "fallback_fraction": fraction,
                    "arithmetic_work_fraction": screening_work / dense_work,
                    "arithmetic_work_fraction_vs_validation_product":
                        screening_work / exact_factor_work if trace_rank else None,
                    "batch_rows": size,
                    "batches_per_pass": len(chunks),
                    "dense_pass_ms": dense_ms,
                    "exact_validation_product_pass_ms": exact_factor_ms,
                    "screen_pass_ms": screen_ms,
                    "screen_factor_bytes": rank * (classes + width + 1) * element_bytes,
                    "screen_fallback_state_bytes": fallback_work * element_bytes,
                    "screen_extra_setup_ms_vs_dense": prep_vs_dense,
                    "screen_extra_setup_ms_vs_validation_product": prep_vs_factor if trace_rank else None,
                    "fastest_exact_baseline": best_baseline,
                    "screen_extra_setup_ms": prep,
                    "screen_one_pass_including_setup_ms": prep + screen_ms,
                    "break_even_passes": reuse,
                    "break_even_query_rows": reuse * len(oracle) if reuse else None,
                    "verified_rows": len(oracle),
                })
    return fixture


def synthetic(args, device, dtype):
    rng = torch.Generator().manual_seed(args.seed)
    c, d = args.classes, args.width
    if args.signal_rank >= min(c, d):
        raise ValueError("--signal-rank must be below min(--classes, --width)")

    def normal(*shape):
        return torch.randn(shape, generator=rng).to(device=device, dtype=dtype)

    def sample(count):
        return normal(count, d), torch.randint(c, (count,), generator=rng).to(device)

    weight = normal(c, d) / math.sqrt(d)
    h, y = sample(args.rows)
    tune_h, tune_y = sample(args.tune_rows)
    rows, rows_ms = synchronized(
        device, lambda: make_rows(weight, None, h, y, args.residual_batch))
    tune, tune_ms = synchronized(
        device, lambda: make_rows(weight, None, tune_h, tune_y, args.residual_batch))

    rank = min(c - 1, d)
    base = normal(c, rank).double()
    # Cross-entropy gradients lie in the class zero-sum subspace.
    u, _ = torch.linalg.qr(base - base.mean(dim=0))
    t, _ = torch.linalg.qr(normal(d, rank).double())
    for name, tail in (("synthetic_thin", args.thin_tail), ("synthetic_flat", 1.0)):
        singular = torch.ones(rank, device=device, dtype=torch.float64)
        singular[args.signal_rank:] = tail
        direction, build_ms = synchronized(device, lambda: ((u * singular) @ t.mT).to(dtype))
        meta = {"candidate_residual_prep_ms": rows_ms, "tune_residual_prep_ms": tune_ms,
                "dense_direction_prep_ms": build_ms, "signal_rank": args.signal_rank,
                "nominal_tail": tail, "direction_source": "controlled synthetic spectrum"}
        yield replay(name, rows, tune, direction, lambda: factor_svd(direction.double()), meta, args)


def trace_fixture(path, args, device, dtype):
    with np.load(path, allow_pickle=False) as trace:
        def float_tensor(key, dims):
            data = trace[key]
            if data.dtype != np.float32 or data.ndim != dims:
                raise ValueError(f"{key} must be a {dims}-dimensional float32 array")
            return torch.as_tensor(data, device=device, dtype=dtype)

        def examples(prefix, limit=None):
            h = float_tensor(f"{prefix}_h", 2)
            y = trace[f"{prefix}_labels"]
            if h.shape != (len(y), weight.size(1)) or y.ndim != 1 or not np.issubdtype(y.dtype, np.integer):
                raise ValueError(f"invalid feature or label shape for {prefix}")
            if len(y) == 0 or y.min() < 0 or y.max() >= len(weight):
                raise ValueError(f"invalid labels for {prefix}")
            return h[:limit], torch.as_tensor(y[:limit], device=device, dtype=torch.long)

        weight = float_tensor("W", 2)
        bias = float_tensor("b", 1) if "b" in trace else None
        if bias is not None and bias.shape != (len(weight),):
            raise ValueError("b must have one entry per class")
        h, y = examples("candidate", args.candidate_limit)
        vh, vy = examples("validation")
        if ("tune_h" in trace) != ("tune_labels" in trace):
            raise ValueError("supply both tune_h and tune_labels or neither")
        has_tune = "tune_h" in trace
        if has_tune:
            th, ty = examples("tune")

    validation, validation_ms = synchronized(
        device, lambda: make_rows(weight, bias, vh, vy, args.residual_batch))
    rows, rows_ms = synchronized(
        device, lambda: make_rows(weight, bias, h, y, args.residual_batch))
    tune, tune_ms = synchronized(
        device, lambda: make_rows(weight, bias, th, ty, args.residual_batch)) if has_tune else (None, 0.0)
    def reference_direction():
        oracle = (validation.residual.double().mT @ validation.features.double()) / len(vh)
        return oracle.to(dtype), oracle

    (direction, oracle), direction_ms = synchronized(device, reference_direction)
    meta = {"file": path.name, "validation_rows": len(vh), "bias": bias is not None,
            "candidate_residual_prep_ms": rows_ms, "tune_residual_prep_ms": tune_ms,
            "validation_residual_prep_ms": validation_ms, "dense_direction_prep_ms": direction_ms,
            "direction_source": "full stored validation mean; compact QR/SVD"}
    del weight
    return replay("trace", rows, tune, direction, lambda: trace_decomposition(validation), meta, args,
                  validation=validation, oracle_direction=oracle)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n", 1)[0])
    parser.add_argument("--trace", type=Path, help="optional frozen-head NPZ")
    parser.add_argument("--trace-only", action="store_true")
    parser.add_argument("--output", type=Path, help="write machine-readable JSON here")
    parser.add_argument("--device", default="auto", help="cpu, cuda, cuda:N, or auto")
    parser.add_argument("--precision", choices=("float32", "float64"), default="float32")
    parser.add_argument("--threads", type=int, default=1, help="PyTorch CPU threads")
    parser.add_argument("--seed", type=int, default=19)
    parser.add_argument("--classes", type=int, default=1024, help="synthetic classes")
    parser.add_argument("--width", type=int, default=512, help="synthetic feature width")
    parser.add_argument("--rows", type=int, default=4096, help="synthetic candidates")
    parser.add_argument("--tune-rows", type=int, default=512, help="synthetic cutoff tuning rows")
    parser.add_argument("--candidate-limit", type=int, help="use this trace prefix")
    parser.add_argument("--ranks", type=int, nargs="+", default=(4, 8, 16))
    parser.add_argument("--signal-rank", type=int, default=8)
    parser.add_argument("--thin-tail", type=float, default=0.0005)
    parser.add_argument("--batch-sizes", type=int, nargs="+", default=(128, 512))
    parser.add_argument("--quantiles", type=float, nargs="*", default=(0.95, 0.99))
    parser.add_argument("--residual-batch", type=int, default=128, help="rows per softmax")
    parser.add_argument("--oracle-batch", type=int, default=64, help="rows per FP64 oracle GEMM")
    parser.add_argument("--matrix-block", type=int, default=4096, help="classes per factor audit block")
    parser.add_argument("--warmups", type=int, default=2)
    parser.add_argument("--repeats", type=int, default=7)
    args = parser.parse_args()

    if args.trace_only and args.trace is None:
        parser.error("--trace-only requires --trace")
    positive = (args.threads, args.classes, args.width, args.rows, args.tune_rows, args.signal_rank,
                args.residual_batch, args.oracle_batch, args.matrix_block, args.repeats,
                *args.ranks, *args.batch_sizes)
    if min(positive) <= 0 or args.warmups < 0 or (args.candidate_limit is not None and args.candidate_limit < 1):
        parser.error("dimensions, ranks, threads, repeats and batch sizes must be positive")
    if not 0 < args.thin_tail < 1 or any(not 0 <= q <= 1 for q in args.quantiles):
        parser.error("invalid thin tail or quantile")
    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    torch.set_num_threads(args.threads)
    torch.set_float32_matmul_precision("highest")
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.use_deterministic_algorithms(True)
    default_device = "cuda" if torch.cuda.is_available() else "cpu"
    device = torch.device(default_device if args.device == "auto" else args.device)
    if device.type not in ("cpu", "cuda"):
        parser.error("choose a CPU or CUDA device")
    dtype = getattr(torch, args.precision)
    report = {
        "schema": 1,
        "torch": torch.__version__,
        "numpy": np.__version__,
        "device": str(device),
        "device_name": torch.cuda.get_device_name(device) if device.type == "cuda" else None,
        "cuda": torch.version.cuda,
        "precision": args.precision,
        "tf32": False,
        "threads": args.threads,
        "seed": args.seed,
        "warmups": args.warmups,
        "repeats": args.repeats,
        "fixtures": [],
    }
    with torch.inference_mode():
        if not args.trace_only:
            report["fixtures"].extend(synthetic(args, device, dtype))
        if args.trace is not None:
            report["fixtures"].append(trace_fixture(args.trace, args, device, dtype))
    report_json = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if args.output is not None:
        args.output.write_text(report_json)
    else:
        print(report_json, end="")


if __name__ == "__main__":
    main()
