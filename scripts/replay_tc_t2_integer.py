#!/usr/bin/env python3
"""Use bounded integer head products to screen exact softmax alignment decisions."""

import argparse
import json
import random
from statistics import median
from time import perf_counter

import numpy as np
import torch


class Packed:
    def __init__(self, rows, second):
        scale, code, reconstruction = quantize(rows)
        original = rows.to(torch.float64)
        self.scale = scale
        self.code = code
        self.norm = norm(original)
        self.error = norm(original - reconstruction)
        self.reconstruction_norm = norm(reconstruction)
        if second:
            self.scale2, self.code2, residual = quantize(original - reconstruction)
            self.residual_norm = norm(residual)
            combined = reconstruction + residual
            self.combined_norm = norm(combined)
            self.combined_error = norm(original - combined)

    def select(self, indices):
        selected = object.__new__(Packed)
        selected.__dict__ = {key: value[indices] for key, value in self.__dict__.items()}
        return selected


def norm(rows):
    # Small outward padding for representable norms and scale arithmetic.
    inflation = 1 + 8 * rows.shape[1] * torch.finfo(torch.float64).eps
    return torch.linalg.vector_norm(rows, dim=1) * inflation


def quantize(rows):
    maxima = rows.abs().amax(dim=1)
    scale = torch.where(maxima == 0, 1, maxima.div(127)).float()
    # If the first nonzero magnitude divided by 127 underflows, scale 1 is
    # still valid. The large reconstruction error is paid by the certificate.
    scale = torch.where(scale == 0, 1, scale)
    bounds = scale.double()[:, None]
    code = torch.round(rows.double() / bounds).clamp(-127, 127).to(torch.int8)
    return scale, code, code.double() * bounds


def weight_layout(code):
    width = (-code.shape[1]) % 32
    classes = (-len(code)) % 32
    return torch.nn.functional.pad(code, (0, width, 0, classes)).T.contiguous()


def integer_product(features, columns, classes):
    # CUDA int8 GEMM needs aligned inner/output sizes and larger aligned row tiles.
    # Pad candidate rows within each call and expose the padded work count.
    padded_rows = max(32, ((len(features) + 31) // 32) * 32)
    width = columns.shape[0] - features.shape[1]
    if columns.shape[0] * (127 * 127) > torch.iinfo(torch.int32).max:
        raise ValueError("Accumulator width can overflow int32")
    if features.device.type == "cuda":
        padded = torch.nn.functional.pad(features, (0, width, 0, padded_rows - len(features)))
        product = torch._int_mm(padded, columns)
        return product[:len(features), :classes], padded_rows
    product = features.int() @ columns[:features.shape[1], :classes].int()
    return product, len(features)


def product_bounds(inputs, params, primary, residual, bias, tier, dtype):
    classes = len(params.scale)
    product, padded = integer_product(inputs.code, primary, classes)
    center = product.to(dtype) * inputs.scale.to(dtype)[:, None] * params.scale.to(dtype)[None, :]
    magnitude = center.abs()
    if tier == 1:
        radius = inputs.norm[:, None] * params.error[None, :]
        radius += inputs.error[:, None] * params.reconstruction_norm[None, :]
    else:
        cross1, _ = integer_product(inputs.code2, primary, classes)
        cross2, _ = integer_product(inputs.code, residual, classes)
        term1 = cross1.to(dtype) * inputs.scale2.to(dtype)[:, None] * params.scale.to(dtype)[None, :]
        term2 = cross2.to(dtype) * inputs.scale.to(dtype)[:, None] * params.scale2.to(dtype)[None, :]
        center = center + term1 + term2
        magnitude = magnitude + term1.abs() + term2.abs()
        radius = inputs.norm[:, None] * params.combined_error[None, :]
        radius += inputs.combined_error[:, None] * params.combined_norm[None, :]
        radius += inputs.residual_norm[:, None] * params.residual_norm[None, :]
    if bias is not None:
        center = center + bias
        magnitude = magnitude + bias.abs()
    radius = radius.to(dtype)
    radius += 32 * torch.finfo(dtype).eps * (magnitude + radius + 1)
    return center, radius, padded


def ratio(numerator, complement, default):
    total = numerator + complement
    return torch.where(total > 0, numerator / total, default)


def interval_from_logits(center, radius, probability, validation_y, anchor, shift, cutoff):
    # On each candidate row choose one common exponent shift for both boxes.
    ceiling = center + radius
    offset = ceiling.amax(dim=1, keepdim=True)
    low, high = (center - radius - offset).exp(), (ceiling - offset).exp()
    z_lo, z_hi = low.sum(dim=1, keepdim=True), high.sum(dim=1, keepdim=True)
    dot_lo, dot_hi = low @ probability.T, high @ probability.T
    count = center.shape[1] + 12
    eps = torch.finfo(center.dtype).eps
    reduction_guard = min(0.49, 2.5 * count * eps)
    # Widen separately before subtracting to obtain safe complementary sums
    # in the real-arithmetic box. This also guards rounded positive sums.
    lo_scale, hi_scale = 1 - reduction_guard, 1 + reduction_guard
    complement_hi = (hi_scale * z_hi - lo_scale * dot_hi).clamp_min(0)
    complement_lo = (lo_scale * z_lo - hi_scale * dot_lo).clamp_min(0)
    average_lo = ratio(lo_scale * dot_lo, complement_hi, 0.0)
    average_hi = ratio(hi_scale * dot_hi, complement_lo, 1.0)
    p_lo, p_hi = low[:, validation_y], high[:, validation_y]
    label_lo = ratio(lo_scale * p_lo, (hi_scale * z_hi - lo_scale * p_hi).clamp_min(0), 0.0)
    label_hi = ratio(hi_scale * p_hi, (lo_scale * z_lo - hi_scale * p_lo).clamp_min(0), 1.0)
    left = anchor * (average_lo - label_hi - shift)
    right = anchor * (average_hi - label_lo - shift)
    guard = 128 * eps * (anchor.abs() + cutoff.abs() + 1)
    lower, upper = torch.minimum(left, right) - guard, torch.maximum(left, right) + guard
    yes, no = lower > cutoff, upper <= cutoff
    return yes, yes | no, lower, upper


def load(args, device):
    if args.trace:
        with np.load(args.trace, allow_pickle=False) as arrays:
            def get(key, limit=None):
                return torch.as_tensor(arrays[key][:limit], device=device)
            yv = get("validation_labels")
            xv = get("validation_h")
            permutation = torch.arange(len(yv), device=device)
            if args.positions_per_parent:
                width = args.positions_per_parent
                if len(yv) % width:
                    raise ValueError("Validation rows must be divisible by --positions-per-parent")
                permutation = permutation.reshape(-1, width).T.flatten()
            indices = permutation[args.offset:args.offset + args.queries]
            bias = get("b") if "b" in arrays else None
            return (get("W"), bias, get("candidate_h", args.rows), get("candidate_labels", args.rows),
                    xv[indices], yv[indices], get("tune_h", args.tune), get("tune_labels", args.tune))
    rng = torch.Generator().manual_seed(718)
    rows = args.rows or 96
    w = torch.randn(args.classes, args.width, generator=rng) / (args.width ** 0.5)
    features = torch.randn(rows + args.queries + args.tune, args.width, generator=rng) * 2.0
    labels = torch.randint(args.classes, (len(features),), generator=rng)
    w, features, labels = w.to(device), features.to(device), labels.to(device)
    return w, None, features[:rows], labels[:rows], features[rows:rows + args.queries], \
        labels[rows:rows + args.queries], features[rows + args.queries:], labels[rows + args.queries:]


def exact_scores(weights, bias, h, probability, validation_y, anchor, shift):
    p = torch.nn.functional.linear(h, weights, bias).softmax(dim=1)
    return anchor * (p @ probability.T - p[:, validation_y] - shift)


def geometry(h, y, v, vy, probability, with_bias):
    direction = h @ v.T + int(with_bias)
    shift = probability[:, y].T - (y[:, None] == vy).to(probability.dtype)
    return direction, shift


def profile(device, operations, repeats):
    def sync():
        if device.type == "cuda":
            torch.cuda.synchronize(device)

    samples = {key: [] for key in operations}
    final = {}
    rng = random.Random(8403)
    for repeat in range(repeats + 1):
        order = list(operations)
        rng.shuffle(order)
        for name in order:
            sync()
            start = perf_counter()
            output = operations[name]()
            sync()
            elapsed = 1000 * (perf_counter() - start)
            if repeat:
                samples[name].append(elapsed)
            final[name] = output
    return {name: {"median_ms": median(values), "samples_ms": values} for name, values in samples.items()}, final


def emit(event, **payload):
    print(json.dumps({"event": event, **payload}, allow_nan=False), flush=True)


@torch.inference_mode()
def run(args):
    device = torch.device(args.device)
    torch.set_num_threads(args.threads)
    torch.set_float32_matmul_precision("highest")
    bound_dtype = torch.float32 if args.bounds_dtype == "float32" else torch.float64
    w, b, h, y, v, vy, tune, tune_y = load(args, device)
    if len(h) == 0 or len(v) != args.queries or len(tune) == 0:
        raise ValueError("Insufficient candidate, validation or tuning rows")
    if any(x.dtype != torch.float32 or not torch.isfinite(x).all() for x in (w,h,v,tune)):
        raise ValueError("Expected finite float32 input features and head parameters")

    def to_f64():
        return w.double(), None if b is None else b.double()

    cache_time, wide = profile(device, {"wide_cache": to_f64}, min(3, args.repeats))
    w64, b64 = wide["wide_cache"]

    def prepare(second):
        stored = Packed(w, second)
        first = weight_layout(stored.code)
        remaining = weight_layout(stored.code2) if second else None
        del stored.code
        if second:
            del stored.code2
        return stored, first, remaining

    prepare_modes = {"pack_first": lambda: prepare(False), "pack_both": lambda: prepare(True)}
    build, weights = profile(device, prepare_modes, min(3, args.repeats))
    stored1, primary1, _ = weights["pack_first"]
    stored2, primary2, residual2 = weights["pack_both"]
    start = perf_counter()
    probability = torch.nn.functional.linear(v.double(), w64, b64).softmax(dim=1)
    h64 = h.double()
    reference_anchor, reference_shift = geometry(h64, y, v.double(), vy, probability, b is not None)
    tune_h = tune.double()
    tune_anchor, tune_shift = geometry(tune_h, tune_y, v.double(), vy, probability, b is not None)
    tune_scores = exact_scores(w64, b64, tune_h, probability, vy, tune_anchor, tune_shift)
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    common_ms = (perf_counter() - start) * 1000
    emit("setup", trace=args.trace, rows=len(h), classes=len(w), dim=h.shape[1], queries=len(v),
         offset=args.offset, positions_per_parent=args.positions_per_parent, tune_rows=len(tune),
         device=str(device), torch=torch.__version__, numpy=np.__version__, bounds_dtype=args.bounds_dtype,
         repeats=args.repeats, modes=args.modes, common_validation_and_tuning_ms=common_ms,
         f64_cache_ms=cache_time["wide_cache"]["median_ms"],
         packed_weight_bytes_first=primary1.numel()*primary1.element_size(),
         packed_weight_bytes_both=primary2.numel()*primary2.element_size() + residual2.numel()*residual2.element_size(),
         weight_summary_bytes_first=sum(t.numel()*t.element_size() for t in vars(stored1).values()),
         weight_summary_bytes_both=sum(t.numel()*t.element_size() for t in vars(stored2).values()),
         fp32_weight_bytes=w.numel()*w.element_size(),
         fp64_weight_bytes=w64.numel()*w64.element_size(), weight_build=build)

    p_bounds = probability.to(bound_dtype)
    b_bounds = None if b is None else b.to(bound_dtype)
    prefix_norm = norm(h64)
    w_norm = stored1.norm
    dims = h.shape[1]
    dense_roundoff = 4 * dims * torch.finfo(torch.float32).eps
    anchor_bound = reference_anchor.to(bound_dtype)
    shift_bound = reference_shift.to(bound_dtype)

    def full64(indices=None):
        if indices is None:
            return exact_scores(w64, b64, h64, probability, vy, reference_anchor, reference_shift)
        return exact_scores(w64, b64, h64[indices], probability, vy,
                            reference_anchor[indices], reference_shift[indices])

    def full32():
        direction, offset = geometry(h, y, v, vy, probability.float(), b is not None)
        return exact_scores(w, b, h, probability.float(), vy, direction, offset)

    truth = full64()

    for quantile in args.cutoffs:
        cutoff = torch.zeros(args.queries, dtype=torch.float64, device=device) if quantile == "zero" else \
            torch.quantile(tune_scores, float(quantile), dim=0)
        t = cutoff.to(bound_dtype)
        reference_decision = truth > cutoff

        def evaluate(center, radius, rows=None):
            anchor = anchor_bound if rows is None else anchor_bound[rows]
            shift = shift_bound if rows is None else shift_bound[rows]
            return interval_from_logits(center, radius, p_bounds, vy, anchor, shift, t)[:2]

        def finish(decision, complete, rows_first, rows_refine, padded_first, padded_refine):
            ids = torch.nonzero(~complete.all(dim=1)).flatten()
            result = decision.clone()
            if len(ids):
                exact = full64(ids) > cutoff
                result[ids] = torch.where(complete[ids], decision[ids], exact)
            return result, complete, len(ids), rows_first, rows_refine, padded_first, padded_refine

        def float_guard():
            center = torch.nn.functional.linear(h,w,b).to(bound_dtype)
            radius = (dense_roundoff * prefix_norm[:, None] * w_norm).to(bound_dtype)
            if b is not None:
                radius += dense_roundoff * b.abs()
            decision, complete = evaluate(center,radius)
            return finish(decision, complete, len(h), 0, len(h), 0)

        def integer_chain(two):
            cache, primary, residual = weights["pack_both" if two else "pack_first"]
            row = Packed(h, False)
            center, radius, padded = product_bounds(row, cache, primary, residual, b_bounds, 1, bound_dtype)
            result, complete = evaluate(center, radius)
            refined_rows = 0
            refined_padded = 0
            if two:
                ids = torch.nonzero(~complete.all(dim=1)).flatten()
                refined_rows = len(ids)
                if refined_rows:
                    second = Packed(h[ids], True)
                    center, radius, refined_padded = product_bounds(second, cache, primary, residual, b_bounds, 2, bound_dtype)
                    later, later_complete = evaluate(center, radius, ids)
                    result[ids] = torch.where(complete[ids], result[ids], later)
                    complete[ids] |= later_complete
            return finish(result, complete, len(h), refined_rows, padded, refined_padded)

        operations = {
            "fp32": lambda: full32() > cutoff,
            "fp64": lambda: full64() > cutoff,
            "fp32_bound": float_guard,
            "int8": lambda: integer_chain(False),
            "int8_cascade": lambda: integer_chain(True),
        }
        time, final = profile(device, {name: operations[name] for name in args.modes}, args.repeats)
        emit("cutoff", cut=quantile, thresholds=cutoff.tolist(), accepted=reference_decision.sum(dim=0).tolist())
        for name, output in final.items():
            if name in ("fp32","fp64"):
                emit("method", mode=name, cut=quantile, differences=int((output != reference_decision).sum()),
                     precision="float32" if name=="fp32" else "float64", **time[name])
                continue
            decisions, mask, fallback, first, refined, padded, more_padded = output
            errors = decisions != reference_decision
            emit("method", mode=name, cut=quantile, early_pairs=int(mask.sum()),
                 early_disagreements=int((mask & errors).sum()), differences=int(errors.sum()),
                 fallback_union=fallback, rows_first=first, rows_second=refined,
                 padded_first=padded, padded_second=more_padded,
                 int8_products=0 if name=="fp32_bound" else padded + 3*more_padded,
                 exact_fp64_rows=fallback, **time[name])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trace")
    p.add_argument("--device", default="cpu", choices=["cpu", "cuda"])
    p.add_argument("--rows", type=int)
    p.add_argument("--classes", type=int, default=1024)
    p.add_argument("--width", type=int, default=64)
    p.add_argument("--queries", type=int, default=4)
    p.add_argument("--offset", type=int, default=0)
    p.add_argument("--positions-per-parent", type=int)
    p.add_argument("--tune", type=int, default=144)
    p.add_argument("--cutoffs", nargs="+", default=["zero", ".75", ".90"])
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--bounds-dtype", choices=["float32","float64"], default="float32")
    p.add_argument("--modes", nargs="+", choices=["fp32","fp64","fp32_bound","int8","int8_cascade"],
                   default=["fp32","fp64","fp32_bound","int8","int8_cascade"])
    args = p.parse_args()
    if args.repeats <= 0 or min(args.queries,args.classes,args.width,args.tune) <= 0 or args.offset < 0:
        p.error("Counts must be positive and offset must be nonnegative")
    run(args)


if __name__ == "__main__":
    main()
