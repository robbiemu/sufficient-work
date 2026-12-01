#!/usr/bin/env python3
"""Screen dense softmax alignment with label-separated sums and scalar error bounds."""

import argparse
import json
from pathlib import Path

import torch
from torch.nn.functional import linear

from replay_tc_t2_dense_precision import load, low_logits, read_cutoffs, ready_matrix
from replay_tc_t2_integer import norm, profile

DOUBLE_EPS = torch.finfo(torch.float64).eps
SINGLE_EPS = torch.finfo(torch.float32).eps
SINGLE_TINY = torch.finfo(torch.float32).tiny


def gamma(length, eps):
    product = length * eps
    if product >= 0.25:
        raise ValueError("The stated rounding model needs length * eps < 1/4")
    return product / (1 - product)


def maximum_row_norm(matrix):
    return norm(matrix.double()).max()


def weight_screen(w, b, mode):
    high = ready_matrix(w, torch.float16) if mode != "fp32" else w
    low = None
    adjust = w - high.float()
    if mode == "fp16x3":
        low = ready_matrix(adjust, torch.float16)
        adjust = adjust - low.float()
    return {
        "high": high, "low": low,
        "high_norm": maximum_row_norm(high),
        "low_norm": maximum_row_norm(low) if low is not None else 0,
        "error": maximum_row_norm(adjust),
        "bias_abs": b.double().abs().max() if b is not None else 0,
    }


def fast_dot(x, w):
    if x.device.type == "cpu":
        return linear(x.float(), w.float())
    return low_logits(x, w, None)


def logits_and_scale(x, b, plan, mode):
    x_high = x.to(plan["high"].dtype)
    if mode == "fp32":
        logits = linear(x_high, plan["high"])
    else:
        logits = fast_dot(x_high, plan["high"])
    high_norm = norm(x_high.double())
    x_residual = x - x_high.float()
    low = plan["low"]
    if low is not None:
        x_low = x_residual.to(torch.float16)
        logits.add_(fast_dot(x_low, plan["high"]))
        logits.add_(fast_dot(x_high, low))
        x_residual = x_residual - x_low.float()
        low_norm = norm(x_low.double())
        magnitude = (high_norm + low_norm) * plan["high_norm"] + high_norm * plan["low_norm"]
        # Expansion includes high/high and both cross terms. The missing
        # low/low term and both residual reconstructions increase the radius.
        err = low_norm * plan["low_norm"]
        err += (high_norm + low_norm) * plan["error"]
        err += norm(x_residual.double()) * (plan["high_norm"] + plan["low_norm"] + plan["error"])
    else:
        magnitude = high_norm * plan["high_norm"]
        err = high_norm * plan["error"]
        err += norm(x_residual.double()) * (plan["high_norm"] + plan["error"])
    if b is not None:
        logits.add_(b)
    # FP32 multiplies/accumulation, sum of at most 3 products, and bias add.
    depth = 2 * x.shape[1] + 12
    radius = err + gamma(depth, SINGLE_EPS) * (magnitude + plan["bias_abs"] + 1)
    return logits, radius, magnitude + plan["bias_abs"] + radius


def probability_log_radius(logit_radius, magnitude, classes, eps):
    # Classwise stable softmax with a fixed represented shift. The depth
    # allowance covers even a serial positive reduction. The exponent model
    # and flush-to-zero contribution are stated in the accompanying record.
    return 2 * (logit_radius + 2 * eps * magnitude + 16 * eps) + 2 * gamma(classes + 8, eps)


def label_groups(p, y, vy, q_positive, q_tail, q_at_y):
    """Split out the negative validation label while keeping small tails positive."""
    out = p @ q_positive.T
    same = y[:, None] == vy[None, :]
    py = p.gather(1, y[:, None]).squeeze(1)
    p_tail = p.sum(1) - py
    # Relative error of the subtraction stays bounded when py <= 1/2.
    # For a dominant coincident label, sum its complement directly instead.
    large = torch.where((py > 0.5) & same.any(1))[0]
    if len(large):
        excluded = p[large]
        excluded[torch.arange(len(large), device=p.device), y[large]] = 0
        p_tail[large] = excluded.sum(1)
    joint_label = torch.where(same, p_tail[:, None], p[:, vy]).double() * q_tail
    validation_y = torch.where(same, 0, q_at_y)
    return out, joint_label, validation_y, same


def mask_labels(probabilities, validation_labels):
    positive = probabilities.clone()
    positive[torch.arange(len(positive), device=positive.device), validation_labels] = 0
    return positive, positive.sum(dim=1)


def signed_bounds(groups, log_x, log_v, dot_error):
    overlap, joint_label, validation_at_candidate, same = groups
    overlap_scale = log_x + log_v + dot_error
    label_scale = overlap_scale + torch.where(same, dot_error, 0)
    a_lo = overlap * torch.exp(-overlap_scale)
    a_hi = overlap * torch.exp(overlap_scale)
    b_lo = joint_label * torch.exp(-label_scale)
    b_hi = joint_label * torch.exp(label_scale)
    c_lo = validation_at_candidate * torch.exp(-log_v)
    c_hi = validation_at_candidate * torch.exp(log_v)
    lower = a_lo + torch.where(same, b_lo, -b_hi) - c_hi
    upper = a_hi + torch.where(same, b_hi, -b_lo) - c_lo
    return lower, upper, a_hi + b_hi + c_hi


def full_scores(x, w, bias, y, validation, vy, v, previous=False):
    p = linear(x, w, bias).softmax(1)
    feature = x @ v.T + int(bias is not None)
    q_positive, q_tail = mask_labels(validation, vy)
    a, b, c, same = label_groups(p, y, vy, q_positive, q_tail, validation[:, y].T)
    grouped = feature * (a + torch.where(same, b, -b) - c)
    if not previous:
        return grouped
    residual = validation.clone()
    residual[torch.arange(len(vy), device=vy.device), vy] -= 1
    old = feature * (p @ residual.T - residual[:, y].T)
    return grouped, old, feature

def screen(x, y, v, vy, validation, tau, w, b, w64, b64, plan, mode, chunk, chunk_fp64, repair=True):
    classes, width = w.shape
    x64, v64 = x.double(), v.double()
    anchors = x64 @ v64.T + int(b is not None)
    anchor_error = gamma(2 * width + 8, DOUBLE_EPS) * (norm(x64)[:, None] * norm(v64)[None, :] + 1)

    validation32 = validation.float()
    q_positive, _ = mask_labels(validation32, vy)
    _, q_tail = mask_labels(validation, vy)
    v_magnitude = norm(v64) * plan["full_w_norm"] + plan["bias_abs"]
    v_logit_radius = gamma(2 * width + 8, DOUBLE_EPS) * (v_magnitude + 1)
    lv = probability_log_radius(v_logit_radius, v_magnitude + v_logit_radius, classes, DOUBLE_EPS) + 4 * SINGLE_EPS
    dot_guard = 2 * gamma(2 * classes + 8, SINGLE_EPS)
    absolute = 256 * classes * SINGLE_TINY
    out, complete, lower_seen, upper_seen, valid_seen, sizes = [], [], [], [], [], []

    for start in range(0, len(x), chunk):
        stop = min(start + chunk, len(x))
        row = x[start:stop]
        logits, radius, magnitude = logits_and_scale(row, b, plan, mode)
        log_x = probability_log_radius(radius, magnitude, classes, SINGLE_EPS)[:, None]
        prob = logits.softmax(1)
        x_y = y[start:stop]
        groups = label_groups(prob, x_y, vy, q_positive, q_tail, validation[:, x_y].T)
        a, b0, scale = signed_bounds(groups, log_x, lv, dot_guard)
        same = groups[-1]
        center = anchors[start:stop]
        pad = 5 * anchor_error[start:stop] + center.abs() * absolute + 256 * DOUBLE_EPS * (center.abs() * (1 + scale) + 1)
        left, right = center * a, center * b0
        lower, upper = torch.minimum(left, right) - pad, torch.maximum(left, right) + pad
        valid = (radius[:, None] <= 0.5) & (v_logit_radius <= 0.5)
        valid &= torch.isfinite(lower) & torch.isfinite(upper)
        yes, no = (lower > tau) & valid, (upper <= tau) & valid
        # At the zero cutoff, coincident labels give a positive unscaled
        # residual product for finite logits with at least two classes.
        structural_yes = same & (tau == 0) & (center > anchor_error[start:stop]) & (classes > 1)
        structural_no = same & (tau == 0) & (center < -anchor_error[start:stop]) & (classes > 1)
        yes |= structural_yes
        no |= structural_no
        out.append(yes)
        complete.append(yes | no)
        lower_seen.append(lower)
        upper_seen.append(upper)
        valid_seen.append(valid)
        sizes.append(radius)
    answer = torch.cat(out)
    seen = torch.cat(complete)
    pending = torch.where(~seen.all(1))[0]
    if repair:
        for start in range(0, len(pending), chunk_fp64):
            ix = pending[start:start + chunk_fp64]
            truth = full_scores(x64[ix], w64, b64, y[ix], validation, vy, v64)
            answer[ix] = torch.where(seen[ix], answer[ix], truth > tau)
    return answer, seen, torch.cat(lower_seen), torch.cat(upper_seen), torch.cat(valid_seen), torch.cat(sizes)


@torch.inference_mode()
def main(args):
    device = torch.device(args.device)
    torch.set_num_threads(1)
    torch.set_float32_matmul_precision("highest")
    fp16_modes = {}
    if device.type == "cuda":
        for option in ("allow_fp16_reduced_precision_reduction", "allow_fp16_accumulation"):
            backend = torch.backends.cuda.matmul
            if hasattr(backend, option):
                setattr(backend, option, False)
                fp16_modes[option] = getattr(backend, option)
    w, b, x, y, v, vy = load(args.trace, device)
    w64, b64 = w.double(), b.double() if b is not None else None
    full_norm = maximum_row_norm(w)
    cases = list(read_cutoffs(args.reference, args.queries, args.offsets))
    if not cases:
        raise ValueError("Reference has no matching dense cutoffs")
    work = {m: (lambda mode=m: weight_screen(w, b, mode)) for m in args.modes}
    precompute, plans = profile(device, work, 3)
    for p in plans.values():
        p["full_w_norm"] = full_norm
    print(json.dumps({"kind": "setup", "device": args.device, "torch": torch.__version__,
                      "trace": args.trace.name, "classes": len(w), "width": w.shape[1],
                      "rows": len(x), "pack": precompute, "fp16_backend": fp16_modes}, allow_nan=False), flush=True)
    query_union = sorted({idx for case in cases for idx in case["query_ids"]})
    v_all, vy_all = v[query_union].double(), vy[query_union]
    p_all = linear(v_all, w64, b64).softmax(1)
    reference = [full_scores(xb.double(), w64, b64, yb, p_all, vy_all, v_all, previous=True)
                 for xb, yb in zip(x.split(args.fp64_chunk), y.split(args.fp64_chunk))]
    gold, previous, feature = (torch.cat(series) for series in zip(*reference))
    for case in cases:
        ids = case["query_ids"]
        position = [query_union.index(i) for i in ids]
        v1, vy1, probability = v[ids], vy[ids], p_all[position]
        tau = torch.tensor(case["thresholds"], device=device, dtype=torch.float64)
        score = gold[:, position]
        same_zero = (y[:, None] == vy1) & (tau == 0) & (len(w) > 1)
        expected = torch.where(same_zero, feature[:, position] > 0, score > tau)
        previous_differences = int(((previous[:, position] > tau) != expected).sum())
        for mode, plan in plans.items():
            action = lambda: screen(x, y, v1, vy1, probability, tau, w, b, w64, b64, plan,
                                    mode, args.chunk, args.fp64_chunk)
            only_screen = lambda: screen(x, y, v1, vy1, probability, tau, w, b, w64, b64, plan,
                                         mode, args.chunk, args.fp64_chunk, repair=False)
            timing, result = profile(device, {"repaired": action, "screen": only_screen}, args.repeats)
            answer, seen, lower, upper, valid_cases, radii = result["repaired"]
            bad = answer != expected
            excursions = ((score < lower) | (score > upper)) & valid_cases
            record = {"kind": "result", "mode": mode, "q": case["q"], "offset": case["offset"], "cut": case["cut"],
                      "timing": timing, "accurate_agreement": int(bad.sum()) == 0, "fp64_disagreements": int(bad.sum()),
                      "early_fp64_disagreements": int((bad & seen).sum()), "valid_interval_excursions": int(excursions.sum()),
                      "old_residual_fp64_disagreements": previous_differences,
                      "eligible_pairs": int(valid_cases.sum()),
                      "fallback_rows": int((~seen.all(1)).sum()), "fallback_pairs": int((~seen).sum()),
                      "radius_median": float(radii.median()), "radius_max": float(radii.max()),
                      "accepted": expected.sum(0).tolist()}
            if args.witness is not None:
                candidate, query = args.witness
                if query in ids:
                    j = ids.index(query)
                    record["witness"] = {"candidate": candidate, "query": query, "fp64": float(score[candidate,j]),
                                         "lower": float(lower[candidate,j]), "upper": float(upper[candidate,j]),
                                         "early": bool(seen[candidate,j]), "returned": bool(answer[candidate,j]),
                                 "old_residual_fp64": float(previous[candidate,position[j]])}
            print(json.dumps(record, allow_nan=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cuda")
    parser.add_argument("--modes", nargs="+", choices=["fp32", "fp16", "fp16x3"],
                        default=["fp32", "fp16", "fp16x3"])
    parser.add_argument("--queries", nargs="+", type=int, default=[4, 16])
    parser.add_argument("--offsets", nargs="+", type=int, default=[0, 48])
    parser.add_argument("--chunk", type=int, default=1152)
    parser.add_argument("--fp64-chunk", type=int, default=576)
    parser.add_argument("--witness", type=int, nargs=2, metavar=("CANDIDATE", "QUERY"))
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if min(args.chunk, args.fp64_chunk, args.repeats) < 1:
        parser.error("Chunk sizes and repetitions must be positive")
    main(args)
