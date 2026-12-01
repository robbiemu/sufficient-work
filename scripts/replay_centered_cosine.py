"""Test the all-set projected alignment certificate on the pinned digits checkpoint panel."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import torch

from centered_bounds import all_set_bounds, supports
import replay_tc_t_cosine_staged as cosine
import replay_tc_t_full_topk as topk
import replay_tc_t3 as t3


def panel_data(data, name):
    x, y = data
    if name == "all":
        return data
    if name == "first16":
        return x[:16], y[:16]
    label = {"class0": 0, "class7": 7}[name]
    return x[y == label], y[y == label]


def analytic_layers(model, data):
    """Store per-layer activations and cotangents for the untimed audit, never row Grams."""
    weights, _ = model
    x, y = data
    logits, activations = topk.logits_and_inputs(model, x)
    delta = cosine.cross_entropy_residual(logits, y)
    layers = []
    for l in reversed(range(len(weights))):
        acts = activations[l]
        aug = torch.cat((acts, torch.ones_like(acts[:, :1])), 1)
        square = (aug * aug).sum(1) * (delta * delta).sum(1)
        layers.append((aug, delta, square))
        if l:
            delta = (delta @ weights[l]) * (acts > 0)
    return list(reversed(layers))


def centroid(aug, delta, ids=None):
    if ids is not None:
        aug, delta = aug[ids], delta[ids]
    return delta.T @ aug / len(aug)


def contractions(aug, delta, matrix):
    return ((aug @ matrix.T) * delta).sum(1)


def intervals_for_direction(model, pool, validation, layers, gains):
    direction, norm = cosine.validation_direction(model, validation)
    if not float(norm):
        raise ValueError("Zero validation direction")
    dw, db = direction
    mats = [torch.cat((w, b[:, None]), 1) for w, b in zip(dw, db)]
    jvp = cosine.forward_jvp(model, direction, pool).dots
    head_dot = contractions(*layers[-1][:2], mats[-1])
    full_sq = sum(layer[2] for layer in layers)
    full_score = cosine.cosine_score(jvp, full_sq)
    head_score = cosine.cosine_score(head_dot, layers[-1][2])
    seen_sq, seen_dot = torch.zeros_like(jvp), torch.zeros_like(jvp)
    tail_factor, projection_beta, raw_beta = ([torch.zeros_like(jvp)], [torch.zeros_like(jvp)], [0.])
    read_dots = [contractions(aug, delta, mat) for (aug, delta, _), mat in zip(layers, mats)]
    all_dot = sum(read_dots)
    magnitude = torch.stack([v.abs() for v in read_dots]).sum(0)
    if bool(((all_dot - jvp).abs() > 2e-11 * (magnitude + jvp.abs()) +
             torch.finfo(jvp.dtype).tiny).any()):
        raise ArithmeticError("JVP and adjoint contraction disagree")
    for l, (aug, _, _) in enumerate(layers[:-1]):
        injection = aug @ mats[l].T
        mask = layers[l + 1][0][:, :-1] > 0
        local = (injection * mask).square().sum(1) / aug.square().sum(1)
        projection_beta.append(projection_beta[-1] + local)
        raw_beta.append(raw_beta[-1] + float(mats[l].square().sum()))
        tail_factor.append((tail_factor[-1] + aug.square().sum(1)) * gains[l + 1])
    stages = []
    for l in reversed(range(1, len(layers))):
        aug, delta, block_sq = layers[l]
        seen_dot = seen_dot + read_dots[l]
        seen_sq = seen_sq + block_sq
        residual_dot = jvp - seen_dot
        upper_sq = seen_sq + delta.square().sum(1) * tail_factor[l]
        # The original checkpoint computations are FP64. Pad the radius for roundoff
        # and explicitly check against the independently accumulated full norms.
        upper_sq = upper_sq * (1 + 5e-12)
        if bool((upper_sq + full_sq * 1e-12 < full_sq).any()):
            raise ArithmeticError("Operator-norm ceiling missed a true row norm")
        if raw_beta[l]:
            coordinate = residual_dot / raw_beta[l] ** .5
        else:
            if bool((residual_dot.abs() > 2e-11 * (magnitude + jvp.abs())).any()):
                raise ArithmeticError("Nonzero dot in a zero validation prefix")
            coordinate = torch.zeros_like(residual_dot)
        p_squared = seen_sq + coordinate.square()
        residual_cap = (upper_sq - p_squared).clamp_min(0).sqrt()
        safe_dot = (residual_dot.abs() - 2e-11 * (magnitude + jvp.abs())).clamp_min(0)
        eff = projection_beta[l]
        projected_floor = seen_sq + torch.where(eff > 0, safe_dot.square() /
                                                eff.clamp_min(torch.finfo(eff.dtype).tiny), 0.)
        if bool((projected_floor > full_sq * (1 + 2e-11)).any()):
            raise ArithmeticError("Projected lower norm exceeded verification norm")
        lower, upper = cosine.score_bounds(jvp, projected_floor, upper_sq, 1e-10)
        if bool(((lower > full_score) | (upper < full_score)).any()):
            raise ArithmeticError("Interval missed an exact fixture cosine")
        stages.append((l, lower.tolist(), upper.tolist(), residual_cap.tolist(), coordinate, p_squared))
    return stages, head_score, full_score


def competing_sets(lower, upper, proposed):
    n = len(lower)
    out = set(range(n)) - proposed
    lo = [(v, -i) for i, v in enumerate(lower)]
    hi = [(v, -i) for i, v in enumerate(upper)]
    always = min(lo[i] for i in proposed) > max(hi[i] for i in out)
    possible = min(hi[i] for i in proposed) > max(lo[i] for i in out)
    return always, possible


def baseline_dot(lower, upper, selected, s2, dots, radii):
    n, k = len(lower), len(selected)
    v, u = 1 / n, 1 / k - 1 / n
    rad_pool, rad_selected = sum(radii), sum(radii[i] for i in selected)
    cap_s = v * rad_pool + (u - v) * rad_selected
    base = sum(dots[i] for i in selected)
    objectives = ([-e for e in dots], [(u - v) * r for r in radii])
    vals = [s2 - (base + neg_sum) / k - cap_s * (v * rad_pool + cap_f)
            for _, (neg_sum, cap_f) in supports(lower, upper, k, objectives)]
    return min(vals)


def analyze_sets(layers, stages, head_scores, full_scores, k):
    selected_ids = topk.top_index(head_scores, k)
    full_ids = topk.top_index(full_scores, k)
    selected, full = set(selected_ids.tolist()), set(full_ids.tolist())
    n = len(head_scores)
    s_center, f_center, approx_mean, dot_parts = [], [], [], []
    full_dot = full_ss = full_ff = 0.
    for aug, delta, _ in layers:
        mean = centroid(aug, delta)
        head_mean = centroid(aug, delta, selected_ids)
        exact_mean = centroid(aug, delta, full_ids)
        s, f = head_mean - mean, exact_mean - mean
        full_dot += float((s * f).sum())
        full_ss += float(s.square().sum())
        full_ff += float(f.square().sum())
        s_center.append(s)
        f_center.append(f)
        approx_mean.append(head_mean)
        dot_parts.append((contractions(aug, delta, s), contractions(aug, delta, head_mean)))
    if full_ss <= 0 or full_ff <= 0:
        raise ValueError("Undefined centered update in fixture")
    true_cos = full_dot / (full_ss * full_ff) ** .5
    rows = []
    for l, lower, upper, radii, scalar, p_squared in stages:
        b_scalar, pool_scalar = scalar[selected_ids].mean(), scalar.mean()
        s_scalar = b_scalar - pool_scalar
        s2 = float(s_scalar.square() + sum(matrix.square().sum() for matrix in s_center[l:]))
        b2 = b_scalar.square() + sum(matrix.square().sum() for matrix in approx_mean[l:])
        e = scalar * s_scalar + sum(x[0] for x in dot_parts[l:])
        dot_b = scalar * b_scalar + sum(x[1] for x in dot_parts[l:])
        distance = (p_squared + b2 - 2 * dot_b).clamp_min(0).sqrt()
        dots = e.tolist()
        lb, cb, families = all_set_bounds(lower, upper, selected, s2, dots, radii, distance.tolist())
        naive = baseline_dot(lower, upper, selected, s2, dots, radii)
        if max(lb, naive) > full_dot + 2e-9 * max(1., abs(full_dot), full_ss, full_ff):
            raise ArithmeticError("Centered dot bound missed exact selected-set aggregate")
        if cb > true_cos + 2e-8:
            raise ArithmeticError("Centered cosine bound missed exact selected-set aggregate")
        head_always, head_possible = competing_sets(lower, upper, selected)
        full_forced, _ = competing_sets(lower, upper, full)
        rows.append(dict(k=k, pool=n, exact_suffix_blocks=len(layers) - l, thresholds=families,
                         head_full_same=selected == full, overlap=len(selected & full),
                         robust_head_same=head_always, robust_head_possible=head_possible,
                         full_set_determined=full_forced, actual_centered_cos=true_cos,
                         actual_centered_dot=full_dot, projected_s_squared=s2, dot_lower=lb,
                         cosine_lower=cb if cb > 0 else None,
                         separate_centered_ball_dot_lower=naive,
                         projected_sign=lb > 1e-10 * max(s2, abs(lb), 1e-300),
                         separate_ball_sign=naive > 1e-10 * max(s2, abs(naive), 1e-300)))
    return rows


def summarize(records):
    out = {}
    for depth in sorted({r["exact_suffix_blocks"] for r in records}):
        sub = [r for r in records if r["exact_suffix_blocks"] == depth]
        ambiguous = [r for r in sub if not r["full_set_determined"]]
        certified = [r for r in ambiguous if r["projected_sign"]]
        different = [r for r in certified if not r["head_full_same"]]
        out[str(depth)] = dict(cells=len(sub), ambiguous_full_set=len(ambiguous),
                               sign_certified_ambiguous=len(certified),
                               sign_certified_ambiguous_different_head=len(different),
                               separate_ball_sign_ambiguous=sum(r["separate_ball_sign"] for r in ambiguous),
                               min_cosine_lower_certified_ambiguous=min(
                                   (r["cosine_lower"] for r in certified), default=None),
                               by_k_certified_ambiguous=dict(Counter(r["k"] for r in certified)))
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--digits", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--fixtures", nargs="+", default=["digits19", "digits37", "digits83"])
    p.add_argument("--panels", nargs="+", choices=["all", "first16", "class0", "class7"],
                   default=["all", "first16", "class0", "class7"])
    p.add_argument("--ks", type=int, nargs="+", default=[1, 5, 16, 64])
    p.add_argument("--device", choices=["cpu", "cuda"], default="cpu")
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    if sha256(args.digits.read_bytes()).hexdigest() != t3.DIGITS_SHA256:
        raise ValueError("Unexpected digits archive")
    torch.set_num_threads(args.threads)
    device, dtype = torch.device(args.device), torch.float64
    report = dict(replay="untimed FP64 collected-suffix information audit",
                  target="centered head-cosine and full-cosine selected set updates",
                  source_hash=t3.DIGITS_SHA256, torch_version=str(torch.__version__),
                  fixtures={}, records=[])
    for fixture in cosine.fixture_list(args.digits, args.fixtures):
        name = f"digits{fixture.details['seed']}" if "width" not in fixture.details else fixture.name
        model = cosine.moved_model(fixture, device, dtype)
        pool = cosine.moved(fixture.pool, device, dtype)
        val = cosine.moved(fixture.validation, device, dtype)
        with torch.inference_mode():
            layers = analytic_layers(model, pool)
            gains = cosine.operator_bound_squares(model[0])
            report["fixtures"][name] = dict(sha256=cosine.checkpoint_hash(fixture),
                                           layer_shapes=[list(w.shape) for w in model[0]])
            for panel in args.panels:
                stages, head, full = intervals_for_direction(model, pool, panel_data(val, panel), layers, gains)
                for k in args.ks:
                    for row in analyze_sets(layers, stages, head, full, k):
                        report["records"].append(dict(fixture=name, panel=panel, **row))
                print(f"{name} {panel}: {len(report['records'])} audited cells", flush=True)
                report["summary"] = summarize(report["records"])
                args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
