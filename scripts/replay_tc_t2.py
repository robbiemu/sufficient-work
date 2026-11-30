#!/usr/bin/env python3
"""Matched frozen-head cutoff benchmarks. Times are synchronized wall milliseconds.

NPZ uses W[C,D], optional b[C], {candidate,validation,tune}_{h,labels}.
A supplied b includes the bias in both the logits and the gradient inner product.
This floating implementation is a replay of real-arithmetic bounds.
"""
import argparse
import json
import math
import statistics
import time

import numpy as np
import torch


def emit(name, **fields):
    print(json.dumps({"event": name, **fields}, allow_nan=False), flush=True)


def exact_oracle():
    """Integer-base-two affine head: every mass and interval endpoint is rational."""
    from fractions import Fraction as F
    weights = [-2, -1, 1, 2, 2, 3, 3, 4, -2, 0]
    biases = [1, 0, -2, 1, -2, -1, 1, 2, 1, -1]
    groups = [range(j, min(j+4, len(weights))) for j in range(0, len(weights), 4)]
    def exps(h):
        return [F(2) ** (h*w+b) for w, b in zip(weights, biases)]
    rows = 0
    certified = dict.fromkeys(["zero", "sign", "geometry", "cached"], 0)
    ties = 0
    for v in [-2, 0, 1, 2]:
        ve = exps(v)
        for label in range(len(weights)):
            u = [e/sum(ve) - int(j == label) for j, e in enumerate(ve)]
            block = groups[label//4]
            tail = [j for j in range(len(u)) if j not in block]
            for x in [-2, -1, 0, 1, 2]:
                h = x*v + 1
                e = exps(x)
                z = sum(e)
                group_bounds = []
                for inds in groups:
                    cw = F(sum(weights[j] for j in inds), len(inds))
                    cb = F(sum(biases[j] for j in inds), len(inds))
                    center = x*cw + cb
                    radius = (abs(x)*max(abs(weights[j]-cw) for j in inds) +
                              max(abs(biases[j]-cb) for j in inds))
                    assert center.denominator == radius.denominator == 1
                    mid = F(2) ** int(center)
                    small = len(inds) * mid
                    large = small * (F(2)**int(radius) + F(2)**-int(radius))/2
                    assert small <= sum(e[j] for j in inds) <= large
                    group_bounds.append((inds, small, large))
                for y in range(len(u)):
                    score = h * (sum(a*b for a, b in zip(e, u))/z - u[y])
                    direct = sum((e[j]/z - int(j == y))*u[j]*(x*v+1)
                                 for j in range(len(u)))
                    assert direct == score
                    for tau in [F(-1, 16), F(0), F(1, 16), score]:
                        rows += 1
                        ties += score == tau
                        w = [h*(a-u[y])-tau for a in u]
                        part = sum(e[j]*w[j] for j in block)
                        mass = sum(e[j] for j in tail)
                        target = (score-tau)*z
                        assert target == sum(a*b for a, b in zip(e, w))
                        actual = target > 0
                        def assess(name, lower, upper, value):
                            assert lower <= value <= upper
                            if lower > 0 or upper <= 0:
                                assert (lower > 0) == actual
                                certified[name] += 1
                        assess("zero", min(w)*z, max(w)*z, target)
                        tmin, tmax = min(w[j] for j in tail), max(w[j] for j in tail)
                        if (part > 0 and tmin >= 0) or (part <= 0 and tmax <= 0):
                            assert (part > 0) == actual
                            certified["sign"] += 1
                        assess("cached", part+mass*tmin, part+mass*tmax, target)
                        lower = upper = part
                        for inds, low_mass, high_mass in group_bounds:
                            if inds == block:
                                continue
                            a, b = min(w[j] for j in inds), max(w[j] for j in inds)
                            lower += min(a*low_mass, a*high_mass)
                            upper += max(b*low_mass, b*high_mass)
                        assess("geometry", lower, upper, target)
    emit("exact_rational", classes=len(weights), blocks=len(groups), cases=rows,
         ties=ties, certified=certified, disagreements=0)


def benchmark(fn, device, repeats):
    def sync():
        if device.type == "cuda":
            torch.cuda.synchronize(device)
    out = fn()
    sync()
    samples = []
    for _ in range(repeats):
        start = time.perf_counter()
        out = fn()
        sync()
        samples.append((time.perf_counter() - start) * 1000)
    return out, round(statistics.median(samples), 4)


def inputs(args, device):
    if args.trace:
        with np.load(args.trace, allow_pickle=False) as archive:
            def get(name, n=None):
                arr = archive[name]
                return torch.as_tensor(arr[:n], device=device)
            w = get("W").float()
            b = get("b").float() if "b" in archive else None
            x = get("candidate_h", args.candidates).float()
            y = get("candidate_labels", args.candidates).long()
            v = get("validation_h", args.queries).float()
            vy = get("validation_labels", args.queries).long()
            tune = None
            if args.keep_frac is not None:
                tune = (get("tune_h", args.tune).float(), get("tune_labels", args.tune).long())
    else:
        gen = torch.Generator().manual_seed(7341)
        def rand(n, d):
            return torch.randn(n, d, generator=gen)
        w = rand(args.classes, args.dim) / math.sqrt(args.dim)
        b = rand(1, args.classes).flatten() * 0.1
        def batch(n):
            h = rand(n, args.dim)
            labels = torch.randint(args.classes, (n,), generator=gen)
            return h.to(device), labels.to(device)
        x, y = batch(args.candidates)
        v, vy = batch(args.queries)
        tune = batch(args.tune) if args.keep_frac is not None else None
        w, b = w.to(device), b.to(device)
    if w.ndim != 2 or min(w.shape) == 0 or w.shape[0] < 2:
        raise ValueError("need a head matrix with at least two classes")
    if b is not None and b.shape != (len(w),):
        raise ValueError("invalid head bias")
    for a, labels in [(x, y), (v, vy)] + ([] if tune is None else [tune]):
        if a.ndim != 2 or len(a) == 0 or a.shape[1] != w.shape[1] or labels.shape != (len(a),):
            raise ValueError("invalid hidden states or labels")
        if labels.min().item() < 0 or labels.max().item() >= len(w):
            raise ValueError("label outside head vocabulary")
    return w, b, x, y, v, vy, tune


def logits(x, w, b):
    return torch.nn.functional.linear(x, w, b)


def query(v, vy, w, b):
    u = logits(v, w, b).softmax(dim=1)
    u[torch.arange(len(v), device=v.device), vy] -= 1
    return u


def scores(prob, hdot, u, labels):
    return hdot * (prob @ u.T - u[:, labels].T)


def geometry(w, b, k):
    """Head-only metadata, built once; full groups and a possible shorter final group."""
    means, radii, offsets, spreads = [], [], [], []
    def slab(m, bb):
        center = m.mean(dim=1)
        means.append(center)
        radii.append(torch.linalg.vector_norm(m-center[:, None, :], dim=2).amax(dim=1))
        if bb is not None:
            origin = bb.mean(dim=1)
            offsets.append(origin)
            spreads.append((bb-origin[:, None]).abs().amax(dim=1))
    full = len(w) // k * k
    # Keep the transient centered-weight slab near 16 MiB for large heads.
    step = k * max(1, (1 << 22) // (k * w.shape[1]))
    for start in range(0, full, step):
        stop = min(full, start+step)
        slab(w[start:stop].reshape(-1, k, w.shape[1]),
             None if b is None else b[start:stop].reshape(-1, k))
    if full < len(w):
        slab(w[full:].unsqueeze(0), None if b is None else b[full:].unsqueeze(0))
    return (torch.cat(means), torch.cat(radii), torch.cat(offsets) if offsets else None,
            torch.cat(spreads) if spreads else None)


def make_plans(u, labels, k, mode):
    plans = []
    for coeff, label in zip(u, labels):
        start = label // k * k
        end = min(start + k, len(coeff))
        plan = {"start": start, "end": end, "umin": coeff.min(), "umax": coeff.max()}
        if mode != "zero":
            tail = torch.cat((coeff[:start], coeff[end:]))
            plan.update(tmin=tail.min(), tmax=tail.max())
        if mode == "geometry":
            # Pad with the final class only for min/max; keep the true group sizes.
            pad = -len(coeff) % k
            aligned = torch.cat((coeff, coeff[-1:].expand(pad))) if pad else coeff
            blocks = aligned.reshape(-1, k)
            sizes = coeff.new_full((len(blocks),), k)
            sizes[-1] -= pad
            sizes[start // k] = 0
            plan.update(mins=blocks.amin(dim=1), maxs=blocks.amax(dim=1), sizes=sizes)
        plans.append(plan)
    return plans


def flags(lo, hi, scale):
    # A numerical guard, not an outward rounding proof. Nonfinite bounds abstain.
    margin = torch.finfo(lo.dtype).eps * 64 * scale + torch.finfo(lo.dtype).tiny
    finite = torch.isfinite(lo) & torch.isfinite(hi) & torch.isfinite(margin)
    return (lo > margin) & finite, (hi < -margin) & finite


def endpoints(h, a, b, shift):
    left, right = h * a - shift, h * b - shift
    return torch.minimum(left, right), torch.maximum(left, right)


def block_stage(mode, w, b, xx, h, cy, tau, coeff, plan, cache, geom):
    a, z = plan["start"], plan["end"]
    known = logits(xx, w[a:z], None if b is None else b[a:z])
    shift = h * cy + tau
    lo, hi = endpoints(h, plan["tmin"], plan["tmax"], shift)
    if mode == "cached":
        p = (known - cache[:, None]).exp()
        known_dot = p @ coeff[a:z]
        residual = 1 - p.sum(dim=1)
        # Score differences after subtracting tau. Reorder across signs of H.
        lower, upper = endpoints(h, known_dot + residual * plan["tmin"],
                                 known_dot + residual * plan["tmax"], shift)
        scale = h.abs() * (known_dot.abs() + cy.abs() + residual.abs() *
                           torch.maximum(plan["tmin"].abs(), plan["tmax"].abs())) + tau.abs()
        yes, no = flags(lower, upper, scale)
        return yes & (residual >= 0), no & (residual >= 0)

    offset = known.amax(dim=1)
    if mode == "geometry":
        means, radii, bias, spread = geom
        center = logits(xx, means, bias)
        rad = torch.linalg.vector_norm(xx, dim=1)[:, None] * radii
        if spread is not None:
            rad = rad + spread
        # log cosh(r); symmetric secant bounds mean(exp(delta)) when mean(delta)=0.
        upper_mass_log = center + torch.logaddexp(rad, -rad) - math.log(2)
        upper_mass_log[:, plan["group"]] = -torch.inf
        offset = torch.maximum(offset, upper_mass_log.amax(dim=1))
    masses = (known - offset[:, None]).exp()
    observed_w = h[:, None] * coeff[a:z] - shift[:, None]
    partial = (masses * observed_w).sum(dim=1)
    scale = (masses * (h.abs()[:, None] * coeff[a:z].abs() + shift.abs()[:, None])).sum(dim=1)
    if mode == "sign":
        yes, no = flags(partial, partial, scale)
        sign_margin = 64 * torch.finfo(lo.dtype).eps * (shift.abs() + h.abs() *
                        torch.maximum(plan["tmin"].abs(), plan["tmax"].abs()))
        return yes & (lo > sign_margin), no & (hi < -sign_margin)

    center[:, plan["group"]] = -torch.inf
    small = (center - offset[:, None]).exp() * plan["sizes"]
    large = (upper_mass_log - offset[:, None]).exp() * plan["sizes"]
    lower_w, upper_w = endpoints(h[:, None], plan["mins"], plan["maxs"], shift[:, None])
    lb = torch.where(lower_w >= 0, small, large) * lower_w
    ub = torch.where(upper_w <= 0, small, large) * upper_w
    scale = scale + (large * (h.abs()[:, None] * torch.maximum(
        plan["mins"].abs(), plan["maxs"].abs()) + shift.abs()[:, None])).sum(dim=1)
    return flags(partial + lb.sum(dim=1), partial + ub.sum(dim=1), scale)


def screen(mode, w, b, x, y, v, u, tau, plans, logz, geom):
    q = len(v)
    hd = x @ v.T + int(b is not None)
    result = torch.zeros((len(x), q), dtype=torch.bool, device=x.device)
    pending = torch.zeros_like(result)
    block_rows = 0
    metadata_evals = 0
    after_zero = []
    for j, (coeff, plan) in enumerate(zip(u, plans)):
        h, cy = hd[:, j], coeff[y]
        shift = h * cy + tau[j]
        lo, hi = endpoints(h, plan["umin"], plan["umax"], shift)
        yes, no = flags(lo, hi, h.abs() * (torch.maximum(plan["umin"].abs(),
                           plan["umax"].abs()) + cy.abs()) + tau[j].abs())
        result[:, j] = yes
        ids = torch.where(~(yes | no))[0]
        after_zero.append(len(ids))
        if mode == "zero" or len(ids) == 0:
            pending[ids, j] = True
            continue
        block_rows += len(ids) * (plan["end"] - plan["start"])
        metadata_evals += len(ids) * (len(geom[0]) if mode == "geometry" else 0)
        yes, no = block_stage(mode, w, b, x[ids], h[ids], cy[ids], tau[j],
                              coeff, plan, None if logz is None else logz[ids], geom)
        result[ids, j] = yes
        pending[ids, j] = ~(yes | no)
    # One full GEMM on the union, sharing exact-formula fallback across directions.
    ids = torch.where(pending.any(dim=1))[0]
    if len(ids):
        pr = logits(x[ids], w, b).softmax(dim=1)
        dense = scores(pr, hd[ids], u, y[ids]) > tau
        result[ids] = torch.where(pending[ids], dense, result[ids])
    return result, pending, block_rows, metadata_evals, len(ids), after_zero


@torch.inference_mode()
def run(args):
    device = torch.device(args.device)
    if device.type == "cuda":
        torch.backends.cuda.matmul.allow_tf32 = False
    w, b, x, y, v, vy, tune = inputs(args, device)
    n, d, c, q = len(x), w.shape[1], len(w), len(v)
    k = min(args.block, c-1)
    groups = math.ceil(c/k)
    emit("setup", device=str(device), hardware=(torch.cuda.get_device_name(device)
         if device.type == "cuda" else "CPU"), torch=torch.__version__, candidates=n,
         classes=c, dim=d, queries=q, block=k, groups=groups, bias=b is not None,
         trace=args.trace, repetitions=args.repeats, dtype="float32", tf32=False)
    def timed(fn):
        return benchmark(fn, device, args.repeats)
    u, val_ms = timed(lambda: query(v, vy, w, b))
    tau = x.new_full((q,), args.tau)
    tune_ms = 0
    if tune is not None:
        tx, ty = tune
        def cutoffs():
            pr = logits(tx, w, b).softmax(dim=1)
            h = tx @ v.T + int(b is not None)
            return torch.quantile(scores(pr, h, u, ty), 1-args.keep_frac, dim=0)
        tau, tune_ms = timed(cutoffs)
    def contract(p):
        return scores(p, x @ v.T + int(b is not None), u, y) > tau
    def dense():
        return contract(logits(x, w, b).softmax(dim=1))
    ref, dense_ms = timed(dense)
    table, pr_ms = timed(lambda: logits(x, w, b).softmax(dim=1))
    _, shared_ms = timed(lambda: contract(table))
    del table
    logz, z_ms = timed(lambda: logits(x, w, b).logsumexp(dim=1))
    def dense_z():
        return contract((logits(x, w, b) - logz[:, None]).exp())
    dense_cached, dense_z_ms = timed(dense_z)
    count = min(n, args.audit_candidates)
    # Independent higher-precision check includes validation logits and H; taus held fixed.
    w64, b64 = w.double(), None if b is None else b.double()
    u64 = query(v.double(), vy, w64, b64)
    oracle = []
    for a in range(0, count, 32):
        xx = x[a:min(a+32, count)].double()
        pr = logits(xx, w64, b64).softmax(dim=1)
        oracle.append(scores(pr, xx @ v.double().T + int(b is not None), u64,
                             y[a:a+len(xx)]) > tau.double())
    ref64 = torch.cat(oracle)
    del w64, b64, u64
    emit("dense", validation_head_ms=val_ms, tuning_ms=tune_ms, thresholds=tau.tolist(),
         accepted=ref.sum(dim=0).tolist(), dense_shared_ms=dense_ms,
         probability_table_build_ms=pr_ms, resident_probability_contract_ms=shared_ms,
         probability_table_bytes=4*n*c, logz_build_ms=z_ms, logz_bytes=4*n,
         dense_from_resident_logz_ms=dense_z_ms,
         dense_from_resident_logz_disagreements=(ref!=dense_cached).sum().item(),
         candidate_head_row_evals=n*c, validation_head_row_evals=q*c,
         audited_fp64_pairs=count*q, dense_fp64_disagreements=(ref[:count]!=ref64).sum().item())
    geom, geom_ms = timed(lambda: geometry(w, b, k))
    geom_bytes = sum(t.numel()*t.element_size() for t in geom if t is not None)
    for mode in ("zero", "sign", "geometry", "cached"):
        def prepare():
            # Device-to-host label read selects contiguous ranges for PyTorch indexing.
            plans = make_plans(u, vy.tolist(), k, mode)
            for p in plans:
                p["group"] = p["start"] // k
            return plans
        plans, plan_ms = timed(prepare)
        def evaluate():
            return screen(mode, w, b, x, y, v, u, tau, plans,
                          logz if mode == "cached" else None, geom if mode == "geometry" else None)
        (dec, pending, reads, met, union, unzero), screen_ms = timed(evaluate)
        emit("screen", mode=mode, head_preprocess_ms=geom_ms if mode=="geometry" else 0,
             head_metadata_bytes=geom_bytes if mode=="geometry" else 0, query_plan_ms=plan_ms,
             query_plan_scalar_bytes=sum(t.numel()*t.element_size() for p in plans
                                         for t in p.values() if isinstance(t, torch.Tensor)),
             screen_with_fallback_ms=screen_ms,
             with_setup_includes="screen/fallback + query plan + geometry build or logZ build; common validation/tuning reported separately",
             with_setup_ms=round(screen_ms+plan_ms+(geom_ms if mode=="geometry" else 0)
                                 +(z_ms if mode=="cached" else 0), 4),
             after_zero_per_query=unzero, fallback_pairs=pending.sum().item(),
             fallback_per_query=pending.sum(dim=0).tolist(), fallback_union_candidates=union,
             evaluated_partial_head_rows=reads, evaluated_fallback_head_rows=union*c,
             evaluated_geometry_centers=met,
             # Logical operands without cache/broadcast discounts; not DRAM counters.
             logical_candidate_head_weight_bytes=4*(reads+union*c)*d,
             logical_partial_query_coefficients=reads,
             logical_geometry_metadata_bytes=(4*met*(d+4+2*int(b is not None))),
             # Per used group: center[d], radius, optional bias mean/spread, two extrema, size.
             logical_cache_normalizer_reads=sum(unzero) if mode=="cached" else 0,
             cache_build_candidate_head_rows=n*c if mode=="cached" else 0,
             fallback_probability_coeff_products=union*c*q,
             dense_probability_coeff_products=n*c*q,
             head_row_evals_excluding_cache_build=reads+union*c,
             disagreements_dense=(dec!=ref).sum().item(),
             disagreements_fp64_audit=(dec[:count]!=ref64).sum().item())


    mismatch = torch.nonzero(ref != dense_cached)
    if len(mismatch):
        full_logits = logits(x, w, b)
        hd = x @ v.T + int(b is not None)
        fused = scores(full_logits.softmax(dim=1), hd, u, y)
        rebuilt = scores((full_logits - logz[:, None]).exp(), hd, u, y)
        candidate, direction = mismatch.T
        w64, b64 = w.double(), None if b is None else b.double()
        u64 = query(v.double(), vy, w64, b64)
        xx = x[candidate].double()
        fp64 = scores(
            logits(xx, w64, b64).softmax(dim=1),
            xx @ v.double().T + int(b is not None),
            u64,
            y[candidate],
        )
        for row, (i, j) in enumerate(mismatch.tolist()):
            emit("cached_logz_disagreement", candidate=i, query=j, threshold=tau[j].item(),
                 fused_score=fused[i, j].item(), rebuilt_score=rebuilt[i, j].item(),
                 fp64_score=fp64[row, direction[row]].item())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trace")
    p.add_argument("--exact-oracle", action="store_true", help="run the rational endpoint audit only")
    p.add_argument("--device", default="cpu")
    p.add_argument("--candidates", type=int, default=128)
    p.add_argument("--queries", type=int, default=2)
    p.add_argument("--tune", type=int, default=128)
    p.add_argument("--classes", type=int, default=2048)
    p.add_argument("--dim", type=int, default=64)
    p.add_argument("--block", type=int, default=128)
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("--audit-candidates", type=int, default=64)
    cuts = p.add_mutually_exclusive_group()
    cuts.add_argument("--tau", type=float, default=0.0)
    cuts.add_argument("--keep-frac", type=float)
    a = p.parse_args()
    if min(a.candidates, a.queries, a.tune, a.dim, a.block, a.repeats, a.audit_candidates) < 1 or a.classes < 2:
        p.error("all counts must be positive; at least two classes are required")
    if a.keep_frac is not None and not 0 < a.keep_frac < 1:
        p.error("keep-frac must be between zero and one")
    if a.exact_oracle:
        exact_oracle()
    else:
        run(a)
