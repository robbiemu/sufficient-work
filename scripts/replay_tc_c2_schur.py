#!/usr/bin/env python3
"""Signed Schur residual screen for fixed-grid, fixed-order damped rounding.

All scalar and matrix operations use float64. Certificates are exact-real
theorems. The floating-point guard is empirical and dense agreement is audited.
"""
import argparse
import json
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
import torch


def round_code(x):
    return torch.round(x).clamp(-3, 3).to(torch.int8)


def cell_margin(x, q):
    q = q.to(x.dtype)
    inf = torch.full_like(x, torch.inf)
    return torch.minimum(torch.where(q == -3, inf, x - q + .5),
                         torch.where(q == 3, inf, q - x + .5))


def right_solve_upper_factor(a, lower):
    return torch.linalg.solve_triangular(lower, a.T, upper=False).T


def make_plan(x, lam, rank, block, pilot):
    n, d = x.shape
    if not 0 <= rank <= min(n, d):
        raise ValueError("rank exceeds sample count or feature width")
    if rank == 0:
        y, t = x[:0], x
        g = x[:0]
        root = x.new_ones(d)
    else:
        if pilot == "coordinates":
            y, e = x[:rank], x[rank:]
        else:
            # A fixed evenly spaced pilot. A rank-deficient pilot still yields
            # an orthonormal completion in exact QR and a valid projector.
            idx = torch.arange(rank, device=x.device) * d // rank
            q = torch.linalg.qr(x[:, idx], mode="reduced").Q
            y = q.T @ x
            e = x - q @ y
        jinv = torch.eye(rank, device=x.device, dtype=x.dtype) / lam
        cross = x.new_zeros(e.shape[0], rank)
        t = torch.empty_like(e)
        g = torch.empty_like(y)
        root = x.new_empty(d)
        for end in range(d, 0, -block):
            start = max(0, end - block)
            yb = y[:, start:end].flip((1,))
            eb = e[:, start:end].flip((1,))
            jy = jinv @ yb
            mat = yb.T @ jy
            mat.diagonal().add_(1)
            chol = torch.linalg.cholesky(mat)
            cols = right_solve_upper_factor(jy, chol)
            residual = right_solve_upper_factor(eb - cross @ jy, chol)
            sqrt_d = chol.diagonal()
            root[start:end] = sqrt_d.flip((0,))
            g[:, start:end] = (cols * sqrt_d).flip((1,))
            t[:, start:end] = residual.flip((1,))
            cross = cross + eb @ yb.T
            jinv = jinv - cols @ cols.T
    norm2 = t.square().sum(0)
    # Future trace excluding the current innovation, accumulated affirmatively.
    beta = torch.cat((norm2[1:].flip((0,)).cumsum(0).flip((0,)), norm2.new_zeros(1)))
    return y, g, t, root, norm2, beta, n - rank


def correction_interval(t, root, a, beta, b, lam, complement_dim):
    dot = b @ t
    if complement_dim <= 1:
        # In dimension one the exact-trace constraint determines the future Gram.
        return dot / (root * (lam + a + beta)), torch.zeros_like(dot)
    base = lam + a
    lo = 1 / (base + beta)
    hi = 1 / base
    mid = .5 * (lo + hi) * dot / root
    delta_par = beta / (base * (base + beta))
    delta_perp = beta / (lam * (lam + beta))
    # Form the perpendicular vector directly to avoid cancellation in ||b||²-dot²/a.
    along = dot / torch.where(a > 0, a, torch.ones_like(a))
    perp = b - along[:, None] * t
    rad2 = (delta_par * dot).square() + a * delta_par * delta_perp * perp.square().sum(1)
    return mid, .5 * rad2.clamp_min(0).sqrt() / root


def screen(plan, w, lam, energy):
    y, g, t, root, a, beta, complement_dim = plan
    m, d = w.shape
    h = w.new_zeros(m, len(y))
    b = w.new_zeros(m, len(t))
    out = torch.zeros_like(w, dtype=torch.int8)
    prefix = torch.full((m,), d, dtype=torch.int64, device=w.device)
    guard_factor = 1e-11 + 256 * torch.finfo(w.dtype).eps * (d + len(t)) * (1 + energy / lam)
    for j in range(d):
        alpha = h @ y[:, j] if len(y) else w.new_zeros(m)
        if j == 0:
            q = round_code(w[:, j])
        else:
            mid, rad = correction_interval(t[:, j], root[j], a[j], beta[j], b, lam, complement_dim)
            center = w[:, j] - alpha - mid
            q = round_code(center)
            bound = b.norm(dim=1) * a[j].sqrt() / (lam * root[j])
            guard = guard_factor * (1 + center.abs() + alpha.abs() + bound + rad)
            safe = torch.isfinite(center + rad + guard) & (cell_margin(center, q) > rad + guard)
            prefix[(prefix == d) & ~safe] = j
            if (prefix < d).all().item():
                break
        out[:, j] = q
        innovation = q.to(w.dtype) - w[:, j] + alpha
        if len(y):
            h = h + innovation[:, None] * g[:, j]
        b = b + (root[j] * innovation)[:, None] * t[:, j]
    return out, prefix


def adjacent_plan(x, lam):
    """Precompute projected carries and signed intervals for consecutive columns."""
    n, d = x.shape
    squares = x.square().sum(0)
    safe_sq = torch.where(squares > 0, squares, torch.ones_like(squares))
    cross = torch.cat((x.new_zeros(1), (x[:, :-1] * x[:, 1:]).sum(0)))
    theta = cross / safe_sq
    # Subtract the projection directly. The scalar difference of squared norms
    # can lose an entire square root of precision on almost collinear columns.
    perpendicular = torch.cat((x.new_zeros(1),
                               (x[:, :-1] - x[:, 1:] * theta[1:]).norm(dim=0)))
    beta = torch.cat((squares[1:].flip((0,)).cumsum(0).flip((0,)), x.new_zeros(1)))
    base = lam + squares
    lo = 1 / (base + beta)
    hi = 1 / base
    if n == 1:
        center = cross * lo
        radius = torch.zeros_like(center)
    else:
        center = .5 * (lo + hi) * cross
        delta_par = beta / (base * (base + beta))
        delta_perp = beta / (lam * (lam + beta))
        radius = .5 * ((delta_par * cross).square() +
                       squares * delta_par * delta_perp * perpendicular.square()).sqrt()
    # lam ||M^-1 t||² <= l(1-l), l=t^T M^-1 t in [square*lo,square*hi].
    leverage = torch.maximum(squares*lo, torch.minimum(squares*hi, torch.full_like(squares,.5)))
    gain = (leverage*(1-leverage).clamp_min(0)/lam).sqrt()
    return theta, perpendicular, center, radius, gain


def adjacent_screen(plan, w, sample_count):
    theta, perpendicular, center_factor, radius_factor, gain = plan
    m,d = w.shape
    carry = w.new_zeros(m)
    remainder = w.new_zeros(m)
    prefix = torch.full((m,), d, dtype=torch.int64, device=w.device)
    out = torch.zeros_like(w, dtype=torch.int8)
    # Local heuristic pad in grid units for FP64 dot products, trace sums and
    # scalar carries. This is measured against dense codes, not directed rounding.
    guard_factor = 1e-12 + 64 * torch.finfo(w.dtype).eps * (sample_count+d)
    for j in range(d):
        if j == 0:
            q = round_code(w[:, j])
        else:
            correction = carry * center_factor[j]
            center = w[:, j] - correction
            radius = carry.abs()*radius_factor[j] + gain[j]*remainder
            q = round_code(center)
            guard = guard_factor * (1 + w[:, j].abs() + correction.abs() + radius)
            safe = torch.isfinite(center + radius + guard) & (cell_margin(center,q) > radius+guard)
            prefix[(prefix == d) & ~safe] = j
            if (prefix < d).all().item():
                break
        out[:,j] = q
        remainder = remainder + carry.abs() * perpendicular[j]
        carry = (q.to(w.dtype)-w[:,j]) + carry*theta[j]
    return out,prefix


def dense_suffix(x, w, lam, pre):
    p = pre.shape[1]
    tail = x[:, p:]
    gram = tail.T @ tail
    gram.diagonal().add_(lam)
    u = torch.linalg.cholesky(gram.flip((0, 1))).flip((0, 1))
    if p:
        cross = tail.T @ (x[:, :p] @ (pre.to(w.dtype) - w[:, :p]).T)
        acc = -torch.linalg.solve_triangular(u, cross, upper=True).T.contiguous()
    else:
        acc = w.new_zeros(len(w), len(u))
    out = torch.empty_like(w, dtype=torch.int8)
    out[:, :p] = pre
    for k in range(len(u)):
        q = round_code(w[:, p+k] + acc[:, k] / u[k, k])
        out[:, p+k] = q
        acc[:, k+1:] -= (q.to(w.dtype) - w[:, p+k])[:, None] * u[k, k+1:]
    return out


def fallback(x, w, lam, screened, prefix):
    start = int(prefix.min().item())
    if start == w.shape[1]:
        return screened
    missing = prefix < w.shape[1]
    out = screened.clone()
    out[missing] = dense_suffix(x, w[missing], lam, screened[missing, :start])
    return out


def timed(fn, device):
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    start = perf_counter()
    result = fn()
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    return result, 1000 * (perf_counter() - start)


def run(args, x, w, source, expected=None):
    dev = torch.device(args.device)
    x = torch.as_tensor(x, device=dev, dtype=torch.float64)
    w = torch.as_tensor(w[:args.outputs], device=dev, dtype=torch.float64)
    n, d = x.shape
    if w.ndim != 2 or not len(w) or w.shape[1] != d or not torch.isfinite(x).all() or not torch.isfinite(w).all():
        raise ValueError("finite compatible activations and weight rows are required")
    scale = w.abs().amax(1, keepdim=True) / 3
    w = w / torch.where(scale > 0, scale, torch.ones_like(scale))
    times = []
    for i in range(args.repeats + 1):
        def exact():
            lam = args.damping * x.square().sum().item() / d
            return dense_suffix(x, w, lam, w[:, :0].to(torch.int8))
        if i % 2 == 0:
            truth, exact_time = timed(exact, dev)
        def prepare():
            energy = x.square().sum().item()
            lam = args.damping * energy / d
            if not lam > 0:
                raise ValueError("damping is zero")
            plan = (adjacent_plan(x,lam) if args.summary == "adjacent" else
                    make_plan(x, lam, args.rank, args.block, args.pilot))
            return plan, energy, lam
        (plan, energy, lam), prepare_time = timed(prepare, dev)
        def do_screen():
            if args.summary == "adjacent":
                return adjacent_screen(plan,w,n)
            return screen(plan,w,lam,energy)
        (partial, prefix), screen_time = timed(do_screen, dev)
        out, fallback_time = timed(lambda: fallback(x, w, lam, partial, prefix), dev)
        if i % 2:
            truth, exact_time = timed(exact, dev)
        mask = torch.arange(d, device=dev) < prefix[:, None]
        prefix_errors = int(((partial != truth) & mask).sum().item())
        final_errors = int((out != truth).sum().item())
        if prefix_errors or final_errors:
            raise AssertionError((prefix_errors, final_errors))
        if expected is not None and not torch.equal(
                truth, torch.as_tensor(expected[:len(w)], device=dev, dtype=torch.int8)):
            raise AssertionError("Dense path disagrees with the analytic fixture")
        if i:
            times.append(dict(dense=exact_time, prepare=prepare_time, screen=screen_time,
                              fallback=fallback_time, hybrid=prepare_time+screen_time+fallback_time))
    if args.summary == "adjacent":
        plan_scalars = sum(v.numel() for v in plan)
        prefix_state = 2*len(w)
    else:
        y, g, t, root, a, beta, _ = plan
        plan_scalars = sum(v.numel() for v in (y, g, t, root, a, beta))
        prefix_state = len(w)*(len(y)+len(t))
    return dict(source=source, device=str(dev), torch=torch.__version__, n=n, d=d, m=len(w),
                summary=args.summary, rank=args.rank, pilot=args.pilot, block=args.block, damping=lam, damping_fraction=args.damping,
                prefix=prefix.tolist(), prefix_codes=int(mask.sum().item()), total_codes=len(w)*d,
                shortest=int(prefix.min().item()), fallback_rows=int((prefix < d).sum().item()),
                dense_code_errors=final_errors, certified_code_errors=prefix_errors,
                analytic_witness_checked=expected is not None,
                plan_logical_bytes=8*plan_scalars, plan_shares_input=(args.summary == "schur" and args.rank == 0),
                lifted_prefix_working_bytes=8*prefix_state,
                repeats_ms=times, median_ms={k:median(v[k] for v in times) for k in times[0]})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trace", type=Path)
    p.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    p.add_argument("--rank", type=int, default=8)
    p.add_argument("--summary", choices=("schur","adjacent"), default="schur")
    p.add_argument("--block", type=int, default=32)
    p.add_argument("--pilot", choices=("columns","coordinates"), default="columns")
    p.add_argument("--outputs", type=int, default=16)
    p.add_argument("--damping", type=float, default=.02)
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--rows", type=int, default=192)
    p.add_argument("--width", type=int, default=512)
    p.add_argument("--regime", choices=("all","near-low","isotropic"), default="all")
    p.add_argument("--seed", type=int, default=4257)
    args = p.parse_args()
    if args.summary == "adjacent":
        args.rank = 0
    if min(args.block, args.outputs, args.rows, args.width, args.repeats) < 1 or args.rank < 0 or args.damping <= 0:
        p.error("invalid shape, repeats, block or damping")
    torch.set_num_threads(1)
    if args.trace:
        with np.load(args.trace, allow_pickle=False) as z:
            meta = json.loads(str(z["manifest"].item())) if "manifest" in z else {}
            src = {k:meta[k] for k in ("model","revision","projection","split","regime","seed") if k in meta}
            expected = z["expected_codes"] if "expected_codes" in z else None
            print(json.dumps(run(args, z["activations"], z["weight"], dict(src, file=args.trace.name), expected), allow_nan=False))
    else:
        rng = np.random.default_rng(args.seed)
        w = rng.normal(size=(args.outputs, args.width))
        for regime in ("near-low", "isotropic"):
            if args.regime not in ("all", regime):
                continue
            if regime == "near-low":
                signal_rank = min(4, args.rows, args.width)
                x = rng.normal(size=(args.rows, signal_rank)) @ rng.normal(size=(signal_rank, args.width))
                # Nonzero ambient noise gives full rank almost surely in the continuous law.
                x += .00001 * rng.normal(size=x.shape)
            else:
                x = rng.normal(size=(args.rows, args.width))
            print(json.dumps(run(args, x, w, dict(regime=regime, seed=args.seed)), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
