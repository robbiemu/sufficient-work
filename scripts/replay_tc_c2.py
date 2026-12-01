#!/usr/bin/env python3
"""Sharp FD prefix intervals and shared exact suffix fallback for fixed-order rounding.

Weights are in rowwise grid units throughout. Inputs and operations are float64.
Outputs are JSON, with dense equality and certified-prefix equality checked per run.
"""
import argparse
import json
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
import torch


LEVELS = 3
EPS = torch.finfo(torch.float64).eps


def timed(fn, device):
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    start = perf_counter()
    result = fn()
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    return result, 1000 * (perf_counter() - start)


def svd(a):
    # The QR-based CUDA driver avoids the approximate low-rank driver for wide data.
    opts = {"driver": "gesvd"} if a.is_cuda else {}
    return torch.linalg.svd(a, full_matrices=False, **opts)


def fd(x, rank):
    n, d = x.shape
    b = x[:0]
    delta = x.new_zeros(())
    shrinks = 0
    for chunk in x.split(rank):
        b = torch.cat((b, chunk))
        if len(b) > rank:
            _, sig, vt = svd(b)
            shift = sig[rank - 1].square()
            delta += shift
            b = (sig[:rank-1].square() - shift).clamp_min(0).sqrt()[:, None] * vt[:rank-1]
            shrinks += 1
    # Empirical two-sided FP64 uncertainty pad in Gram units; no claim of a
    # directed-rounding error proof for vendor SVD, GEMM or Cholesky kernels.
    energy = x.square().sum().item()
    pad = 64 * EPS * (n + d + rank) * (shrinks + 1) * energy
    return b, delta.item(), pad, energy


def code(value):
    return torch.round(value).clamp(-LEVELS, LEVELS).to(torch.int8)


def margin_to_cell(center, q):
    neg_inf = torch.full_like(center, -torch.inf)
    pos_inf = torch.full_like(center, torch.inf)
    left = torch.where(q == -LEVELS, neg_inf, q.double() - 0.5)
    right = torch.where(q == LEVELS, pos_inf, q.double() + 0.5)
    return torch.minimum(center - left, right - center)


def sharp_interval(b, col, moment, prefix_sq, wcol, low, high):
    # Re-factor only visited suffixes. Economical for short prefixes.
    # B_T = U diag(s) V^T, plus the nullspace orthogonal to rows of V^T.
    u, s, vt = svd(b[:, col:])
    mu = s.square()
    v = vt[:, 0]
    h = (moment @ u) * s
    factors = (low + mu) * (high + mu)
    center = wcol - (h * v * (0.5 / (low + mu) + 0.5 / (high + mu))).sum(1)
    projected = (h.square() / factors).sum(1)
    null_weight = (1 - v.square().sum()).clamp_min(0)
    diag = null_weight / (low * high) + (v.square() / factors).sum()
    eta = (high - low) / 2
    radius = eta * (diag * (prefix_sq + projected)).sqrt()
    # Jensen for g(a)=1/((low+a)(high+a)) in spectral measure of e_t.
    col_sq = b[:, col].square().sum()
    lower = eta * (prefix_sq / ((low + col_sq) * (high + col_sq))).sqrt()
    return center, radius, lower


def screen(w, b, delta, pad, damping, energy):
    m, d = w.shape
    low, high = damping - pad, damping + delta + pad
    if low <= 0:
        raise ValueError("FP uncertainty pad consumes damping")
    stop = torch.full((m,), d, dtype=torch.int64, device=w.device)
    codes = torch.zeros_like(w, dtype=torch.int8)
    moment = w.new_zeros((m, len(b)))
    prefix_sq = w.new_zeros(m)
    first = w.new_zeros((m, 5))
    for col in range(d):
        if col == 0:
            # With no frozen weights the minimizer is w for every allowed Gram,
            # including at exact ties. This is the same input to the dense quantizer.
            chosen = code(w[:, col])
        else:
            center, radius, lower = sharp_interval(b, col, moment, prefix_sq, w[:, col], low, high)
            chosen = code(center)
            margin = margin_to_cell(center, chosen)
            guard = (1e-10 + 256 * EPS * d * (1 + energy / low)) * (
                1 + center.abs() + radius + prefix_sq.sqrt())
            safe = torch.isfinite(center + radius + guard) & (margin > radius + guard)
            failed = (stop == d) & ~safe
            # Distance to the nearest finite cell boundary is 1-Lipschitz,
            # even in saturated cells. Cauchy bounds the absolute center
            # correction without any suffix SVD or factorization.
            raw_margin = margin_to_cell(w[:, col], code(w[:, col]))
            # For s>0, ||(sI+B_T B_T^T)^-1 B_T|| <= 1/(2 sqrt(s)).
            # Also the nearest boundary is within half a step on [-LEVELS, LEVELS].
            key_norm = b[:, col].norm()
            shift_factor = sum(torch.clamp(key_norm / s, max=0.5 / s**0.5)
                               for s in (low, high)) * 0.5
            shift_bound = moment.norm(dim=1) * shift_factor
            margin_upper = torch.minimum(raw_margin + shift_bound,
                                         0.5 + (w[:, col].abs() + shift_bound - LEVELS).clamp_min(0))
            margin_upper += (1e-10 + 256 * EPS * d * (1 + energy / low)) * (
                1 + margin_upper + lower + prefix_sq.sqrt())
            first[failed] = torch.stack((margin, radius, lower, guard, margin_upper), dim=1)[failed]
            stop[failed] = col
            if (stop <= col).all().item():
                break
        codes[:, col] = chosen
        f = chosen.double() - w[:, col]
        moment += f[:, None] * b[:, col]
        prefix_sq += f.square()
    return codes, stop, first


def dense_suffix(x, w, damping, pre):
    """One reverse Cholesky of the free Gram and a cross term from activations.

    H_TT = U U^T with U upper triangular. Given prefix residual f,
    the unconstrained suffix minimizes ||U^T z - a||^2 where
    a = -U^{-1} X_T^T X_F f. Conditional rounding is forward substitution
    with each just-rounded residual substituted for the free minimizer.
    """
    p = pre.shape[1]
    tail = x[:, p:]
    gram = tail.T @ tail
    gram.diagonal().add_(damping)
    u = torch.linalg.cholesky(gram.flip((0, 1))).flip((0, 1))
    if p:
        cross = tail.T @ (x[:, :p] @ (pre.double() - w[:, :p]).T)
        acc = -torch.linalg.solve_triangular(u, cross, upper=True).T.contiguous()
    else:
        acc = w.new_zeros((len(w), u.shape[0]))
    out = torch.empty_like(w, dtype=torch.int8)
    out[:, :p] = pre
    for j in range(u.shape[0]):
        value = w[:, p + j] + acc[:, j] / u[j, j]
        q = code(value)
        out[:, p + j] = q
        residual = q.double() - w[:, p + j]
        acc[:, j + 1:] -= residual[:, None] * u[j, j + 1:]
    return out


def fallback(x, w, damping, screened, prefix):
    d = w.shape[1]
    missing = prefix < d
    start = int(prefix.min().item())
    if start == d:
        return screened, start
    out = screened.clone()
    # One shared suffix factor, one conditioning index; mild duplicate work on
    # the rows whose longer certified prefixes lie inside the recomputed suffix.
    out[missing] = dense_suffix(x, w[missing], damping, screened[missing, :start])
    return out, start


def run(x, raw_w, args, source):
    n, d = x.shape
    w = raw_w[:args.outputs]
    if not (2 <= args.rank <= d and len(w) and n and w.shape[1] == d):
        raise ValueError("need 2 <= rank <= width, nonempty compatible activations and weights")
    if not (torch.isfinite(x).all() and torch.isfinite(w).all()):
        raise ValueError("nonfinite fixture")
    scale = w.abs().amax(1, keepdim=True) / LEVELS
    w = w / torch.where(scale == 0, torch.ones_like(scale), scale)
    device = x.device
    timings = []
    for repeat in range(args.repeats + 1):
        def baseline():
            ridge = args.damping * x.square().sum().item() / d
            return dense_suffix(x, w, ridge, w[:, :0].to(torch.int8))
        # Alternate order after a warm-up of both pipelines. The screen receives
        # no full-Gram data, and both pipelines pay for their damping statistic.
        if repeat % 2 == 0:
            dense, dense_ms = timed(baseline, device)
        (b, delta, pad, energy), sketch_ms = timed(lambda: fd(x, args.rank), device)
        ridge = args.damping * energy / d
        (sc, prefix, first), screen_ms = timed(lambda: screen(w, b, delta, pad, ridge, energy), device)
        (out, start), fallback_ms = timed(lambda: fallback(x, w, ridge, sc, prefix), device)
        if repeat % 2:
            dense, dense_ms = timed(baseline, device)
        mask = torch.arange(d, device=device) < prefix[:, None]
        prefix_errors = ((sc != dense) & mask).sum().item()
        errors = (out != dense).sum().item()
        if prefix_errors or errors:
            raise AssertionError(f"prefix mismatches={prefix_errors}, final mismatches={errors}")
        if repeat:
            timings.append(dict(dense=dense_ms, fd=sketch_ms, screen=screen_ms, fallback=fallback_ms,
                                hybrid=sketch_ms + screen_ms + fallback_ms))
    times = {k: median(t[k] for t in timings) for k in timings[0]}
    failed = first[prefix < d]
    return dict(source=source, device=str(device), torch=torch.__version__, n=n, d=d, outputs=len(w),
                rank=args.rank, levels=LEVELS, damping_fraction=args.damping, damping=ridge,
                delta=delta, fp_gram_pad=pad, delta_over_lambda=delta/ridge,
                prefix_lengths=prefix.tolist(), prefix_fraction=mask.double().mean().item(),
                shared_fallback_start=start, fallback_rows=len(failed), fallback_gram_width=d-start,
                jensen_exceeds_margin=int((failed[:, 2] > failed[:, 0] + failed[:, 3]).sum().item()),
                cheap_obstruction_count=int((failed[:, 2] > failed[:, 4]).sum().item()),
                first_failure_fields=["cell_margin", "interval_radius", "jensen_radius_lower",
                                      "fp_guard", "guarded_margin_upper_without_solve"],
                first_failure=[row if p < d else None for p, row in zip(prefix.tolist(), first.tolist())],
                dense_code_errors=errors, certified_code_errors=prefix_errors,
                times_ms=times, hybrid_over_dense=times["hybrid"]/times["dense"], repeats_ms=timings)


def self_test(device):
    t = lambda a: torch.as_tensor(a, dtype=torch.float64, device=device)
    # Ties-to-even, saturated tails, exact ties on the first coordinate, and a
    # later half-grid tie with zero cross-coupling that must reach fallback.
    assert code(t([-3.5, -2.5, -1.5, -.5, .5, 1.5, 2.5, 3.5])).tolist() == [-3,-2,-2,0,0,2,2,3]
    w = t([[.5, 1.5, -1.5], [-.5, 1.5 + 1e-13, 0.]])
    x = torch.eye(3, dtype=w.dtype, device=device)
    sc, p, _ = screen(w, x, 0., 0., 1., 3.)
    assert p.tolist() == [1, 1]
    assert torch.equal(fallback(x, w, 1., sc, p)[0], code(w))
    # Independent direct conditional solve of every suffix on a non-diagonal Gram.
    x = t([[1., .7, -1.], [.1, .6, .9], [0., -.4, .3]])
    w = t([[-.26, .48, -.45], [.6, .4, .4]])
    H = x.T @ x + .03 * torch.eye(3, dtype=w.dtype, device=device)
    direct = torch.zeros_like(w, dtype=torch.int8)
    for j in range(3):
        f = direct[:, :j].double() - w[:, :j]
        z = torch.linalg.solve(H[j:, j:], -H[j:, :j] @ f.T)
        direct[:, j] = code(w[:, j] + z[0])
    for p in range(3):
        assert torch.equal(dense_suffix(x, w, .03, direct[:, :p]), direct)
    b = x[:2]
    col, lo, hi = 1, .03, 1.7
    f = direct[:, :col].double() - w[:, :col]
    moment, sq = f @ b[:, :col].T, f.square().sum(1)
    c, r, lower = sharp_interval(b, col, moment, sq, w[:, col], lo, hi)
    tail = b[:, col:]
    h = tail.T @ moment.T
    eye = torch.eye(2, dtype=w.dtype, device=device)
    A, Z = tail.T @ tail + lo * eye, tail.T @ tail + hi * eye
    P = torch.linalg.inv(A @ Z)
    truth_c = w[:, col] - .5 * (torch.linalg.solve(A,h) + torch.linalg.solve(Z,h))[0]
    truth_r = (hi-lo)/2 * (P[0,0] * (sq + (h * (P @ h)).sum(0))).sqrt()
    assert torch.allclose(c, truth_c, atol=1e-12, rtol=1e-11)
    assert torch.allclose(r, truth_r, atol=1e-12, rtol=1e-11)
    assert (lower <= r + 1e-12).all()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace", type=Path, help="NPZ with activations[n,d], weight[m,d], optional manifest")
    parser.add_argument("--device", default="cpu", choices=["cpu", "cuda"])
    parser.add_argument("--outputs", type=int, default=16)
    parser.add_argument("--rank", type=int, default=16)
    parser.add_argument("--damping", type=float, default=.02)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if min(args.outputs, args.repeats) < 1 or not args.damping > 0:
        parser.error("outputs, damping and repeats must be positive")
    torch.set_num_threads(1)
    device = torch.device(args.device)
    self_test(device)
    def publish(x, w, source):
        cast = lambda a: torch.as_tensor(a, dtype=torch.float64, device=device)
        print(json.dumps(run(cast(x), cast(w), args, source), allow_nan=False), flush=True)
    if args.trace:
        with np.load(args.trace, allow_pickle=False) as data:
            manifest = json.loads(str(data["manifest"].item())) if "manifest" in data else {}
            source = {k: manifest[k] for k in ("model", "revision", "projection", "split") if k in manifest}
            publish(data["activations"], data["weight"][:args.outputs], dict(source, file=args.trace.name))
    else:
        rng = np.random.default_rng(5749)
        w = rng.normal(size=(args.outputs, 64))
        low = rng.normal(size=(96, 4)) @ rng.normal(size=(4, 64))
        publish(low, w, {"synthetic": "rank-four", "seed": 5749})
        publish(rng.normal(size=(96, 64)), w, {"synthetic": "isotropic", "seed": 5749})


if __name__ == "__main__":
    main()
