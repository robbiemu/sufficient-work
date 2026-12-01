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



def shrink(block, rank):
    # C1 left-Gram eigensolver. For a zero singular value the left-vector
    # product already vanishes in exact arithmetic.
    eig, u = torch.linalg.eigh(block @ block.T)
    shift = eig[-rank].clamp_min(0)
    scale = (1 - shift / eig[-(rank-1):].clamp_min(torch.finfo(block.dtype).tiny)).clamp_min(0).sqrt()
    return (u[:, -(rank-1):].T @ block) * scale[:, None], shift


def build(x, rank):
    delta = x.new_zeros(())
    b = x[:0]
    shrinks = 0
    for chunk in x.split(rank):
        b = torch.cat((b, chunk))
        if len(b) > rank:
            b, shift = shrink(b, rank)
            delta += shift
            shrinks += 1
    energy = x.square().sum().item()
    pad = 64 * EPS * (sum(x.shape) + rank) * (shrinks + 1) * energy
    return b, delta.item(), pad, energy, shrinks


def coarse_view(fine, rank, shape):
    b, delta, pad, energy, shrinks = fine
    if len(b) <= rank:
        return fine
    c, shift = shrink(b, rank)
    pad += 64 * EPS * (sum(shape) + len(b) + rank) * energy
    return c, delta + shift.item(), pad, energy, shrinks + 1


def advance(w, codes, start, summary, damping):
    """All rows here have an agreed prefix of length start."""
    b, delta, pad, energy, _ = summary
    low, high = damping - pad, damping + delta + pad
    if low <= 0:
        raise ValueError("empirical FP pad consumes damping")
    m, d = w.shape
    stop = torch.full((m,), d, dtype=torch.int64, device=w.device)
    f = codes[:, :start].double() - w[:, :start]
    moment, prefix_sq = f @ b[:, :start].T, f.square().sum(1)
    active = torch.ones(m, dtype=torch.bool, device=w.device)
    visits = 0
    for col in range(start, d):
        center, radius, _ = sharp_interval(b, col, moment, prefix_sq, w[:, col], low, high)
        q = code(center)
        guard = (1e-10 + 256 * EPS * d * (1 + energy / low)) * (
            1 + center.abs() + radius + prefix_sq.sqrt())
        safe = torch.isfinite(center + radius + guard) & (margin_to_cell(center, q) > radius + guard)
        failed = active & ~safe
        stop = torch.where(failed, col, stop)
        active &= safe
        visits += 1
        if not active.any().item():
            break
        # Writes for inactive rows are ignored by the validity lengths.
        codes[:, col] = q
        f = q.double() - w[:, col]
        moment += f[:, None] * b[:, col]
        prefix_sq += f.square()
    return codes, stop, visits


def screen_primary(w, summary, ridge):
    codes = torch.zeros_like(w, dtype=torch.int8)
    codes[:, 0] = code(w[:, 0])
    return advance(w, codes, 1, summary, ridge)


def refine(w, primary, fine, ridge):
    codes, coarse_stop, _ = primary
    d = w.shape[1]
    stop = coarse_stop.clone()
    visits = 0
    # Start each row at its first coarse ambiguity, retaining valid prefix
    # codes. Rows sharing that start share suffix SVDs.
    for start in sorted(set(coarse_stop.tolist()) - {d}):
        mask = coarse_stop == start
        row_codes, row_stop, group_visits = advance(w[mask], codes[mask], start, fine, ridge)
        codes[mask] = row_codes
        stop[mask] = row_stop
        visits += group_visits
    return codes, stop, visits


def meta(summary):
    b, delta, pad, _, shrinks = summary
    return dict(rows=len(b), delta=delta, pad=pad, shrinks=shrinks,
                bytes=b.numel()*b.element_size()+16)  # factor plus FP64 delta and pad


def compare(x, raw, args, source):
    if not (2 <= args.coarse < args.fine <= x.shape[1]):
        raise ValueError("require 2 <= coarse < fine <= d")
    n, d = x.shape
    m = len(raw)
    step = raw.abs().amax(1, keepdim=True) / LEVELS
    w = raw / torch.where(step == 0, 1, step)
    if not (torch.isfinite(w).all() and torch.isfinite(x).all()):
        raise ValueError("nonfinite input")
    measure = lambda fn: timed(fn, x.device)
    order = ["dense", "single_coarse", "single_fine", "two_level"]
    times = {k: [] for k in order}
    info = {}
    for repeat in range(args.repeats + 1):
        outputs = {}
        for name in order[repeat % 4:] + order[:repeat % 4]:
            if name == "dense":
                def baseline():
                    ridge = args.damping*x.square().sum().item()/d
                    return dense_suffix(x, w, ridge, w[:, :0].to(torch.int8))
                dense, total = measure(baseline)
                t = dict(total=total)
            else:
                chosen = args.coarse if name == "single_coarse" else args.fine
                wide, build_ms = measure(lambda: build(x, chosen))
                ridge = args.damping*wide[3]/d
                if name == "two_level":
                    primary, view_ms = measure(lambda: coarse_view(wide, args.coarse, x.shape))
                else:
                    primary, view_ms = wide, 0.
                first, primary_ms = measure(lambda: screen_primary(w, primary, ridge))
                if name == "two_level":
                    (sc, stop, visits), refine_ms = measure(lambda: refine(w, first, wide, ridge))
                else:
                    sc, stop, visits, refine_ms = first[0], first[1], 0, 0.
                (final, start), fb_ms = measure(lambda: fallback(x, w, ridge, sc, stop))
                t = dict(build=build_ms, make_coarse_view=view_ms, primary_screen=primary_ms,
                         refine=refine_ms, fallback=fb_ms,
                         total=build_ms+view_ms+primary_ms+refine_ms+fb_ms)
                outputs[name] = (sc, stop, final)
                extra = meta(primary)["bytes"] if primary is not wide else 0
                info[name] = dict(primary=meta(primary), wide=meta(wide),
                                  retained_summary_bytes=meta(wide)["bytes"]+extra+8,
                                  coarse_prefix=first[1].tolist(), prefix=stop.tolist(),
                                  primary_factorizations=first[2], refine_factorizations=visits,
                                  rows_entering_refinement=int((first[1] < d).sum()) if name=="two_level" else 0,
                                  prefix_codes=int(stop.sum()), fallback_start=start, fallback_width=d-start,
                                  fallback_rows=int((stop<d).sum()), residual_codes_computed=int((stop<d).sum())*(d-start),
                                  ridge=ridge)
            if repeat:
                times[name].append(t)
        for name, (sc, stop, final) in outputs.items():
            mask = torch.arange(d, device=x.device) < stop[:, None]
            ep, ef = int(((sc != dense) & mask).sum()), int((final != dense).sum())
            if ep or ef:
                raise AssertionError(f"{name}: prefix errors {ep} final errors {ef}")
            info[name].update(prefix_errors=ep, final_errors=ef)
    med = {name: {k:median(row[k] for row in obs) for k in obs[0]} for name,obs in times.items()}
    print(json.dumps(dict(source=source, shape=[n,d], outputs=m, coarse=args.coarse, fine=args.fine,
                          damping_fraction=args.damping, device=str(x.device), torch=torch.__version__,
                          medians_ms=med, runs_ms=times, metrics=info),allow_nan=False),flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--device", choices=["cuda","cpu"],default="cpu")
    p.add_argument("--trace",type=Path)
    p.add_argument("--coarse",type=int,default=16)
    p.add_argument("--fine",type=int,default=48)
    p.add_argument("--outputs",type=int,default=16)
    p.add_argument("--repeats",type=int,default=3)
    p.add_argument("--damping",type=float,default=.02)
    a=p.parse_args()
    if min(a.outputs,a.repeats)<1 or a.damping <= 0:
        p.error("outputs, repeats and damping must be positive")
    torch.set_num_threads(1)
    cast=lambda v: torch.as_tensor(v,dtype=torch.float64,device=a.device)
    if a.trace:
        with np.load(a.trace,allow_pickle=False) as data:
            manifest=json.loads(str(data["manifest"].item())) if "manifest" in data else {}
            src={k:manifest[k] for k in ("model","revision","projection","split") if k in manifest}
            compare(cast(data["activations"]),cast(data["weight"][:a.outputs]),a,dict(src,file=a.trace.name))
    else:
        rng=np.random.default_rng(5749)
        d=max(a.fine,64)
        n=max(2*a.fine+1,96)
        w=rng.normal(size=(a.outputs,d))
        for rank in (4,a.coarse+1):
            x=rng.normal(size=(n,rank))@rng.normal(size=(rank,d))
            compare(cast(x),cast(w),a,dict(synthetic=f"rank-{rank}",seed=5749))
        compare(cast(rng.normal(size=(n,d))),cast(w),a,dict(synthetic="isotropic",seed=5749))

if __name__=="__main__":
    main()
