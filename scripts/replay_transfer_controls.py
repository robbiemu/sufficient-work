#!/usr/bin/env python3
"""Averaged validation alignment, compared at hidden-only and resident-probability entry points."""
import argparse
import json
import math
import statistics
import time

import numpy as np
import torch
import torch.nn.functional as F


def emit(**data):
    print(json.dumps(data), flush=True)


@torch.inference_mode()
def run(args):
    dev = torch.device(args.device)
    torch.set_num_threads(args.threads)
    torch.set_float32_matmul_precision("highest")
    if dev.type == "cuda":
        torch.backends.cuda.matmul.allow_tf32 = False

    def sync():
        if dev.type == "cuda":
            torch.cuda.synchronize(dev)

    def timed(fn, reps=1):
        times = []
        for i in range(reps + int(reps > 1)):
            sync()
            start = time.perf_counter()
            out = fn()
            sync()
            times.append(1000 * (time.perf_counter() - start))
        return out, statistics.median(times[-reps:])

    with np.load(args.trace, allow_pickle=False) as inp:
        def get(key):
            return torch.as_tensor(inp[key], device=dev)
        w = get("W").float()
        bias = get("b").float() if "b" in inp else None
        x, y = get("candidate_h")[:args.rows].float(), get("candidate_labels")[:args.rows].long()
        vh, vy = get("validation_h").float(), get("validation_labels").long()
        tx, ty = get("tune_h").float(), get("tune_labels").long()
    c, d = w.shape
    n, k = len(vh), args.top
    if not (0 < k < c and 0 < args.rank <= n and n <= d):
        raise ValueError("invalid top/rank for this trace")

    def aug(t):
        return t if bias is None else F.pad(t, (0, 1), value=1)

    def prob(h, ww=w, bb=bias):
        return F.linear(h, ww, bb).softmax(1)

    def resid(p, yy):
        return p.scatter_add_(1, yy[:, None], -torch.ones_like(p[:, :1]))

    u32, vms = timed(lambda: resid(prob(vh), vy))
    v = aug(vh).double()
    # The defined validation direction uses the common stored validation residual.
    u, widen_ms = timed(lambda: u32.double())
    ut, transpose_ms = timed(lambda: u.T.contiguous())
    def score(h, yy, p, v_, ut_):
        a = (aug(h) @ v_.T) / n
        return ((p @ ut_ - ut_[yy]) * a).sum(1)
    def dense(h, yy):
        return score(h, yy, prob(h), aug(vh), u32.T)
    tune, tms = timed(lambda: dense(tx, ty))
    cutoffs = [0.] + [torch.quantile(tune, q).item() for q in args.quantiles]
    def prepare_cap():
        norms = ut.norm(dim=1)
        order = torch.argsort(norms, descending=True)
        top, tail = order[:k], order[k:]
        return top, tail, ut[top].contiguous(), norms[tail[::args.group]], w[top].double(), (bias[top].double() if bias is not None else None)
    (top, tail, utop, rho, wtop, btop), cap_ms = timed(prepare_cap)
    rho0 = rho[0]
    def prepare_rank():
        # Right singular directions of U.T V/n via a thin feature QR and a small Gram.
        q, r = torch.linalg.qr(v.T)
        gram = r @ (u @ u.T) @ r.T if args.basis == "alignment" else r @ r.T
        _, vec = torch.linalg.eigh((gram + gram.T) / 2)
        t = q @ vec[:, -args.rank:]
        hv = (v @ t) / n
        # Class bins in validation-column-norm order, with exact last-bin length.
        mins, maxs = [], []
        for ids in tail.split(args.group):
            coeff = ut[ids] @ hv
            mins.append(coeff.amin(0))
            maxs.append(coeff.amax(0))
        return t, hv, torch.stack(mins).T.contiguous(), torch.stack(maxs).T.contiguous()
    (t, hv, mins, maxs), rank_ms = timed(prepare_rank)

    def prepare_controls():
        mins, maxs = [], []
        for ids in tail.split(args.group):
            cols = ut[ids]
            mins.append(cols.amin(0))
            maxs.append(cols.amax(0))
        return torch.stack(mins).T.contiguous(), torch.stack(maxs).T.contiguous()
    (vmins, vmaxs), control_prep = timed(prepare_controls)

    def prepare_mass():
        sums = []
        for ids in tail.split(args.group):
            cols = ut[ids]
            pos, neg = cols.clamp_min(0).sum(1), (-cols.clamp_max(0)).sum(1)
            sums.append(torch.stack([pos.min(), pos.max(), neg.min(), neg.max()]))
        return torch.stack(sums).T.contiguous()
    masses, mass_prep = timed(prepare_mass)

    def prepare_geometry():
        centers, radii, sizes = [], [], []
        for ids in tail.split(args.group):
            ww = w[ids].double()
            if bias is not None:
                ww = torch.cat([ww, bias[ids, None].double()], dim=1)
            center = ww.mean(0)
            centers.append(center)
            radii.append((ww-center).norm(dim=1).max())
            sizes.append(len(ids))
        return torch.stack(centers), torch.stack(radii), torch.tensor(sizes,device=dev,dtype=torch.float64).log()
    (centers, radii, logsizes), geometry_prep = timed(prepare_geometry)

    def decide(h, yy, tau, mode):
        # Modes supply only features and labels to all stages. Common cap first.
        f = aug(h).double()
        a = (f @ v.T) / n
        exact_top = a @ utop.T
        zy = (a * ut[yy]).sum(1)
        cut = zy + tau
        coarse = a.norm(dim=1) * rho0
        lo, hi = -coarse, coarse
        # Numerical abstention heuristic. The real-arithmetic certificate is exact.
        # The FP64 replay is audited separately against a full FP64 head/factor oracle.
        pad = 1e-10 * (1 + cut.abs() + exact_top.abs().amax(1) + coarse)
        min_top, max_top = exact_top.amin(1), exact_top.amax(1)
        yes = torch.minimum(lo, min_top) > cut + pad
        no = torch.maximum(hi, max_top) < cut - pad
        initial = ~(yes | no)
        mode_rank = mode in ("rank", "combined", "rank_box_geom", "rank_box_partial", "rank_mass_partial", "rank_center_partial")
        mode_mass = mode in ("mass_partial", "box_partial", "plain_box_geom", "rank_box_geom", "rank_box_partial", "rank_mass_partial", "center_partial", "rank_center_partial")
        mode_box = mode_mass and mode not in ("mass_partial", "rank_mass_partial", "center_partial", "rank_center_partial")
        mode_geom = mode.endswith("_geom")
        mode_part = mode not in ("cap", "rank")
        ids = torch.where(initial)[0]
        bounds_lo = bounds_hi = None
        if (mode_rank or mode_mass) and len(ids):
            aa = a[ids]
            bs = aa.norm(dim=1)[:, None] * rho
            lower, upper = -bs, bs
            if mode_mass:
                amin, amax = aa.amin(1, keepdim=True), aa.amax(1, keepdim=True)
                pmin,pmax,nmin,nmax = masses
                lower = torch.maximum(lower, torch.minimum(amin*pmin,amin*pmax)-torch.maximum(amax*nmin,amax*nmax))
                upper = torch.minimum(upper, torch.maximum(amax*pmin,amax*pmax)-torch.minimum(amin*nmin,amin*nmax))
            if mode in ("center_partial", "rank_center_partial"):
                # Project a onto the all-ones axis in validation-index space.
                # Existing four signed-mass extrema enclose the column sum.
                mean = aa.mean(1, keepdim=True)
                err = (aa-mean).norm(dim=1, keepdim=True)*rho
                x0, x1 = mean*(pmin-nmax), mean*(pmax-nmin)
                lower = torch.maximum(lower, torch.minimum(x0,x1)-err)
                upper = torch.minimum(upper, torch.maximum(x0,x1)+err)
            if mode_box:
                ap, an = aa.clamp_min(0), aa.clamp_max(0)
                lower = torch.maximum(lower, ap@vmins + an@vmaxs)
                upper = torch.minimum(upper, ap@vmaxs + an@vmins)
            if mode_rank:
                g = f[ids] @ t
                err = (aa - g @ hv.T).norm(dim=1)
                gp, gn = g.clamp_min(0), g.clamp_max(0)
                lower = torch.maximum(lower, gp @ mins + gn @ maxs - err[:, None] * rho)
                upper = torch.minimum(upper, gp @ maxs + gn @ mins + err[:, None] * rho)
            lo[ids] = lower.amin(1)
            hi[ids] = upper.amax(1)
            yes[ids] |= torch.minimum(lo[ids], min_top[ids]) > cut[ids] + pad[ids]
            no[ids] |= torch.maximum(hi[ids], max_top[ids]) < cut[ids] - pad[ids]
            if mode_geom:
                # Keep these arrays aligned to pre-partial unresolved rows.
                remaining = ~(yes[ids] | no[ids])
                bounds_lo, bounds_hi = lower[remaining], upper[remaining]
        before_part = ~(yes | no)
        ids = torch.where(before_part)[0]
        visited = 0
        if mode_part and len(ids):
            known = F.linear(h[ids].double(), wtop, btop)
            # Positive rescaling stabilizes the observed unnormalized signed sum.
            mass = (known - known.amax(1)[:, None]).exp()
            delta = exact_top[ids] - cut[ids, None]
            total = (mass * delta).sum(1)
            rad = pad[ids] * mass.sum(1) + 1e-10 * (mass * delta.abs()).sum(1)
            yes[ids] |= (total > rad) & (lo[ids] > cut[ids] + pad[ids])
            no[ids] |= (total < -rad) & (hi[ids] < cut[ids] - pad[ids])
            if mode_geom:
                cc = f[ids] @ centers.T
                rr = f[ids].norm(dim=1,keepdim=True) * radii
                loglo = logsizes + cc
                loghi = loglo + torch.logaddexp(rr, -rr) - math.log(2)
                scale = torch.maximum(known.amax(1), loghi.amax(1))
                small, large = (loglo-scale[:,None]).exp(), (loghi-scale[:,None]).exp()
                low, high = bounds_lo-cut[ids,None], bounds_hi-cut[ids,None]
                low_mass = torch.where(low >= 0, small, large)
                high_mass = torch.where(high >= 0, large, small)
                p_mass = (known-scale[:,None]).exp()
                p_sum = (p_mass*delta).sum(1)
                lt, ht = low*low_mass, high*high_mass
                ltot, htot = p_sum+lt.sum(1), p_sum+ht.sum(1)
                err = pad[ids]*(large.sum(1)+p_mass.sum(1))
                err += 1e-10*((p_mass*delta.abs()).sum(1)+lt.abs().sum(1)+ht.abs().sum(1)) + 1e-280
                yes[ids] |= (ltot > err)
                no[ids] |= (htot < -err)
            visited = len(ids)
        return yes, ~(yes | no), len(h)-int(initial.sum()), len(h)-int(before_part.sum()), visited

    def query(tau, mode):
        yes, pend, _, _, _ = decide(x, y, tau, mode)
        ids = torch.where(pend)[0]
        if len(ids) == len(x):
            yes = dense(x, y) > tau
        elif len(ids):
            yes[ids] = dense(x[ids], y[ids]) > tau
        return yes

    full32, dense_ms = timed(lambda: dense(x, y), args.repeats)
    p, pms = timed(lambda: prob(x), args.repeats)
    resident, factor_ms = timed(lambda: score(x, y, p, aug(vh), u32.T), args.repeats)
    del p
    # Independent FP64 candidate logits and contraction with common U.
    def reference():
        ww = w.double()
        bb = None if bias is None else bias.double()
        return torch.cat([score(hh.double(), yy, prob(hh.double(), ww, bb), v, ut)
                          for hh, yy in zip(x.split(16), y.split(16))])
    truth = reference()
    emit(event="setup", trace=args.trace, device=str(dev), torch=torch.__version__, rows=len(x),
         classes=c, feature_width=d, validation_rows=n, basis=args.basis, top=k, rank=args.rank, group=args.group,
         repeats=args.repeats, groups=len(rho), cap_preprocess_ms=cap_ms, rank_extra_preprocess_ms=rank_ms,
         factor_widen_ms=widen_ms, class_major_copy_ms=transpose_ms,
         mass_prep_ms=mass_prep, full_coordinate_box_extra_prep_ms=control_prep, head_geometry_prep_ms=geometry_prep,
         mass_bytes=masses.numel()*8, full_box_extra_bytes=sum(z.numel()*8 for z in (vmins,vmaxs)),
         head_geom_bytes=sum(z.numel()*8 for z in (centers,radii,logsizes)),
         validation_head_ms=vms, tune_ms=tms, dense_head_factor_ms=dense_ms,
         candidate_probability_build_ms=pms, resident_exact_factor_ms=factor_ms,
         candidate_probability_bytes=len(x)*c*4, validation_factor_source="stored fp32 residual",
         fp32_vs_fp64_max_score_delta=(truth-full32).abs().max().item(),
         common_factor_fp64_bytes=u.numel()*8, common_class_major_copy_bytes=ut.numel()*8,
         rank_metadata_bytes=sum(z.numel()*z.element_size() for z in (t,hv,mins,maxs)),
         cap_top_metadata_bytes=sum(z.numel()*z.element_size() for z in (utop,wtop,top,rho) if z is not None)+(0 if btop is None else btop.numel()*8))
    unions = {}
    for tau in cutoffs:
        for mode in args.modes:
            yes, pending, cheap, after_rank, partial_rows = decide(x,y,tau,mode)
            decision, ms = timed(lambda: query(tau,mode), args.repeats)
            expected = truth > tau
            if not (torch.equal(decision,expected) and torch.equal(full32>tau,expected)
                    and torch.equal(resident>tau,expected) and torch.equal(yes[~pending],expected[~pending])):
                raise AssertionError((mode,tau,"decision mismatch"))
            unions[mode] = unions.get(mode, torch.zeros_like(pending)) | pending
            fcount = int(pending.sum())
            emit(event="decision", tau=tau, mode=mode, selected=int(expected.sum()),
                 cap_certified=cheap, after_rank_certified=after_rank, partial_rows=partial_rows,
                 certified_yes=int(yes[~pending].sum()), certified_no=int((~yes[~pending]).sum()),
                 fallback=fcount, candidate_head_rows=partial_rows*k+fcount*c,
                 screen_with_fallback_ms=ms, min_fp64_margin=(truth-tau).abs().min().item())
    emit(event="union_of_tested_thresholds", union={m:int(p.sum()) for m,p in unions.items()},
         note="Distinct thresholds for one scalar score; one union fallback suffices, no union speed claimed.")


if __name__ == "__main__":
    par = argparse.ArgumentParser(description=__doc__)
    par.add_argument("--trace", required=True)
    par.add_argument("--device", default="cpu")
    par.add_argument("--rows", type=int, default=248)
    par.add_argument("--top", type=int, default=128)
    par.add_argument("--rank", type=int, default=8)
    par.add_argument("--group", type=int, default=1024)
    par.add_argument("--repeats", type=int, default=3)
    par.add_argument("--threads", type=int, default=4)
    par.add_argument("--quantiles", type=float, nargs="*", default=[.95,.99])
    modes=["cap","partial","rank","combined","mass_partial","rank_mass_partial","box_partial","rank_box_partial","plain_box_geom","rank_box_geom"]
    modes += ["center_partial", "rank_center_partial"]
    par.add_argument("--basis", choices=["alignment","feature"], default="alignment")
    par.add_argument("--modes", choices=modes, nargs="+", default=modes)
    run(par.parse_args())
