#!/usr/bin/env python3
"""Observed gate flips on full-model digits training, with two cache budgets."""
import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import platform

import numpy as np
import torch

import replay_tc_t3 as base
import replay_tc_t3_drift as drift
import replay_tc_t3_drift_forward as observed


@dataclass
class EnergyCache:
    base: observed.Anchor
    energy: list
    anchor_squared: torch.Tensor


def prepare(model, part, mode):
    state = base.forward(*model, *part)
    r = state.residual
    score = torch.zeros_like(state.activation_factors[0])
    norms, energies = [], []
    for l in reversed(range(len(model[0]))):
        v = r.square().sum(1)
        norms.append(v.sqrt())
        score.addcmul_(state.activation_factors[l], v)
        if l:
            unmasked = r @ model[0][l]
            if mode == "energy":
                energies.append(unmasked.square())
            elif mode == "maximum":
                energies.append(unmasked.abs().amax(1))
            r = unmasked * state.masks[l - 1]
    return EnergyCache(observed.Anchor(state.masks, state.residual, norms[::-1]), energies[::-1], score)


def intervals(gains, dw, cache, now, mode):
    old = cache.base
    error = torch.linalg.vector_norm(now.residual - old.residual, dim=1)
    final = now.activation_factors[-1] * now.residual.square().sum(1)
    lo, hi = final, final
    for l in reversed(range(1, len(gains))):
        flip = now.masks[l - 1] != old.masks[l - 1]
        if mode == "energy":
            gate_error = (flip * cache.energy[l - 1]).sum(1).sqrt()
        else:
            gate_error = flip.sum(1, dtype=error.dtype).sqrt() * cache.energy[l - 1]
        error = (gains[l] + dw[l]) * error + dw[l] * old.norms[l] + gate_error
        a = now.activation_factors[l - 1]
        center = old.norms[l - 1]
        lo = lo + a * (center - error).clamp_min(0).square()
        hi = hi + a * (center + error).square()
    return lo, hi


def reuse(weights, gains, dw, cache, now, mode, cutoff, diagnostics=False):
    if mode == "equal_only":
        return observed.reuse(weights, gains, dw, cache.base, now, cutoff, diagnostics)
    lo, hi = intervals(gains, dw, cache, now, mode)
    eps = base.GUARD * max(1, abs(cutoff))
    yes, no = lo > cutoff + eps, hi <= cutoff - eps
    ids = torch.nonzero(~(yes | no), as_tuple=True)[0]
    if len(ids) == len(yes):
        decision = base.full_squared_norms(weights, now) > cutoff
    else:
        decision = yes.clone()
        if len(ids):
            decision.index_copy_(0, ids, observed.score_from_state(weights, now, ids) > cutoff)
    if diagnostics:
        return decision, None, lo, hi, yes, no
    return decision


def run(name, anchor_cpu, datasets, unused_lr, args, dev):
    train, val, pool = datasets
    anchor = drift.snapshot(anchor_cpu, dev)
    anchor64 = drift.snapshot(anchor_cpu, "cpu", torch.float64)
    anchor_val = drift.scores(anchor64, (val[0].double(), val[1])).numpy()
    qs = (0.1, 0.5, 0.9)
    cuts = [float(np.float32(np.quantile(anchor_val, q))) for q in qs]
    host = base.batch_data(pool, args.batch)
    parts = base.batch_data(tuple(t.to(dev) for t in pool), args.batch)
    old64 = [base.forward(*anchor64, x.double(), y) for x,y in host]
    old_scores64 = [base.full_squared_norms(anchor64[0], s) for s in old64]
    modes = ("equal_only", "maximum", "energy")
    caches, prep_cost = {}, {}
    for mode in modes:
        def build():
            gains = [None] + [drift.op_bound(w) for w in anchor[0][1:]]
            return gains, [prepare(anchor, p, mode) for p in parts]
        (gains, cached), first = base.measure(build, dev)
        _, cost = drift.wall(build, dev, args.repeats)
        # The old score can serve the old query and need not persist for the new query.
        used = sum(drift.nbytes([*c.base.masks, c.base.residual, *c.base.norms, *c.energy]) for c in cached)
        caches[mode] = cached
        prep_cost[mode] = dict(first_ms=first, build=cost, cache_bytes=used + drift.nbytes(gains[1:]),
                               old_reverse_weights_bytes=drift.nbytes(anchor[0][1:]))
        for c, ref in zip(cached,old_scores64,strict=True):
            for cutoff in cuts:
                base.audit_decisions([c.anchor_squared > cutoff], [ref > cutoff])
    _, anchor_cost = drift.wall(lambda: [drift.scores(anchor,p) for p in parts],dev,args.repeats)
    checkpoints = []
    for lr in args.rates:
        for step, current_cpu in drift.continuation(anchor_cpu,train,args.steps,lr,False):
            current = drift.snapshot(current_cpu,dev)
            current64 = drift.snapshot(current_cpu,"cpu",torch.float64)
            ref_states = [base.forward(*current64, x.double(), y) for x,y in host]
            refs = [base.full_squared_norms(current64[0],s) for s in ref_states]
            ref_flips = [torch.stack([(m != n).any(1) for m,n in zip(s.masks,t.masks,strict=True)]).any(0)
                         for s,t in zip(old64,ref_states,strict=True)]
            def forward():
                return [base.forward(*current,*p) for p in parts]
            states = forward()
            shared = [base.full_squared_norms(current64[0], base.Forward(
                      [f.cpu().double() for f in s.activation_factors], [m.cpu() for m in s.masks],
                      s.residual.cpu().double())) for s in states]
            flip_counts = [sum((m != n).sum(1) for m,n in zip(c.base.masks,s.masks,strict=True))
                           for c,s in zip(caches["equal_only"],states,strict=True)]
            dw, first_refresh = base.measure(lambda: observed.changes(anchor,current), dev)
            _, refresh = drift.wall(lambda: observed.changes(anchor,current),dev,args.repeats)
            cases = []
            for q, cutoff in zip(qs,cuts,strict=True):
                truths = [ref > cutoff for ref in refs]
                modes_out = {}
                def evaluate(mode, states_):
                    return [reuse(current[0],gains,dw,c,s,mode,cutoff)
                            for c,s in zip(caches[mode],states_,strict=True)]
                def full(states_):
                    return [base.full_squared_norms(current[0],s)>cutoff for s in states_]
                ops = {"full_after":lambda:full(states), "full_total":lambda:full(forward())}
                for mode in modes:
                    diags = [reuse(current[0],gains,dw,c,s,mode,cutoff,True)
                             for c,s in zip(caches[mode],states,strict=True)]
                    base.audit_decisions([d[0] for d in diags],truths)
                    yes = no = resolved_flip = resolved_cutoff_flip = 0
                    shared_exc = recomputed_exc = 0.
                    for d,fc,ref,sh,oldscore in zip(diags,flip_counts,refs,shared,old_scores64,strict=True):
                        _,blocked,lo,hi,accept,reject = d
                        eligible = torch.ones_like(accept) if blocked is None else ~blocked
                        ei = eligible.cpu()
                        if bool(ei.any()):
                            bound = lo.cpu().double()[ei], hi.cpu().double()[ei]
                            shared_exc = max(shared_exc, base.relative_excursion(*bound,sh[ei]))
                            recomputed_exc = max(recomputed_exc, base.relative_excursion(*bound,ref[ei]))
                        yes += int(accept.sum())
                        no += int(reject.sum())
                        resolved = accept | reject
                        resolved_flip += int(((fc > 0) & resolved).sum())
                        resolved_cutoff_flip += int((resolved.cpu() & ((oldscore > cutoff) != (ref > cutoff))).sum())
                    if shared_exc > base.GUARD or recomputed_exc > base.GUARD:
                        raise ArithmeticError(f"interval excursion {mode}: {shared_exc}, {recomputed_exc}")
                    modes_out[mode]=dict(certified_yes=yes,certified_no=no,exact_reverse_fallback=len(pool[0])-yes-no,
                                         certified_changed_mask_rows=resolved_flip,
                                         certified_changed_cutoff_decisions=resolved_cutoff_flip,
                                         max_relative_excursion_shared=shared_exc,max_relative_excursion_fresh=recomputed_exc)
                    ops[mode+"_after"] = lambda mode=mode:evaluate(mode,states)
                    ops[mode+"_total"] = lambda mode=mode:evaluate(mode,forward())
                if not (modes_out["energy"]["exact_reverse_fallback"] <= modes_out["maximum"]["exact_reverse_fallback"]
                        <= modes_out["equal_only"]["exact_reverse_fallback"]):
                    raise AssertionError("expected containment of the three decision sets")
                times=drift.timed(ops,truths,dev,args)
                cases.append(dict(q=q,cutoff=cutoff,decisions_sha256=drift.digest(truths),
                                  anchor_cutoff_changes=sum(int(((s>cutoff)!=t).sum()) for s,t in zip(old_scores64,truths,strict=True)),
                                  modes=modes_out,times=times))
            print(f"{name} lr={lr} +{step}, flips={sum(int((f>0).sum()) for f in flip_counts)}, "
                  f"p50 fallbacks {[cases[1]['modes'][m]['exact_reverse_fallback'] for m in modes]}",flush=True)
            checkpoints.append(dict(lr=lr,steps=step,current_sha256=drift.digest([*current_cpu[0],*current_cpu[1]]),
                                    first_refresh_ms=first_refresh,refresh=refresh,
                                    actual_changed_mask_rows=sum(int((t>0).sum()) for t in flip_counts),
                                    actual_changed_mask_bits=sum(int(t.sum()) for t in flip_counts),
                                    fp32_fp64_changed_mask_row_disagreements=sum(int(((t>0).cpu()!=f).sum())
                                         for t,f in zip(flip_counts,ref_flips,strict=True)),
                                    cases=cases))
    return dict(name=name,pool_rows=len(pool[0]),pool_sha256=drift.digest(pool),
                anchor_sha256=drift.digest([*anchor_cpu[0],*anchor_cpu[1]]),prep_cost=prep_cost,
                anchor_full=anchor_cost,forward_macs_per_row=sum(w.numel() for w in anchor[0]),
                reverse_macs_per_row=sum(w.numel() for w in anchor[0][1:]),checkpoints=checkpoints)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--device",choices=("cpu","cuda"),default="cpu")
    p.add_argument("--digits",type=Path,required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[19,37,83])
    p.add_argument("--rates",type=float,nargs="+",default=[0.05,0.2,0.8])
    p.add_argument("--steps",type=int,nargs="+",default=[1,4,16])
    p.add_argument("--batch",type=int,default=512)
    p.add_argument("--threads",type=int,default=1)
    p.add_argument("--repeats",type=int,default=5)
    p.add_argument("--warmup",type=int,default=2)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.suite="digits"
    if min(a.threads,a.repeats,a.batch,*a.steps,*a.rates)<=0 or a.warmup<0:
        p.error("sizes, rates, and repeats must be positive, warmup nonnegative")
    torch.set_num_threads(a.threads)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    dev=torch.device(a.device)
    with torch.inference_mode():
        report=dict(schema=1,torch=torch.__version__,numpy=np.__version__,platform=platform.platform(),
                    device=str(dev),cuda_name=torch.cuda.get_device_name(dev) if dev.type=="cuda" else None,
                    digits_sha256=base.DIGITS_SHA256,
                    args={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items()},
                    fixtures=[run(*f,a,dev) for f in drift.fixtures(a)])
    a.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
