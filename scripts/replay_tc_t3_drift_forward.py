#!/usr/bin/env python3
"""Full training updates with an observed current forward and exact mask fallback."""
import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import platform

import numpy as np
import torch

import replay_tc_t3 as base
import replay_tc_t3_drift as drift


@dataclass
class Anchor:
    masks: list
    residual: torch.Tensor
    norms: list


def prepare(model, part):
    state = base.forward(*model, *part)
    r, reversed_norms = state.residual, []
    for layer in reversed(range(len(model[0]))):
        reversed_norms.append(torch.linalg.vector_norm(r, dim=1))
        if layer:
            r = (r @ model[0][layer]) * state.masks[layer - 1]
    return Anchor(state.masks, state.residual, list(reversed(reversed_norms)))


def changes(old, current):
    # Only reverse weights are used by the certificate.
    return [None] + [(curr.double() - anchor.double()).norm() * (1 + 1e-12)
                     for curr, anchor in zip(current[0][1:], old[0][1:], strict=True)]


def predicted(gains, dw, old, now):
    different = (old.masks[0] != now.masks[0]).any(1)
    for previous, current in zip(old.masks[1:], now.masks[1:], strict=True):
        different |= (previous != current).any(1)
    error = torch.linalg.vector_norm(old.residual - now.residual, dim=1)
    # The final-layer term is exact after the new forward.
    final = now.activation_factors[-1] * now.residual.square().sum(1)
    lo, hi = final, final
    for layer in reversed(range(1, len(gains))):
        error = (gains[layer] + dw[layer]) * error + dw[layer] * old.norms[layer]
        old_norm, a2 = old.norms[layer - 1], now.activation_factors[layer - 1]
        lo = lo + a2 * (old_norm - error).clamp_min(0).square()
        hi = hi + a2 * (old_norm + error).square()
    return different, lo, hi


def score_from_state(weights, state, ids):
    if len(ids) == len(state.residual):
        return base.full_squared_norms(weights, state)
    # Score just the selected rows using the exact masks from their current forward.
    sub = base.Forward([a.index_select(0, ids) for a in state.activation_factors],
                       [m.index_select(0, ids) for m in state.masks],
                       state.residual.index_select(0, ids))
    return base.full_squared_norms(weights, sub)


def reuse(weights, gains, dw, old, now, cutoff, diagnostics=False):
    different, lo, hi = predicted(gains, dw, old, now)
    guard = base.GUARD * max(1, abs(cutoff))
    yes, no = ~different & (lo > cutoff + guard), ~different & (hi <= cutoff - guard)
    ids = torch.nonzero(~(yes | no), as_tuple=True)[0]
    if len(ids) == len(yes):
        decisions = base.full_squared_norms(weights, now) > cutoff
    else:
        decisions = yes.clone()
        if len(ids):
            decisions.index_copy_(0, ids, score_from_state(weights, now, ids) > cutoff)
    if diagnostics:
        return decisions, different, lo, hi, yes, no
    return decisions


def run(name, anchor_cpu, datasets, lr, args, device):
    train, val, pool = datasets
    anchor = drift.snapshot(anchor_cpu, device)
    r64 = drift.snapshot(anchor_cpu, 'cpu', torch.float64)
    val_norm = drift.scores(r64, (val[0].double(), val[1])).numpy()
    qs = (0.1, 0.5, 0.9)
    cuts = [float(np.float32(np.quantile(val_norm, q))) for q in qs]
    parts = base.batch_data(tuple(t.to(device) for t in pool), args.batch)
    host = base.batch_data(pool, args.batch)
    def build():
        return [None] + [drift.op_bound(w) for w in anchor[0][1:]], [prepare(anchor, p) for p in parts]
    (gains, old), first = base.measure(build, device)
    _, cache_cost = drift.wall(build, device, args.repeats)
    _, full_anchor_cost = drift.wall(lambda: [drift.scores(anchor, p) for p in parts], device, args.repeats)
    cache_bytes = sum(drift.nbytes([*c.masks, *c.norms, c.residual]) for c in old) + drift.nbytes(gains[1:])
    ref_old = [base.forward(*r64, x.double(), y).masks for x,y in host]
    cases_by_step = []
    for step, ccpu in drift.continuation(anchor_cpu, train, args.steps, lr, False):
        current = drift.snapshot(ccpu, device)
        curr64 = drift.snapshot(ccpu, 'cpu', torch.float64)
        ref_state = [base.forward(*curr64, x.double(), y) for x,y in host]
        ref = [base.full_squared_norms(curr64[0], r) for r in ref_state]
        def forward():
            return [base.forward(*current, *p) for p in parts]
        states = forward()
        _, fwd_cost = drift.wall(forward, device, args.repeats)
        dw, first_change = base.measure(lambda: changes(anchor, current), device)
        _, dw_cost = drift.wall(lambda: changes(anchor, current), device, args.repeats)
        shared = [base.full_squared_norms(curr64[0], base.Forward(
                  [v.cpu().double() for v in s.activation_factors],
                  [m.cpu() for m in s.masks], s.residual.cpu().double())) for s in states]
        real_flips = [torch.stack([(m != n).any(1) for m,n in zip(a,b.masks,strict=True)]).any(0)
                      for a,b in zip(ref_old,ref_state,strict=True)]
        cases = []
        for q, cutoff in zip(qs, cuts, strict=True):
            truth = [s > cutoff for s in ref]
            diags = [reuse(current[0], gains, dw, c, s, cutoff, True)
                     for c,s in zip(old, states, strict=True)]
            base.audit_decisions([d[0] for d in diags], truth)
            yes, no, hard, shared_excursion, fresh_excursion, mask_precision = 0,0,0,0.,0.,0
            for (_,diff,lo,hi,accept,reject),s,sr,fr in zip(diags,ref,shared,real_flips,strict=True):
                yes += int(accept.sum())
                no += int(reject.sum())
                hard += int(diff.sum())
                mask_precision += int((diff.cpu() != fr).sum())
                keep = ~diff.cpu()
                if bool(keep.any()):
                    bounds = lo.cpu().double()[keep], hi.cpu().double()[keep]
                    shared_excursion = max(shared_excursion, base.relative_excursion(*bounds, sr[keep]))
                    fresh_excursion = max(fresh_excursion, base.relative_excursion(*bounds, s[keep]))
            if shared_excursion > base.GUARD:
                raise ArithmeticError(f"shared forward interval excursion {shared_excursion}")
            def reuse_many(prepared):
                return [reuse(current[0], gains, dw, c, s, cutoff) for c,s in zip(old, prepared, strict=True)]
            def compare(prepared):
                return [base.full_squared_norms(current[0], s) > cutoff for s in prepared]
            times = drift.timed({"full_after": lambda: compare(states), "reuse_after": lambda: reuse_many(states),
                                 "full_total": lambda: compare(forward()), "reuse_total": lambda: reuse_many(forward())},
                                truth, device, args)
            n = len(pool[0])
            rev = sum(w.numel() for w in current[0][1:])
            cases.append(dict(q=q, cutoff=cutoff, certified_yes=yes, certified_no=no,
                              exact_reverse_fallback=n-yes-no, changed_mask_fallback=hard,
                              fp32_fp64_flip_status_difference=mask_precision,
                              max_relative_excursion_shared=shared_excursion,
                              max_relative_excursion_recomputed=fresh_excursion,
                              forward_macs=n * sum(w.numel() for w in current[0]), full_reverse_macs=n*rev,
                              reuse_reverse_macs=(n-yes-no)*rev, decision_sha256=drift.digest(truth), times=times))
        cases_by_step.append(dict(steps=step, checkpoint_sha256=drift.digest([*ccpu[0], *ccpu[1]]),
                                  refresh=dw_cost, first_refresh_ms=first_change, common_forward=fwd_cost, cases=cases))
        print(f"{name} +{step}: exact reverse {[c['exact_reverse_fallback'] for c in cases]}, changed masks {hard}",flush=True)
    return dict(name=name, anchor_sha256=drift.digest([*anchor_cpu[0],*anchor_cpu[1]]),
                pool_sha256=drift.digest(pool), pool_rows=len(pool[0]), cache_build=cache_cost,
                cache_first_ms=first, cache_bytes=cache_bytes, anchor_reverse_weights_bytes=drift.nbytes(anchor[0][1:]),
                anchor_full=full_anchor_cost, scenarios=cases_by_step)


def gate_control(device):
    old = base.model_tensors(([[1.]], [[1.], [-1.]]), ([-1.125], [0., 0.]))
    new = base.model_tensors(([[1.]], [[1.], [-1.]]), ([-0.875], [0., 0.]))
    part = tuple(t.to(device) for t in base.data_tensors([[1.]], [1]))
    old, new = drift.snapshot(old, device), drift.snapshot(new, device)
    cache = prepare(old, part)
    result = reuse(new[0], [None,drift.op_bound(old[0][1])], changes(old, new), cache,
                   base.forward(*new,*part), 1., diagnostics=True)
    assert bool(result[0]) and bool(result[1]) and not bool(result[4] | result[5])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--device", choices=("cpu","cuda"), default="cpu")
    p.add_argument("--digits", type=Path)
    p.add_argument("--suite", choices=("all","digits","wide"), default="all")
    p.add_argument("--seeds", type=int,nargs="+",default=[19,37,83])
    p.add_argument("--steps", type=int,nargs="+",default=[1,4,16])
    p.add_argument("--threads",type=int,default=1)
    p.add_argument("--batch",type=int,default=512)
    p.add_argument("--width",type=int,default=384)
    p.add_argument("--warmup",type=int,default=2)
    p.add_argument("--repeats",type=int,default=5)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if min(a.threads,a.batch,a.width,a.repeats,*a.steps)<1 or a.warmup<0:
        p.error("invalid size, steps or timing counts")
    torch.set_num_threads(a.threads)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    device=torch.device(a.device)
    with torch.inference_mode():
        gate_control(device)
        report=dict(schema=1,platform=platform.platform(),torch=torch.__version__,numpy=np.__version__,
                    device=str(device),cuda_name=torch.cuda.get_device_name(device) if device.type=="cuda" else None,
                    args={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items()},
                    gate_control_passed=True,fixtures=[run(*f,a,device) for f in drift.fixtures(a)])
    a.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
