#!/usr/bin/env python3
"""Compare checkpoint certificates with the existing T3 current-only certificate."""
import argparse
import json
from pathlib import Path

import numpy as np
import torch

import replay_tc_t3 as base
import replay_tc_t3_drift as drift
import replay_tc_t3_drift_forward as observed
import replay_tc_t3_drift_gates as gate


def autograd_scores(model, part):
    """Materialize every per-example tensor gradient in short independent chunks."""
    def loss(parameters, x, y):
        weights, biases = parameters
        for w, b in zip(weights[:-1], biases[:-1], strict=True):
            x = torch.nn.functional.linear(x, w, b).relu()
        logits = torch.nn.functional.linear(x, weights[-1], biases[-1])
        return torch.logsumexp(logits, 0) - logits.gather(0, y[None])[0]

    with torch.inference_mode(False):
        parameters = tuple(tuple(v.clone() for v in block) for block in model)
        gradient = torch.func.vmap(torch.func.grad(loss), in_dims=(None, 0, 0))
        sums = []
        for x, y in base.batch_data(part, 32):
            blocks = gradient(parameters, x.clone().double(), y.clone())
            sums.append(sum(v.square().reshape(len(x), -1).sum(1) for group in blocks for v in group))
        return torch.cat(sums)


def run(name, anchor, datasets, unused_lr, args):
    train, val, pool = datasets
    anchor64 = drift.snapshot(anchor, "cpu", torch.float64)
    val_s = drift.scores(anchor64, (val[0].double(),val[1])).numpy()
    qs = (.1,.5,.9)
    cuts = [float(np.float32(np.quantile(val_s,q))) for q in qs]
    parts = base.batch_data(pool,args.batch)
    old64 = [drift.scores(anchor64,(x.double(),y)) for x,y in parts]
    cache = [gate.prepare(anchor,p,"energy") for p in parts]
    gains = [None] + [drift.op_bound(w) for w in anchor[0][1:]]
    device = torch.device("cpu")
    cases, autograd = [], []
    for lr in args.rates:
        for step, current in drift.continuation(anchor,train,args.steps,lr,False):
            current64 = drift.snapshot(current, "cpu", torch.float64)
            refs = [drift.scores(current64, (x.double(),y)) for x,y in parts]
            direct = [autograd_scores(current64, part) for part in parts]
            relative = max(float(((r - a).abs() / a.abs().clamp_min(1)).max())
                           for r, a in zip(refs, direct, strict=True))
            for cut in cuts:
                base.audit_decisions([r > cut for r in refs], [a > cut for a in direct])
            if relative > 1e-10:
                raise ArithmeticError(f"explicit gradient discrepancy {relative}")
            autograd.append(dict(lr=lr, steps=step, rows=sum(len(a) for a in direct),
                                 max_relative_score_difference=relative))
            dw = observed.changes(anchor,current)
            k2, refresh_ms = base.measure(lambda: base.spectral_bound_squares(current[0]),device)
            states = [base.forward(*current,*p) for p in parts]
            for q,cutoff in zip(qs,cuts,strict=True):
                tally = dict(current_only=0, energy=0, both=0, energy_only=0,current_only_exclusive=0,
                             union=0,margin_certified_changed_decisions=0,
                             margin_exclusive_changed_decisions=0,staged_reverse_macs=0,energy_reverse_macs=0)
                truths = [r>cutoff for r in refs]
                for state, c, ref, os in zip(states,cache,refs,old64,strict=True):
                    eps = base.GUARD * max(1,abs(cutoff))
                    trace = base.Trace(device)
                    staged = base.staged_decisions(current[0],state,k2,cutoff,trace)
                    _,lo,hi,yes,no = trace.layers[0]
                    stay = yes|no
                    decision,_,_,_,ey,en = gate.reuse(current[0],gains,dw,c,state,"energy",cutoff,True)
                    cert = ey|en
                    base.audit_decisions([decision,staged],[ref>cutoff,ref>cutoff])
                    assert not bool(((lo>cutoff+eps)!=yes).any()) and not bool(((hi<=cutoff-eps)!=no).any())
                    both = cert & stay
                    changed = (ref>cutoff)!=(os>cutoff)
                    for key, bit in (("current_only",stay),("energy",cert),("both",both),("energy_only",cert&~stay),
                                     ("current_only_exclusive",stay&~cert),("union",stay|cert),
                                     ("margin_certified_changed_decisions",cert & changed),
                                     ("margin_exclusive_changed_decisions",cert & changed & ~stay)):
                        tally[key] += int(bit.sum())
                    tally["staged_reverse_macs"] += sum(len(layer[0])*w.numel()
                                     for layer,w in zip(trace.layers[1:],reversed(current[0][1:])))
                    tally["energy_reverse_macs"] += int((~cert).sum())*sum(w.numel() for w in current[0][1:])
                times = drift.timed({"staged_after":lambda:[base.staged_decisions(current[0],s,k2,cutoff) for s in states],
                                     "energy_after":lambda:[gate.reuse(current[0],gains,dw,c,s,"energy",cutoff)
                                         for c,s in zip(cache,states,strict=True)]},truths,device,args)
                cases.append(dict(lr=lr,steps=step,q=q,cutoff=cutoff,tally=tally,times=times,staged_svd_refresh_ms=refresh_ms))
    return dict(name=name,pool_rows=len(pool[0]),cases=cases,explicit_autograd=autograd)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--digits",type=Path,required=True)
    p.add_argument("--seeds",type=int,nargs="+",default=[19,37,83])
    p.add_argument("--steps",type=int,nargs="+",default=[1,4,16])
    p.add_argument("--rates",type=float,nargs="+",default=[0.05,0.2,0.8])
    p.add_argument("--batch",type=int,default=512)
    p.add_argument("--repeats",type=int,default=5)
    p.add_argument("--warmup",type=int,default=2)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    a.suite="digits"
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    torch.set_float32_matmul_precision("highest")
    with torch.inference_mode():
        result=dict(schema=1,torch=torch.__version__,numpy=np.__version__,device="cpu",
                    args={k:str(v) if isinstance(v,Path) else v for k,v in vars(a).items()},
                    fixtures=[run(*f,a) for f in drift.fixtures(a)])
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
