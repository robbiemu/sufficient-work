#!/usr/bin/env python3
"""Compare shared pivots to chunked and reduced-precision dense head scoring."""

import argparse
import json
from pathlib import Path

import numpy as np
import torch
from torch.nn.functional import linear

from replay_tc_shared_pivots import audit_scores, residual, scores
from replay_tc_t2_integer import interval_from_logits, norm, profile


def read_cutoffs(path, queries, offsets, mean=False):
    for line in path.read_text().splitlines():
        row = json.loads(line)
        if mean and row.get("kind") == "bundle" and row["q"] in queries and row["offset"] in offsets:
            for label, cutoff in row["cutoffs"].items():
                yield dict(row, cut=label, thresholds=[cutoff])
        if not mean and row.get("method") == "dense" and row["q"] in queries and row["offset"] in offsets:
            yield row

def load(path, device):
    with np.load(path, allow_pickle=False) as data:
        def get(name):
            return torch.as_tensor(data[name], device=device)
        w, x, v = (get(k).float() for k in ("W", "candidate_h", "validation_h"))
        b = get("b").float() if "b" in data else None
        y, vy = get("candidate_labels").long(), get("validation_labels").long()
    return w, b, x, y, v, vy


def ready_matrix(matrix, dtype):
    packed = matrix.to(dtype)
    if not torch.isfinite(packed).all():
        raise ValueError(f"Nonfinite input after casting to {dtype}")
    return packed


def low_logits(inputs, weights, bias):
    if inputs.device.type == "cuda":
        values = torch.mm(inputs, weights.T, out_dtype=torch.float32)
    else:
        # Widen the packed operands before the product to keep FP32 output precision.
        values = torch.mm(inputs.float(), weights.float().T)
    return values if bias is None else values + bias


def direct(w, b, u, x, y, v, tau, chunk, precision, packed, mean=False):
    torch.set_float32_matmul_precision("high" if precision == "tf32" else "highest")
    try:
        # Restore highest precision for the small alignment features, matching
        # the stated scoring target independently of the head GEMM mode.
        if precision == "tf32":
            torch.set_float32_matmul_precision("highest")
            h = x @ v.T + int(b is not None)
            torch.set_float32_matmul_precision("high")
        else:
            h = x @ v.T + int(b is not None)
        outputs = []
        for start in range(0, len(x), chunk):
            stop = min(start + chunk, len(x))
            row = x[start:stop]
            if packed is None:
                values = linear(row, w, b)
            else:
                values = low_logits(row.to(packed.dtype), packed, b)
            if precision == "tf32":
                torch.set_float32_matmul_precision("highest")
            pair_scores = scores(values.softmax(dim=1), h[start:stop], u, y[start:stop])
            selected_scores = pair_scores.mean(1, keepdim=True) if mean else pair_scores
            outputs.append(selected_scores > tau)
            if precision == "tf32":
                torch.set_float32_matmul_precision("high")
        return torch.cat(outputs)
    finally:
        torch.set_float32_matmul_precision("highest")


def guarded(b, x, xp, y, v, vy, u64, tau, packed, error, packed_norm, chunk):
    # Bound the real input conversion separately from float32 accumulation.
    # Tensor-core accumulation is treated under its usual float32 error
    # model, with an independent device FP64 score audit outside the timer.
    pr = u64.float()
    hd = (x.double() @ v.double().T + int(b is not None)).float()
    shift = (u64[:, y].T - (y[:, None] == vy[None, :]).to(u64.dtype)).float()
    gamma = 4 * x.shape[1] * torch.finfo(torch.float32).eps
    xnorm = norm(x.double())
    rep_norm = norm(xp.double())
    dx = norm(x.double() - xp.double())
    accept, seen = [], []
    for start in range(0, len(x), chunk):
        stop = min(start + chunk,len(x))
        center = low_logits(xp[start:stop],packed,b)
        radius = xnorm[start:stop, None]*error[None,:]
        radius += (dx[start:stop] + gamma*rep_norm[start:stop])[:,None]*packed_norm[None,:]
        radius = radius.float()
        radius += 16*torch.finfo(torch.float32).eps*(center.abs()+radius+1)
        yes, complete, _, _ = interval_from_logits(center,radius,pr,vy,hd[start:stop],
                                                     shift[start:stop],tau.float())
        accept.append(yes)
        seen.append(complete)
    return torch.cat(accept), torch.cat(seen)


def emit(obj):
    print(json.dumps(obj, allow_nan=False), flush=True)


@torch.inference_mode()
def run(args):
    dev = torch.device(args.device)
    torch.set_num_threads(1)
    torch.set_float32_matmul_precision("highest")
    w, b, x, y, v, vy = load(args.trace, dev)
    planned = list(read_cutoffs(args.reference, args.queries, args.offsets, args.mean_reference))
    if not planned:
        raise ValueError("Reference has no matching dense cutoffs")
    work = {f"weight_{name}": lambda kind=kind: ready_matrix(w,kind)
            for name, kind in (("fp16",torch.float16),("bf16",torch.bfloat16))}
    work["weight_fp64"] = w.double
    pack_time, packs = profile(dev, work, min(3,args.repeats))
    f64 = packs["weight_fp64"]
    b64 = None if b is None else b.double()
    thin = packs["weight_fp16"]
    thin_error = norm(w.double()-thin.double())
    thin_norm = norm(thin.double())
    used = sorted({idx for case in planned for idx in case["query_ids"]})
    gold = audit_scores(w,b,x,y,v[used],vy[used])
    emit({"kind":"setup","trace":args.trace.name,"rows":len(x),"classes":len(w),"repeats":args.repeats,
          "device":str(dev),"torch":torch.__version__,"physical_queries":used,
          "chunks":args.batches,"pack_timings":pack_time,"mean_validation_gradient":args.mean_reference,
          "packed_weight_bytes":{key:p.numel()*p.element_size() for key,p in packs.items()}})

    for case in planned:
        ids = case["query_ids"]
        vv, yy = v[ids], vy[ids]
        tau = x.new_tensor(case["thresholds"])
        reference_score = gold[:,[used.index(i) for i in ids]]
        if args.mean_reference:
            reference_score = reference_score.mean(1, keepdim=True)
        expected = reference_score > tau.double()
        uv = residual(vv,yy,w,b)
        p64 = linear(vv.double(),f64,b64).softmax(1)

        def repaired(chunk):
            xp = x.to(torch.float16)
            out, seen = guarded(b,x,xp,y,vv,yy,p64,tau,thin,thin_error,thin_norm,chunk)
            pending = torch.where(~seen.all(1))[0]
            if len(pending):
                xx = x[pending].double()
                pv = linear(xx,f64,b64).softmax(1)
                kk = xx @ vv.double().T + int(b is not None)
                offset = p64[:,y[pending]].T - (y[pending,None]==yy[None,:]).to(p64.dtype)
                truth = kk*(pv @ p64.T - pv[:,yy] - offset)
                out[pending] = torch.where(seen[pending],out[pending],truth>tau.double())
            return out, seen, len(pending)

        ops = {}
        for raw in args.batches:
            chunk = min(raw,len(x))
            for name, packed in (("fp32",None),("tf32",None),("fp16",thin),("bf16",packs["weight_bf16"])):
                ops[f"{name}_{chunk}"] = lambda name=name, packed=packed, size=chunk: direct(
                    w,b,uv,x,y,vv,tau,size,name,packed,args.mean_reference)
            if raw==args.batches[-1] and not args.mean_reference:
                ops[f"fp16_bound_{chunk}"] = lambda size=chunk: repaired(size)
        timing, choices=profile(dev,ops,args.repeats)
        for name, choice in choices.items():
            seen, pending = None, None
            if isinstance(choice,tuple):
                choice, seen, pending = choice
            incorrect = choice!=expected
            emit({"kind":"result","trace":args.trace.name,"q":case["q"],"offset":case["offset"],"cut":case["cut"],
                  "method":name,"timing":timing[name],"accepted_fp64":expected.sum(0).tolist(),
                  "accepted":choice.sum(0).tolist(),"fp64_disagreements":int(incorrect.sum()),
                  "early_fp64_disagreements":None if seen is None else int((incorrect & seen).sum()),
                  "fallback_rows":pending,"thresholds":case["thresholds"]})


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace",type=Path,required=True)
    parser.add_argument("--reference",type=Path,required=True)
    parser.add_argument("--device",choices=["cuda","cpu"],default="cuda")
    parser.add_argument("--queries",nargs="+",type=int,default=[4,16])
    parser.add_argument("--offsets",nargs="+",type=int,default=[0,48])
    parser.add_argument("--batches",nargs="+",type=int,default=[256,576,1152])
    parser.add_argument("--mean-reference", action="store_true", help="Use scalar cutoffs from the mean-gradient replay")
    parser.add_argument("--repeats",type=int,default=5)
    args=parser.parse_args()
    if min(args.batches+[args.repeats])<1:
        parser.error("Counts and repeats must be positive")
    run(args)
