"""Prospective length-balance diagnostics using only two batches and a query."""
import argparse
from pathlib import Path
import resource
from time import perf_counter

import torch

from night_data import SCRIPTS, describe, digest, dump, encode, prepare, load_model
from night_guard import poll
from night_score import evaluate
from mixture import Score, precheck, outcomes


def endpoints(enc):
    """Indices refer to the original 64 candidates, excluding the query."""
    assert len(enc) == 65
    ids = sorted(range(64),key=lambda i:(enc[i+1][2],i))
    return [ids[:4],ids[-4:]]


def gram(factors):
    """Each off-diagonal block is contracted once and mirrored by definition."""
    out = [[None]*3 for _ in range(3)]
    for i,b in enumerate((1,4,4)):
        for j in range(i,3):
            poll()
            entries = []
            for k in range(b):
                single = factors[i] if not i else factors[i].one(k)
                entries.append(factors[j].dot(single))
                del single
            block = torch.cat(entries)
            assert block.numel() == b*(1 if not j else 4) and block.dtype == torch.float64
            if not torch.isfinite(block).all():
                raise ArithmeticError("nonfinite contraction")
            out[i][j] = out[j][i] = block.mean().item()
    return out


def decisions(grams):
    """Always measure the exact grid order, including on precheck failure."""
    t = perf_counter()
    # The factory reads the stored binary64 entries as exact rationals.
    try:
        full = Score.from_gram(grams["full"])
    except ValueError as err:
        return dict(valid=False,reason="full "+str(err))
    checked = perf_counter()
    try:
        head = Score.from_gram(grams["head"])
    except ValueError as err:
        return dict(valid=False,reason="head "+str(err),fallback=full.order(65))
    checked_both = perf_counter()
    gate = precheck(head,full)
    after = perf_counter()
    # Time the two complete orders separately for the common-Gram comparison.
    f = full.order(65)
    full_end = perf_counter()
    h = head.order(65)
    head_end = perf_counter()
    exact = outcomes(head,full,gate)
    assert exact["head"] == h and exact["full"] == f
    return dict(valid=True, gate=gate, exact=exact, full_checks_s=checked-t,
                head_checks_s=checked_both-checked, gate_s=after-checked_both,
                full_order_s=full_end-after, head_order_s=head_end-full_end,
                evaluation_s=perf_counter()-head_end)


def subject(model,data,code,meta,name):
    start = perf_counter()
    raw = data["panels"][name]
    enc = encode(raw[:1]+raw[4:],code,meta["label_ids"])
    ids = endpoints(enc)
    batches = [enc[:1], *[[enc[i+1] for i in group] for group in ids]]
    ready = perf_counter()
    calls,full = [],[]
    for batch in batches:
        poll()
        capture,times = evaluate(model,batch,True)
        full.append(capture)
        calls.append(times)
    eval_end = perf_counter()
    f = gram(full)
    full_end = perf_counter()
    h = gram([g.emb.readout for g in full])
    del capture, full
    after = perf_counter()
    grams = dict(full=f,head=h)
    decision = decisions(grams)
    stats = dict(subject=name,ids=ids,lengths=[e[2] for e in enc[1:]],inputs=describe(enc),
                 gradients=calls,grams=grams,decision=decision,encode_and_sort_s=ready-start,
                 probe_s=eval_end-ready,full_gram_s=full_end-eval_end,head_gram_and_release_s=after-full_end,
                 wall_s=perf_counter()-start,peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    return stats


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--first",type=int,required=True)
    parser.add_argument("--count",type=int,required=True)
    parser.add_argument("--output",type=Path,default=Path("receipt"))
    args = parser.parse_args()
    start = perf_counter()
    root, data, draws, code, meta = prepare("data/panels.json",SCRIPTS/"draws.json")
    tasks = [(stage,i,name) for stage in ("development","audit","final")
             for i,name in enumerate(draws[stage])]
    end = args.first+args.count
    assert 0 <= args.first < end <= len(tasks) == 57
    model = load_model(root,meta)
    meta.update(first=args.first,through=end,driver=digest(__file__),scorer=digest(SCRIPTS/"night_score.py"),
                decisions=digest(SCRIPTS/"mixture.py"),setup_s=perf_counter()-start)
    for pos in range(args.first,end):
        poll()
        dest = args.output/f"mixture-{pos:02d}.json"
        if dest.exists():
            raise FileExistsError(dest)
        stage,i,name = tasks[pos]
        record = subject(model,data,code,meta,name)
        record.update(stage=stage,idx=i,pos=pos,run=meta)
        dump(dest,record)
        print(dest.name,name,round(record["wall_s"],3),record["peak_kib"],digest(dest),flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
