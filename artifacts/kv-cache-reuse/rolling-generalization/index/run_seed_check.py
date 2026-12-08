"""Estimate adaptive first-entry demand over 64 separate coordinate-PCG tapes per history.

This replication targets the end of the middle layer in every input cell. It
recomputes its threshold on each tape; the fixed-level redraw is a different
quantity. Both head arms see identical marks; all reported uncertainty here
is over pseudo-random tapes at a single fixed native input.
"""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np

from replay_index import (GRID, MODELS, PAGE, decode, digest_file, norm_bounds, seed_for,
                          stop_one, write)


def replay(raw,rec,out):
    with gzip.open(rec,"rt") as f:
        row=json.load(f)["rows"][-1]
    n,m,H=row["n"],row["m"],row["head_count"]
    assert row["group"]==0 and row["offset"]==383
    with np.load(raw,allow_pickle=False) as f:
        q=decode(f["q"][-1,:H]); k=decode(f["k"][:n,0]); v=decode(f["v"][:n,0])
    assert digest_file(raw)==row["input_sha256"]
    normsq=np.einsum("ij,ij->i",v,v)
    vmax=float(norm_bounds(v[:m])[1].max())
    logits=q @ k.T / np.sqrt(k.shape[1])
    w=np.exp(logits-logits.max(1)[:,None])
    ident=(row["model"],row["workload"],row["nominal"],row["layer"],row["group"],row["position"])
    traces=[]
    for j in range(3,67):
        seed=np.random.SeedSequence(seed_for(ident,j))
        u=1.-np.random.Generator(np.random.PCG64(seed)).random(m)
        heads=[stop_one(wh,v,normsq,m,u,vmax) for wh in w]
        arms={}
        for arm in ("li","entry"):
            levels=[h[arm] for h in heads]
            stopped=all(lev is not None for lev in levels)
            js=np.array([len(GRID)-1 if lev is None else lev for lev in levels])
            threshold=GRID[js,None]
            cutoff=np.minimum(1.,w[:,:m]/threshold).max(0)
            actual=int((w[:,:m]>=threshold*u).any(0).sum())
            arms[arm]=dict(levels=levels,fallback=not stopped,rows=actual if stopped else m,
                           independent_fixed_redraw_before_fallback=float(cutoff.sum()))
        traces.append(dict(replica=j,arms=arms))
    audit={}
    for arm in ("li","entry"):
        a=np.array([t["arms"][arm]["rows"] for t in traces])
        redraw=np.array([t["arms"][arm]["independent_fixed_redraw_before_fallback"] for t in traces])
        audit[arm]=dict(mean_rows=float(a.mean()), min_rows=int(a.min()),max_rows=int(a.max()),
            sample_sd_rows=float(a.std(ddof=1)),sample_se_mean_rows=float(a.std(ddof=1)/np.sqrt(len(a))),
            fixed_redraw_mean_rows=float(redraw.mean()),fallbacks=sum(t["arms"][arm]["fallback"] for t in traces))
    write(out,dict(source_sha256=digest_file(Path(__file__)),source_receipt_sha256=digest_file(rec),
                identity=ident,pool=m,input_sha256=row["input_sha256"],tapes=64,stats=audit,replicas=traces))
    print(row["model"],row["workload"],row["nominal"],round(audit["entry"]["mean_rows"]/m,5),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("raw","rows","out"):
        p.add_argument(k,type=Path)
    args=p.parse_args()
    for model,(L,_,_) in MODELS.items():
        layer=(L-1)//2
        for case in sorted((args.rows/model).glob("*/")):
            rec=case/f"layer_{layer:02d}.json.gz"
            if not rec.exists():
                continue
            raw=args.raw/model/case.name/f"layer_{layer:02d}.npz"
            out=args.out/f"{model}-{case.name}.json.gz"
            if out.exists():
                with gzip.open(out,"rt") as f:
                    prev=json.load(f)
                if prev["source_sha256"]==digest_file(Path(__file__)) and prev["source_receipt_sha256"]==digest_file(rec):
                    continue
            replay(raw,rec,out)


if __name__=="__main__":
    main()
