#!/usr/bin/env python3
"""Terminal demand screen for supports that include the frozen row marks."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

import numpy as np

WIDTHS = (16, 32, 64, 128, 256, 512)
D = 128


def groupmax(x, width):
    return np.maximum.reduceat(x, np.arange(0,x.shape[-1],width), axis=-1)


def count(upper, pivot, threshold, width, pool):
    active = (upper >= (pivot + threshold)[:, None]).any(axis=0)
    starts = np.arange(0, pool, width)
    rows = np.minimum(width,pool-starts)
    return dict(blocks=int(active.sum()),rows=int(rows[active].sum()))


def screen(h, q, k, marks, stops, book, m):
    qscore = q @ k.T / math.sqrt(D)
    pivot = qscore.max(1)
    level = np.log(2.0)*(-np.asarray(stops)/4)
    z = -np.log(marks)
    assert z.shape==(m,) and np.isfinite(z).all()
    coarse = h.frontier_width(m)
    centers = np.empty((m,D),dtype=float)
    for i in range(0,m,coarse):
        j=min(i+coarse,m)
        centers[i:j] = k[i:j].mean(0).astype("<f2")
    delta = k[:m]-centers
    center_score = (q@centers.T)/math.sqrt(D)
    raw = np.frombuffer(book,h.POLY,count=1)[0]
    coeff = h.coeffs(q,book)
    quantization = 2.0**h.STAT_SHIFT
    marked, nom, exact = [],[],[]
    f_lam, f_rad, f_err = [],[],[]
    # A candidate cap uses the same phase-aware representation as the
    # matched conditional reader. These dot and support reductions are
    # nominal feasibility diagnostics; physical evaluation is separate.
    for head, (li,u,e) in enumerate(coeff):
        a=np.ldexp(raw["a"][head].astype(float),-h.BASIS_SHIFT)
        M=np.ldexp(raw["M"][head].astype(float),-h.BASIS_SHIFT)
        lam=np.ldexp(float(li),-h.QCOEF_SHIFT)
        s=np.ceil((delta@a)*quantization)/quantization
        r=np.ceil(np.linalg.norm(delta@M,axis=1)*quantization)/quantization
        # Charge the exact query reconstruction remainder at the
        # parent-region max-coordinate radius, as the paired reader does.
        d=np.repeat(groupmax(abs(delta).max(axis=1)[None,:],coarse)[0],coarse)[:m]
        score=center_score[head]+(lam*s+u*r+e*d)/math.sqrt(D)
        assert (score>=qscore[head,:m]-1e-12).all()
        nominal_score=qscore[head,:m]
        marked.append(score+z)
        nom.append(score)
        exact.append(nominal_score+z)
        f_lam.append(lam)
        f_rad.append(u)
        f_err.append(e)
    marked,nom,exact=map(np.stack,(marked,nom,exact))
    arms=[]
    for width in WIDTHS:
        largest_mark=groupmax(z[None,:],width)
        arms.append(dict(
            width=width, parents=(m+width-1)//width,
            exact_joint=count(groupmax(exact,width),pivot,level,width,m),
            exact_separate=count(groupmax(qscore[:,:m],width)+largest_mark,pivot,level,width,m),
            paired_joint=count(groupmax(marked,width),pivot,level,width,m),
            paired_separate=count(groupmax(nom,width)+largest_mark,pivot,level,width,m),
            theoretical_pivot=count(groupmax(qscore[:,:m],width),pivot,np.zeros(len(q)),width,m),
            paid_geometric_pivot=count(groupmax(nom,width),pivot,np.zeros(len(q)),width,m),
        ))
    hits=exact>=((pivot+level)[:,None])
    return dict(arms=arms,exact_hit_counts=hits.sum(1).tolist(),exact_hit_union=int(hits.any(0).sum()),
                lambda_values=f_lam,residual_norm=f_rad,query_remainder_l1=f_err,
                pivot=pivot.tolist(),stops=list(stops),finest_slack_quantiles=np.quantile(nom-qscore[:,:m],[0.,.5,.95,1.],axis=1).tolist())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","raw","config","out"):
        p.add_argument(name,type=Path)
    p.add_argument("--lengths",nargs="+",type=int,default=(16384,32768,65536))
    p.add_argument("--external",choices=("all","ruler"),default="ruler")
    args=p.parse_args()
    root=args.repo/"artifacts/kv-cache-reuse/rolling-pilots"
    sys.path.insert(0,str(root/"regional-hull/hull"))
    import paired_hull as h
    h.configure(args.repo,args.config)
    ledger=root/"bound-slack/ladder/ladder-pg19-v2.json"
    cases=json.loads(ledger.read_bytes())["cases"]
    captures={}
    for case in cases:
        n=case["nominal"]
        if n not in args.lengths:
            continue
        archive=args.raw/f"pg19-{n}"/"layer_17.npz"
        assert h.ph.prior.digest(archive)==case["archive_sha256"]
        phases=(n-448,n-65)
        cal=tuple(x for x in h.ph.CAL if x.startswith("ruler-")) if args.external=="ruler" else h.ph.CAL
        assert f"pg19-{n}" not in cal
        books=h.learn(args.raw,phases,cal)
        with np.load(archive,allow_pickle=False) as z:
            k=h.ph.prior.decode(z["k"][:,0])
            q=h.ph.prior.decode(z["q"][:,:4])
            assert tuple(z["query_positions"][[0,383]])==phases
        results=[]
        for phase,ref in enumerate(case["rows"]):
            m,off,visible=(ref[x] for x in ("pool","offset","visible"))
            seed=h.p.ref.seed_for(("smollm3","pg19",n,17,0,visible-1),0)
            marks=h.p.ref.ClockForest(h.p.ref.dyadic_roots(m),seed).complete(m)
            assert h.ph.prior.sha(marks.astype("<f8").tobytes())==ref["shared_mark_sha256"]
            result=screen(h,q[off],k[:visible],marks,ref["stops"],books[phase],m)
            result.update(pool=m,offset=off,visible=visible,native_split_K_B=ref["split"]["query_K_B"])
            results.append(result)
            print(n,off,result["lambda_values"],result["residual_norm"],
                  [(a["width"],a["paired_separate"]["blocks"],a["paired_joint"]["blocks"],a["exact_joint"]["blocks"])
                   for a in result["arms"]],flush=True)
        captures[str(n)]=results
    data=dict(scope="terminal reference limits and dense input; no paid byte or arithmetic claim", results=captures,
              source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),calibration=list(cal))
    args.out.write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    assert __debug__
    main()
