"""Recompute the length-mixture precheck, exact dyadic grid and conditional costs."""
from collections import Counter
from fractions import Fraction as F
from math import fsum, isfinite
from pathlib import Path
import argparse
import json

from selection import HERE, STAGES, digest, file, read, setup, stats, totals
from mixture import Score, outcomes, precheck

FOLDER=HERE/"mixtures"
DIRECT=("full_checks_s","full_order_s")
EXTRA=("head_checks_s","head_order_s","gate_s","evaluation_s")
WALL=("encode_and_sort_s","probe_s","full_gram_s","head_gram_and_release_s")


def grid(g):
    """Independently sort the grid by a signed squared key. Smaller indices win ties."""
    def key(i):
        a,b=64-i,i
        q=a*F(g[0][1])+b*F(g[0][2])
        n=a*a*F(g[1][1])+2*a*b*F(g[1][2])+b*b*F(g[2][2])
        assert n>0
        return q*abs(q)/n
    return sorted(range(65),key=key,reverse=True)


def trial(z,ref,stage,i,name,pos):
    assert (z["stage"],z["idx"],z["subject"],z["pos"])==(stage,i,name,pos)
    run=z["run"]
    assert run["driver"]==digest(HERE/"night_mixture.py")
    assert run["scorer"]==digest(HERE/"night_score.py") and run["decisions"]==digest(HERE/"mixture.py")
    assert run["first"]<=pos<run["through"]<=57
    for k in ("revision","checkpoint","threads","draw_sha256","panels_sha256","guard_sha256",
              "data_sha256","label_ids","num_params","torch","transformers"):
        assert run[k]==ref["run"][k]
    assert z["inputs"]==ref["inputs"] and z["subject"]==ref["subject"]
    assert [v["count"] for v in z["gradients"]]==[1,4,4]
    lengths=z["lengths"]
    assert len(lengths)==64 and min(lengths)>0
    ids=sorted(range(64),key=lambda j:(lengths[j],j))
    assert z["ids"]==[ids[:4],ids[-4:]]
    assert all(0<=z[k]<z["wall_s"] for k in WALL)
    assert 0<z["peak_kib"]<=8388608 and run["setup_s"]>0
    out=dict(name=name,stage=stage,idx=i,pos=pos,peak=z["peak_kib"],
             setup_key=(run["first"],run["through"],run["setup_s"]),
             lengths=[[lengths[i] for i in group] for group in z["ids"]],
             actual=z["wall_s"])
    d=z["decision"]
    g=z["grams"]
    for k in ("head","full"):
        assert g[k][0][0]==ref[k]["query"]["norm2"]
        assert all(isfinite(x) for row in g[k] for x in row)
    scores={}
    for k in ("full","head"):
        try:
            scores[k]=Score.from_gram(g[k])
        except ValueError as exc:
            assert not d["valid"] and d["reason"]==k+" "+str(exc)
            if k=="head":
                assert d["fallback"]==grid(g["full"])
            return dict(**out,valid=False,reason=d["reason"])
    gate=precheck(scores["head"],scores["full"])
    result=outcomes(scores["head"],scores["full"],gate)
    assert d["valid"] and d["gate"]==gate and d["exact"]==result
    for k in ("head","full"):
        assert result[k]==grid(g[k])
    for k in DIRECT+EXTRA:
        assert 0<=d[k]<=z["wall_s"]
    measured={k:z[k] for k in WALL}
    measured.update({k:d[k] for k in DIRECT+EXTRA})
    measured["other"]=z["wall_s"]-fsum(measured.values())
    assert measured["other"]>=-1e-8
    common=z["encode_and_sort_s"]+z["probe_s"]+z["full_gram_s"]+d["full_checks_s"]
    both=common+z["head_gram_and_release_s"]+d["head_checks_s"]+d["gate_s"]
    times=dict(common=common,direct=common+d["full_order_s"],
               direct_with_release_bound=common+d["full_order_s"]+z["head_gram_and_release_s"],
               gate_order=both+(d["head_order_s"] if gate["certify_order"] else d["full_order_s"]),
               gate_direction=both+(d["head_order_s"] if gate["certify_direction"] else d["full_order_s"]),
               order_fallback=d["full_order_s"]*int(not gate["certify_order"]),
               direction_fallback=d["full_order_s"]*int(not gate["certify_direction"]))
    return dict(**out,valid=True,measured=measured,times=times,
                rank_ok=result["overlap"]>=12,kendall_ok=result["inversions"]<=520,
                head_shape=gate["signature"][0][0],full_shape=gate["signature"][1][0],
                order_ok=gate["certify_order"],direction_ok=gate["certify_direction"],
                exact=result["exact_order"],tau=result["tau"],recall=result["recall"],
                centered=result["centered"],sides=gate["sides"])


def summary(rows):
    v=[r for r in rows if r["valid"]]
    out=dict(attempts=len(rows),valid=len(v),invalid=[r["name"] for r in rows if not r["valid"]],
             actual=fsum(r["actual"] for r in rows),probes=9*len(rows))
    if not v:
        return out
    for key in ("rank_ok","kendall_ok","exact","order_ok","direction_ok"):
        out[key]=sum(r[key] for r in v)
    out.update(positive=sum(r["centered"]==1 for r in v),
               negative=sum(r["centered"]==-1 for r in v),
               undefined=sum(r["centered"] is None for r in v),
               order_wrong=sum(r["order_ok"] and not r["exact"] for r in v),
               direction_wrong=sum(r["direction_ok"] and r["centered"]!=1 for r in v),
               order_only=sum(r["order_ok"] and not r["direction_ok"] for r in v),
               direction_only=sum(r["direction_ok"] and not r["order_ok"] for r in v),
               shapes=dict(Counter(r["head_shape"]+" / "+r["full_shape"] for r in v)),
               tau=stats([r["tau"] for r in v]),recall=stats([r["recall"] for r in v]),
               times=totals([r["times"] for r in v]),measured=totals([r["measured"] for r in v]))
    return out


def study(prefix=False):
    d=setup()
    all_tasks=[(stage,i,name) for stage in STAGES for i,name in enumerate(d[stage])]
    rows=[]
    for pos,(stage,i,name) in enumerate(all_tasks):
        p=FOLDER/f"mixture-{pos:02d}.json"
        if prefix and not p.exists():
            break
        ref=read(file(stage,i))
        a=trial(read(p),ref,stage,i,name,pos)
        rows.append(dict(**a,receipt=digest(p),panel=digest(file(stage,i))))
    assert len(list(FOLDER.glob("mixture-*.json")))==len(rows)>0
    groups=sorted(set(x["setup_key"] for x in rows))
    out={k:summary([r for r in rows if r["stage"]==k]) for k in STAGES}
    return dict(tasks=len(rows),total=summary(rows),stages=out,rows=rows,
                setup_groups=len(groups),setup_s=fsum(g[2] for g in groups),
                peak=max(r["peak"] for r in rows))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    ap=argparse.ArgumentParser()
    ap.add_argument("--prefix",action="store_true")
    args=ap.parse_args()
    print(json.dumps(study(args.prefix),sort_keys=True,indent=2,allow_nan=False))
