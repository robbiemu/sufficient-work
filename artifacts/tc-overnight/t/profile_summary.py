"""Aggregate fixed diagnostics. Compute from the per-subject profile output only."""
import argparse
import json
from pathlib import Path
from selection import ROOT, digest, file, read, setup, stats


def rank_view(rows,name):
    out={}
    for label in rows[0][name]:
        valid=[r[name][label] for r in rows if r[name][label] is not None]
        out[label]=dict(defined=len(valid),sets=sum(r["exact_set"] for r in valid),
                        orders=sum(r["exact_order"] for r in valid),
                        top=sum(r["overlap"]>=12 for r in valid),
                        kendall=sum(r["inversions"]<=504 for r in valid),
                        recall=stats([r["recall"] for r in valid]),
                        tau=stats([r["tau"] for r in valid]),
                        matching=stats([r["matching"]/16 for r in valid]))
    return out


def review(rows):
    d=setup()
    assert 1<=len(rows)<=26
    tests=[]
    for i,r in enumerate(rows):
        assert (r["subject"],r["idx"],r["panel"])==(d["final"][i],i,digest(file("final",i)))
        p=read(file("final",i))
        assert r["through"]["tied"]["exact_order"]==r["same_full"]
        assert r["through_head"]["readout"]["exact_order"]==r["same_head"]
        if r["same_head"]:
            assert r["through"]["readout"]["overlap"]==p["metrics"]["ranking"]["overlap"]
            assert r["through"]["readout"]["inversions"]==p["metrics"]["ranking"]["inversions"]
        strict,broad=r["mild"],r["all"]
        if broad["defined"]:
            assert strict["defined"]
            assert strict["possible"]<=broad["possible"]
            assert strict["max_displaced"]<=broad["max_displaced"]
        for name in ("all","mild"):
            a=r[name]
            if a["defined"]:
                if r["same_full"]:
                    assert p["metrics"]["ranking"]["inversions"]<=a["possible"]
                    assert 16-p["metrics"]["ranking"]["overlap"]<=a["max_displaced"]
                assert a["exact_set"]==(a["cross"]==0)
        tests.append({k:p["direction"][k] is not None and p["direction"][k]>=.8 for k in ("raw","centered")})
    profiles={k:rank_view(rows,k) for k in ("through","through_head","solo","solo_head","omit","omit_head")}
    metrics={}
    for family in ("all","mild"):
        a=[r[family] for r in rows]
        z=[v for v in a if v["defined"]]
        flags={k:sum(t[k] for t in a) for k in ("exact_order","exact_set","order","top")}
        metrics[family]=dict(**flags,defined=len(z),
                    total_interior_only=sum(t["interior_only"] for t in z),
                    by_subject={k:[r["subject"] for r in rows if r[family][k]] for k in flags},
                    **{k:stats([t[k] for t in z])
                       for k in ("possible","cross","interior_only","max_displaced","tau_floor","recall_floor")})
    movement={}
    for mode in ("centered","raw"):
        movement[mode]={}
        for family in ("ordinary","all","mild"):
            values=[r["updates"][mode][family] for r in rows]
            movement[mode][family]=dict(defined=sum(v["defined"] for v in values),
                passes=sum(v["passes"] for v in values),
                subcritical=[r["subject"] for r,v in zip(rows,values,strict=True) if not v["passes"]],
                differs=sum(a[mode]!=v["passes"] for a,v in zip(tests,values,strict=True)),
                only_interior=sum(bool(v["witness"] and v["witness"][0]!=v["witness"][1]) for v in values),
                violations=sum(v.get("cauchy_violations",0) for v in values))
    return dict(total=len(rows),planned=26,profiles=profiles,rank=metrics,update=movement,
                copy_s=sum(r["observer_s"] for r in rows),
                scalar_cauchy_violations=sum(r["scalar_cauchy_violations"] for r in rows),
                worst_reduction=max(r["reduction_error"] for r in rows),
                head_difference=[r["subject"] for r in rows if not r["same_head"]],
                full_difference=[r["subject"] for r in rows if not r["same_full"]])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    ap=argparse.ArgumentParser()
    ap.add_argument("profile",nargs="?",type=Path,default=ROOT/"reports/layers.json")
    args=ap.parse_args()
    print(json.dumps(review(read(args.profile)),sort_keys=True,indent=2,allow_nan=False))
