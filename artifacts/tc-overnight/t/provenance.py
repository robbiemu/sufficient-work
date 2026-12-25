"""Cross-check supplement pins and cancellation margins outside the decision code."""
import argparse
from fractions import Fraction as F
from math import isclose, isfinite
import json
from layer_report import moments
from selection import HERE, STAGES, digest, file, panel, read, setup, stats


def ratio_check(g,i,j,reported):
    """Recompute the centered gate from exact dyadic Gram cells.

    Report the cancellation margin relative to the larger of each raw and
    pool squared norm. No new acceptance threshold is introduced.
    """
    def entry(a,b):
        assert isclose(g[a][b],g[b][a],abs_tol=1e-10)
        return (F(g[a][b])+F(g[b][a]))/2
    def centered(a,b):
        return entry(a,b)+entry(0,0)-entry(0,b)-entry(a,0)
    a,b,c = centered(i,i),centered(j,j),centered(i,j)
    if min(a,b)<=0:
        assert reported is None
        return dict(ratio=0.,near=None,passed=False,excess=0.)
    assert reported is not None and isfinite(reported)
    assert isclose(float(c*c/(a*b)),reported**2,abs_tol=1e-9)
    assert (c>=0)==(reported>=0) or abs(reported)<1e-14
    passed=c>=0 and 25*c*c>=16*a*b
    assert passed==(reported>=.80)
    ratios=[v/max(entry(u,u),entry(0,0)) for v,u in ((a,i),(b,j))]
    return dict(ratio=float(min(ratios)),near=abs(reported-.8),passed=passed,
                excess=max(0.,float(c*c/(a*b)-1)))


def provenance(running,r):
    cp=r.get("checkpoint")
    ch=r.get("chunks")
    stage,i=r["stage"],r["idx"]
    final=stage=="final"
    exact=final or (stage=="audit" and i>=23)
    assert bool(cp)==(stage=="audit" and i<10)
    assert bool(ch)==(final or (stage=="audit" and i>=10))
    out=dict(idx=i,task=r["subject"],scorer="raw" if not cp else "pair",
             checkpoint_resume=bool(cp and cp["resumed"]),earlier=0,retained=0,
             observer_s=0.,digest_s=0.,repeats_here=[])
    if ch:
        assert ch["current"]==digest(HERE/"night_current.py")
        assert ch["source"]==digest(HERE/"night_chunks.py") and len(bytes.fromhex(ch["key"]))==32
        assert all(v["mode"] in ("head","full") and v["seconds"]>0 for v in ch["repeated_now"])
        out.update(scorer="digest" if exact else "inprocess",repeats_here=ch["repeated_now"],
                   earlier=sum(v["earlier"] for v in ch["parts"].values()))
        if not exact:
            # On these releases each pass was either fresh or wholly saved.
            assert not ch["repeated_now"]
            for key in ("head","full"):
                a=[ch["parts"][key+s]["earlier"] for s in ["-query"]+[f"-{j:02d}" for j in range(16)]]
                assert all(a) or not any(a)
    for key in ("head","full"):
        q=r[key]["query"]
        assert ("factor_sha256" in q)==exact
        if exact:
            assert q["query_source"]==digest(HERE/"night_exact.py")
            assert len(bytes.fromhex(q["factor_sha256"]))==32 and q["query_check_s"]>=0
            out["digest_s"]+=q["query_check_s"]
    assert ("retention" in r)==final
    if final:
        rt=r["retention"]
        assert rt["source"]==digest(HERE/"night_keep.py") and rt["previous"]==running
        assert rt["limit"]==80*(1<<30) and rt["kept"]==(rt["bytes"]>0)
        assert rt["review_s"]>=0 and 0<=running+rt["bytes"]<=rt["limit"]
        out.update(retained=rt["bytes"],retention_check_s=rt["review_s"])
        _,out["sum_error"],out["observer_s"]=moments(r)
    direct=r["direction"]
    check=ratio_check(direct["gram"],1,2,direct["centered"])
    assert check["passed"]==r["metrics"]["outcomes"]["direction"]
    out.update(**check)
    return out


def report(stages,prefix=False):
    d=setup()
    result={}
    for stage in stages:
        records=[]
        running=0
        for i in range(len(d[stage])):
            p=file(stage,i)
            if prefix and not p.exists():
                break
            checked=panel(d,stage,i)
            raw=read(p)
            rec=provenance(running,raw)
            assert rec["task"]==checked["task"]
            running+=rec["retained"]
            records.append(rec)
        result[stage]=dict(n=len(records),retained=running,rows=records,
                           cancellation=stats([r["ratio"] for r in records]),
                           max_excess=max([r["excess"] for r in records]+[0.]),
                           dist_to_cutoff=stats([r["near"] for r in records]),
                           observer_s=sum(r["observer_s"] for r in records),
                           digest_s=sum(r["digest_s"] for r in records))
    return result


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    ap=argparse.ArgumentParser()
    ap.add_argument("--audit-only",action="store_true")
    ap.add_argument("--prefix",action="store_true")
    a=ap.parse_args()
    print(json.dumps(report(STAGES[:2] if a.audit_only else STAGES,a.prefix),
                     indent=2,sort_keys=True,allow_nan=False))
