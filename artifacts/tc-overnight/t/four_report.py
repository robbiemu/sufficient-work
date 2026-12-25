"""Audit four-query controls without accessing private tapes or model data."""
import argparse
from fractions import Fraction as F
from math import fsum, isclose, isfinite
from statistics import median
import json

from selection import HERE, digest, file, panel, performance, read, setup, stats, totals
from four_logic import GROUPS, MODES, REQUESTS, compare, lists
from provenance import ratio_check
from layer_report import directions
from theory.trace_alignment import assure

HERE4=HERE/"four"
ADD=("night_current.py","night_chunks.py","night_keep.py","four_logic.py","four_stream.py","night_four.py")
CONTROLS=("one_head","one_label","four_head","four_label")
THRESHOLD=F(4,5)


def moments(canonical,groups,g):
    """Group one matches the original single query. Recover its complement by subtraction."""
    a=set(groups["matched"])
    n,m=64,len(a)
    if m in (0,n):
        return None
    assert a=={j for j,v in enumerate(canonical["labels"][1:]) if v==canonical["labels"][0]}
    j=GROUPS.index("matched")
    pool,first,cross=F(g[0][0]),F(g[j][j]),(F(g[0][j])+F(g[j][0]))/2
    denominator=n-m
    other=(n*n*pool+m*m*first-2*n*m*cross)/(denominator**2)
    distance=(n*n*(pool+first-2*cross))/(denominator**2)
    norms=[F(row[0]) for row in canonical["full"]["rows"]]
    trace=(sum(norms[i] for i in a)-m*first,
           sum(norms[i] for i in set(range(n))-a)-denominator*other)
    return dict(m=m,matched=a,traces=trace,distance=distance)


def trace_check(summary,S,T):
    if summary is None:
        return dict(valid=False,reason="only one label stratum")
    m=summary["m"]
    a=summary["matched"]
    v,L=summary["traces"],summary["distance"]
    if min(*v,L)<0:
        return dict(valid=False,reason="negative trace or mean distance")
    s,t=len(S&a),len(T&a)
    same=S&T
    overlap=(len(same&a),len(same-a))
    known=assure(64,m,16,s,t,L,v,THRESHOLD,overlap)
    quotas=assure(64,m,16,s,t,L,v,THRESHOLD)
    best=min(m,16)
    label_first=assure(64,m,16,best,best,L,v,THRESHOLD)
    assert not quotas or known
    return dict(valid=True,m=m,s=s,t=t,intersection=overlap,fixed=known,quotas=quotas,
                fixed_wrong=False,label_first=label_first,label_first_realized=s==best and t==best)


def audit_clock(r,p):
    times=dict(encoding=r["load_and_encode_s"],check_candidates=r["verify_candidates_s"],
               components=r["components_s"],selection=r["select_s"],masks=r["mask_s"],verify=r["verify_s"])
    for n,q in zip((1,4),r["queries"],strict=True):
        assert q["gradient"]["count"]==n
        times.update({f"q{n}_"+k:q[k] for k in ("eval_s","gram_s","write_s")})
    for name in ("dots","means"):
        t=r[name+"_timing"]
        times.update({name+"_"+k:t[k] for k in ("read_s","math_s")})
    assert all(isfinite(t) and t>=0 for t in times.values())
    journal=r["journal"]
    parts=journal["parts"]
    tags={"query-1","query-4"}|{f"{k}-{i:02d}" for k in ("dot","mean") for i in range(24)}
    assert set(parts)==tags and journal["source"]==digest(HERE/"night_chunks.py")
    assert all(type(z["earlier"]) is bool and min(z["seconds"],z["current_s"])>=0
               and len(bytes.fromhex(z["digest"]))==32 for z in parts.values())
    carried=fsum(b["seconds"] for b in parts.values() if b["earlier"])
    assert isclose(journal["carried_s"],carried,abs_tol=1e-9)
    assert r["wall_s"]+1e-6>=fsum(b["current_s"] for b in parts.values())
    assert r["wall_s"]+carried+1e-6>=fsum(times.values())
    assert r["candidate_factor_bytes"]==p["direction"]["stored_bytes"] and r["digests_per_pass"]==768
    return dict(current=r["wall_s"],prior_pieces=carried,combined=r["wall_s"]+carried,
                reread_factors=2*r["candidate_factor_bytes"],**times)


def audit_grams(r,p):
    parts=r["parts"]
    assert len(parts)==26
    for g in [r["gram"],*parts]:
        assert len(g)==8 and all(len(row)==8 for row in g)
        for i in range(8):
            assert isfinite(g[i][i]) and g[i][i]>=0
            for j in range(8):
                assert isfinite(g[i][j]) and isclose(g[i][j],g[j][i],abs_tol=1e-10)
                assert g[i][j]**2<=g[i][i]*g[j][j]*(1+1e-9)+1e-10
    for i in range(8):
        for j in range(8):
            assert isclose(r["gram"][i][j],fsum(g[i][j] for g in parts),abs_tol=1e-10)
    delta=scaled=0.
    for g,ref in zip([*parts,r["gram"]],[*p["direction"]["parts"],p["direction"]["gram"]],strict=True):
        for i in range(3):
            for j in range(3):
                a,b=g[i][j],ref[i][j]
                assert isclose(a,b,rel_tol=1e-11,abs_tol=1e-10)
                delta=max(delta,abs(a-b))
                scaled=max(scaled,abs(a-b)/max(1.,abs(b)))
    assert r["compare_primary"]==dict(max_abs=delta,max_scaled=scaled)
    for k in MODES:
        for key,n,q in zip(REQUESTS,(1,4),r["queries"],strict=True):
            G=r["query_grams"][k][key]
            assert G==q["gram"][k] and len(G)==n and all(len(v)==n for v in G)
            for i in range(n):
                assert isfinite(G[i][i]) and G[i][i]>0
                for j in range(n):
                    assert isfinite(G[i][j]) and isclose(G[i][j],G[j][i],abs_tol=1e-9)
                    assert G[i][j]**2<=G[i][i]*G[j][j]*(1+1e-9)+1e-10
        for row,ref in zip(r["dots"][k],p[k]["rows"],strict=True):
            assert isclose(ref[1],row[0],rel_tol=1e-10,abs_tol=1e-9)
            for j,score in enumerate(row):
                query=r["query_grams"][k]["four" if j else "one"]
                index=max(0,j-1)
                assert score**2 <= (1+1e-9)*ref[0]*query[index][index]+1e-9


def trial(r,raw,i,checked):
    assert raw["retention"]["kept"]
    assert r["idx"]==i and r["subject"]==checked["task"] and r["canonical"]==checked["sha256"]
    run=r["run"]
    assert run["first"]<=i<run["through"]<=26
    assert run["source"]==dict(**raw["run"]["source"],**{k:digest(HERE/k) for k in ADD})
    for k in ("checkpoint","revision","threads","guard_sha256","draw_sha256","panels_sha256",
              "data_sha256","label_ids","num_params","torch","transformers","batch"):
        assert run[k]==raw["run"][k]
    labels=r["query_labels"]
    assert set(labels)<=set(run["label_ids"]) and r["query_inputs"]["rows"]==4
    assert r["query_inputs"]["answer_counts"]=={str(x):labels.count(x) for x in set(labels)}
    assert 0<r["peak_kib"]<=8388608 and run["setup_s"]>0
    assert r["order"]==list(GROUPS)
    audit_grams(r,raw)
    choices=lists(raw,r["dots"],r["query_grams"],labels)
    assert choices==r["choices"]
    actual=compare(choices["order"],r["gram"])
    assert actual==r["metrics"]
    assert actual["one_head"]["rank"]==raw["metrics"]["ranking"]
    assert actual["one_head"]["passed"]==raw["metrics"]["outcomes"]
    assert actual["one_label"]["rank"]==raw["metrics"]["label_only"]
    groups=choices["sets"]
    used={-1:set()}
    for j,k in enumerate(GROUPS):
        selected=set(groups[k] or groups["pool"])
        assert r["rows_per_group"][j]==len(selected)
        cost=len(selected)
        if j==2 and selected==used[1]:
            cost=0
        if j>=3:
            cost=min(len(selected^w) for w in used.values())
        assert r["multiplied_rows"][j]==cost
        used[j]=selected
    summary=moments(raw,groups,r["gram"])
    modes={}
    for item,data in actual.items():
        ref=item.split("_")[0]+"_full"
        x,y=GROUPS.index(item),GROUPS.index(ref)
        safety=ratio_check(r["gram"],x,y,data["centered"])
        trace=trace_check(summary,set(groups[item]),set(groups[ref]))
        if trace["valid"]:
            trace["fixed_wrong"]=trace["fixed"] and not safety["passed"]
        robust=directions(r["parts"],x,y)
        modes[item]=dict(**data,trace=trace,cancellation=safety,robust=robust)
    proxy=None if summary is None else dict(m=summary["m"],traces=list(map(str,summary["traces"])),
                                            mean_distance2=str(summary["distance"]))
    return dict(name=r["subject"],idx=i,canonical=r["canonical"],setup_key=(run["first"],run["through"],run["setup_s"]),
                peak=r["peak_kib"],seconds=audit_clock(r,raw),primary_dependency=checked["seconds"]["combined"],
                matched=proxy,results=modes,query_label_counts=sorted([labels.count(z) for z in set(labels)]),
                multiplied=sum(r["multiplied_rows"]),original_rows=sum(r["rows_per_group"]),
                agreement=r["compare_primary"],delta=choices["max_abs"])


def summarize(rows,key):
    modes=[r["results"][key] for r in rows]
    valid=[a["trace"] for a in modes if a["trace"]["valid"]]
    grouped={}
    for field in ("raw","centered"):
        grouped[field]={}
        for policy in ("ordinary","all","mild"):
            z=[r["robust"][field][policy] for r in modes]
            grouped[field][policy]=dict(defined=sum(k["defined"] for k in z),
                                        passed=sum(k["passes"] for k in z),
                                        violations=sum(k.get("cauchy_violations",0) for k in z),
                                        changed=sum(k["passes"]!=(v[field] is not None and v[field]>=.8)
                                                    for k,v in zip(z,modes,strict=True)))
    return dict(**performance(modes,"rank"),outcomes={k:sum(m["passed"][k] for m in modes)
                     for k in ("top","order","direction","joint")},
                centered=stats([m["centered"] for m in modes]),raw=stats([m["raw"] for m in modes]),
                cancellation=stats([m["cancellation"]["ratio"] for m in modes]),
                robust=grouped,trace=dict(n=len(valid),**{k:sum(r[k] for r in valid)
                         for k in ("fixed","fixed_wrong","quotas","label_first","label_first_realized")}),
                misses={k:[x["name"] for x,m in zip(rows,modes,strict=True) if not m["passed"][k]]
                        for k in ("top","order","direction","joint")})


def study(prefix=False):
    d=setup()
    rows=[]
    for i in range(26):
        path=HERE4/f"four-{i:02d}.json"
        if prefix and not path.exists():
            break
        checked=panel(d,"final",i)
        item=trial(read(path),read(file("final",i)),i,checked)
        rows.append(dict(**item,digest=digest(path)))
    assert len(list(HERE4.glob("four-*.json")))==len(rows)>0
    setups=set(r["setup_key"] for r in rows)
    return dict(completed=len(rows),scheduled=26,rows=rows,setup_s=fsum(x[-1] for x in setups),
                setup_groups=len(setups),peak=max(r["peak"] for r in rows),probes=5*len(rows),
                seconds=totals([r["seconds"] for r in rows]),
                primary_dependency=fsum(r["primary_dependency"] for r in rows),
                controls={k:summarize(rows,k) for k in CONTROLS})


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    ap=argparse.ArgumentParser()
    ap.add_argument("--prefix",action="store_true")
    args=ap.parse_args()
    print(json.dumps(study(args.prefix),sort_keys=True,indent=2,allow_nan=False))
