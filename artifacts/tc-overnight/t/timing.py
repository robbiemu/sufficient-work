"""Check standalone deployment decisions and compare matched, paid requests.

Uses saved audit and deployment receipts only. A rotation must be complete
for inclusion in paired comparisons. Individual checked attempts remain in
the ledger even when the rotation is incomplete.
"""
import json
from math import fsum, isfinite
from statistics import median
from selection import POLICY, HERE, digest, file, panel, read, setup, stats, totals
from night_extra import uniform, weighted
from night_metrics import order, pair_ids, pairs, rectangle, subset_for_cross

METHODS = ("full","head","rectangle","weighted","pairs","uniform")
KINDS = ("head","full")
ALL = list(range(64))
TIMING = HERE/"timings"


def path(rot,i,name):
    return TIMING/f"timing-{rot}-{i:02d}-{name}.json"


def schedule(rot,i):
    k = (i+3*int(rot==2))%6
    names = METHODS[k:]+METHODS[:k]
    return tuple(reversed(names)) if rot==1 else names


def plan(name, d, h, approve):
    """Recover the logical sequence independently from the saved calls."""
    if name in KINDS:
        return {name},[(name,ALL)],None
    prior = name in ("pairs","uniform")
    queries = {"full"} if prior else set(KINDS)
    if name=="pairs":
        ids = pair_ids(d)
    elif name=="uniform":
        ids = d["order"][:32]
    else:
        p,q = subset_for_cross(h,d)
        ids = p+q
    rest = [i for i in ALL if i not in ids]
    calls = [] if prior else [("head",ALL)]
    calls.append(("full",ids))
    if not approve or prior:
        calls.append(("head" if approve else "full",rest))
    return queries,calls,ids


def seconds(value):
    assert isfinite(value) and value >= 0
    return value


def attempt(rot,i,name,r,ref,canon,d):
    assert (r["subject"],r["idx"],r["method"],r["panel"])==(canon["task"],i,name,canon["sha256"])
    run = r["run"]
    assert run["rotation"]==rot and run["first"]<=i<run["through"]<=8
    assert run["driver"]==digest(HERE/"night_deploy.py")
    assert run["extra"]==digest(HERE/"night_extra.py")
    for k in ("checkpoint","revision","source","draw_sha256","panels_sha256","data_sha256",
              "guard_sha256","threads","label_ids","num_params","torch","transformers"):
        assert run[k]==ref["run"][k],k
    check = r["validation"]
    assert all(check[k] is True for k in ("same_rule","same_method","same_order"))
    scores = {}
    delta = {}
    for k in KINDS:
        data = {int(j):s for j,s in r[k].items()}
        scores[k]=data
        assert len(data)==len(r[k]) and set(data)<=set(ALL)
        assert all(isfinite(s) and abs(s)<1.000000001 for s in data.values())
        restricted=sorted(data,key=lambda j:(-data[j],j))
        assert check[k]["same_restriction"] is True
        assert restricted==[j for j in ref[k]["order"] if j in data]
        diffs = [abs(v-ref[k]["rows"][j][2]) for j,v in data.items()]
        assert check[k]["changed"]==sum(v!=0 for v in diffs)
        assert check[k]["max_abs"]==max(diffs,default=0.)
        delta[k]=check[k]["max_abs"]
    gate=canon["gates"].get(name)
    assert r["gate"]==gate
    accepted=gate["approve"] if gate is not None else name=="head"
    target = "head" if accepted else "full"
    assert r["using"]==check["expected"]==target and set(scores[target])==set(ALL)
    assert order([scores[target][j] for j in ALL])==r["ranking"]==ref[target]["order"]
    requests,calls,ids=plan(name,d,scores["head"],accepted)
    prior = name in ("pairs","uniform")
    assert set(r["queries"])==requests and len(r["log"])==len(calls)
    if ids is not None:
        h={j:scores["head"][j] for j in (ids if prior else ALL)}
        f={j:scores["full"][j] for j in ids}
        method={"pairs":pairs,"uniform":uniform,"rectangle":rectangle,"weighted":weighted}[name]
        assert method(h,f,d)==gate
    logical={k:set() for k in KINDS}
    physical={k:0 for k in KINDS}
    times=dict(encode=seconds(r["encode_s"]),select_ids=seconds(r["select_ids_s"]),
               gate=seconds(r["check_s"]),head_query=0.,full_query=0.,
               head_batches=0.,full_batches=0.,pilot_batches=0.,fallback_batches=0.,
               auxiliary=0.)
    for k,q in r["queries"].items():
        assert q["count"]==1 and isfinite(q["norm2"]) and q["norm2"]>0
        assert q["norm2"]==ref[k]["query"]["norm2"]
        times[k+"_query"]=seconds(q["wall"])
    for seq,(k,selected) in zip(r["log"],calls,strict=True):
        assert seq["mode"]==k and seq["count"]==len(selected)
        assert not (logical[k]&set(selected))
        logical[k].update(selected)
        assert len(seq["blocks"])==(len(selected)+3)//4
        for j,b in enumerate(seq["blocks"]):
            assert b["count"]==4 and b["scored"]==selected[4*j:4*j+4]
            physical[k]+=4
            field = k+"_batches"
            if k=="full" and ids is not None:
                field="pilot_batches" if selected==ids else "fallback_batches"
            times[field]+=seconds(b["wall"])
            # Includes folded readout scores for pair and uniform gates.
            times["auxiliary"]+=seconds(b["audit"])
    assert physical==r["physical"]
    if prior:
        assert not (logical["head"]&set(ids))
        logical["head"].update(ids)
    assert all(logical[k]==set(scores[k]) for k in KINDS)
    if ids is not None:
        expected=canon["calls"][name]
        assert all(physical[k]==expected["physical_"+k] for k in KINDS)
        assert expected["full_pilot"]+expected["full_fallback"]==len(logical["full"])
        assert expected["head_only"]+expected["folded_head"]==len(logical["head"])
    decision=seconds(r["decision_s"])
    elapsed=seconds(r["elapsed_s"])
    times["other"]=decision-(fsum(times.values())-times["encode"])
    assert times["other"]>=-1e-6 and decision+times["encode"]<=elapsed+1e-6
    assert 0 < r["peak_kib"] <= 8388608
    counts={k+"_evaluations":physical[k]+int(k in requests) for k in KINDS}
    counts.update(full_distinct=len(logical["full"]),head_distinct=len(logical["head"]),
                  folded=len(ids) if prior else 0,
                  pilot=0 if ids is None else len(ids),
                  fallback=len(logical["full"])-len(ids) if ids is not None else 0)
    endpoint=POLICY.get(name)
    return dict(rot=rot,idx=i,name=name,subject=canon["task"],using=target,
                wrong=bool(endpoint and accepted and not canon["outcomes"][endpoint]),
                physical=counts,delta=delta,elapsed=elapsed,decision=decision,times=times,
                verification=seconds(check["verification_s"]),
                setup=(rot,run["first"],run["through"],seconds(run["setup_s"])),
                peak_kib=r["peak_kib"])


def aggregate(rows):
    return dict(n=len(rows),head_decisions=sum(r["using"]=="head" for r in rows),
                wrong_individual=sum(r["wrong"] for r in rows),
                physical=totals([r["physical"] for r in rows]),
                elapsed=fsum(r["elapsed"] for r in rows),
                decision=fsum(r["decision"] for r in rows),
                times=totals([r["times"] for r in rows]),
                verification=fsum(r["verification"] for r in rows),
                changes={k:sum(r["delta"][k]>0 for r in rows) for k in KINDS},
                max_abs={k:max(r["delta"][k] for r in rows) for k in KINDS})


def study():
    draws=setup()
    refs=[read(file("audit",i)) for i in range(8)]
    panels=[panel(draws,"audit",i) for i in range(8)]
    rows={}
    for rotation in range(3):
        for i,canon in enumerate(panels):
            for j,name in enumerate(schedule(rotation,i)):
                p=path(rotation,i,name)
                if not p.exists():
                    continue
                raw=read(p)
                task=draws["pilots"][canon["task"]]
                a=attempt(rotation,i,name,raw,refs[i],canon,task)
                rows[rotation,i,name]=dict(**a,slot=j,digest=digest(p))
    assert len(rows)==len(list(TIMING.glob("timing-*.json"))) and rows
    complete=[r for r in range(3) if sum(k[0]==r for k in rows)==48]
    setups=sorted(set(r["setup"] for r in rows.values()))
    out=dict(receipts=len(rows),rotations=complete,setup_groups=len(setups),
             setup_total_s=fsum(t[-1] for t in setups),setup_range=stats([t[-1] for t in setups]),
             peak_kib=max(r["peak_kib"] for r in rows.values()),
             measured=aggregate(list(rows.values())),methods={},rows=list(rows.values()))
    if not complete:
        return out
    for name in METHODS:
        selected=[rows[r,i,name] for r in complete for i in range(8)]
        comp=aggregate(selected)
        pairs={}
        for comparator in ("full","head"):
            baseline=[rows[r,i,comparator] for r in complete for i in range(8)]
            ratio=[a["elapsed"]/b["elapsed"] for a,b in zip(baseline,selected,strict=True)]
            a0=[fsum(rows[r,i,comparator]["elapsed"] for r in complete) for i in range(8)]
            a1=[fsum(rows[r,i,name]["elapsed"] for r in complete) for i in range(8)]
            pairs[comparator]=dict(total_ratio=fsum(a0)/fsum(a1),
                           by_subject=[a/b for a,b in zip(a0,a1,strict=True)],
                           paired=stats(ratio),wins=sum(v>1 for v in ratio),
                           median_over_subjects=median(a/b for a,b in zip(a0,a1,strict=True)))
        out["methods"][name]=dict(**comp,comparison=pairs)
    return out


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    print(json.dumps(study(),sort_keys=True,indent=2,allow_nan=False))
