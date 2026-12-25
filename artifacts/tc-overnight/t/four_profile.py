"""Secondary ranking diagnostics and exact stored-score cutoff comparisons.

All pilot decisions use only the disclosed IDs and query Grams. Reveal the full
table for validation only afterwards. No changes to the earlier primary study.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
import json
from math import comb

from selection import ROOT, digest, read, setup, panel, file, totals, stats
from four_report import trial, HERE4
from theory.query_sweep import check_max, columns, lines, maximum, merge_trits, positive, ranking, trits
from cut_cached import compare

PLAN=ROOT/"plans/query-paths.md"
DRAWS=ROOT/"plans/query-draws.json"
CUTOFF_PLAN=ROOT/"plans/cut-order.md"
DRAWS_HASH="c6225467bc3eff28325e2540ff66b901818c32c11bf7a44b6efebacfeb9adcb2"
FAMILIES={"center":F(0),"moderate":F(1,4),"unrestricted":F(1)}
ALL=tuple(range(64))
MODES=("head","full")


def configuration(d):
    assert digest(DRAWS)==DRAWS_HASH
    data=read(DRAWS)
    assert data["plan"]==digest(PLAN)=="841420be386f53cd35df99b308fb4f5e1deb99a7af82b3b94d01c69469c4c22d"
    assert data["source"]==digest(ROOT/"t/draw_paths.py")
    assert digest(CUTOFF_PLAN)=="6fec8621f6867143f64902f9fce2272c55d1f9fc68b2cf8f6a3eb39227fe1a1d"
    assert set(data["indices"])==set(d["final"]) and data["dt"]>=0
    assert all(sorted(row)==list(ALL) for row in data["indices"].values())
    return data


def inspect_rows(orig,request,ids,mode):
    # Build the pilot norm map by fetching each requested candidate by ID.
    return columns(request["dots"][mode], {i:orig[mode]["rows"][i][0] for i in ids}, ids)


def restricted(orig,request,ids):
    keys={mode:inspect_rows(orig,request,ids,mode) for mode in MODES}
    g={k:request["query_grams"][k]["four"] for k in MODES}
    valid={r:all(positive(g[k],j,r) for j in range(4) for k in MODES)
           for r in FAMILIES.values()}
    a,events=maximum(keys["head"],keys["full"],tuple(valid))
    verdict={name:dict(valid=valid[r],inversions=a[r][0],ray=a[r][1],t=str(a[r][2]),
                       approve=valid[r] and a[r][0]<=48) for name,r in FAMILIES.items()}
    return verdict,events,keys


def indexed(full):
    assert set(full)==set(ALL)
    paths=[]
    for j in range(4):
        table=lines(full,j)
        paths.append(tuple(table[i] for i in ALL))
    return paths


def status(tags):
    c=Counter(tags)
    assert c[0]+c[1]+c[-1]==64
    return dict(positive=c[1],nonpositive=c[0],fallback=c[-1])


def compare_paths(full):
    arrays=indexed(full)
    results=[]
    tags={f:[] for f in FAMILIES}
    for rows in arrays:
        for name,limit in FAMILIES.items():
            tags[name].append(trits(rows,limit))
        rec=compare(rows)
        results.append(rec)
    for k,t in tags.items():
        for i,flag in enumerate(merge_trits(t)):
            a=sum(full[i])
            x=FAMILIES[k]
            ends=[a]+[a+(4*val-a)*x for val in full[i]]
            assert flag==(1 if min(ends)>0 else 0 if max(ends)<=0 else -1)
    assert all(r["switches"]==tags["unrestricted"][i].count(-1) for i,r in enumerate(results))
    return dict(paths=results, by_ray={k:[status(a) for a in v] for k,v in tags.items()},
                union={k:status(merge_trits(v)) for k,v in tags.items()})


def compare_orders(orig,request,pilot):
    assert len(set(pilot))==len(pilot)==32
    proposed,p_events,p_keys=restricted(orig,request,pilot)
    # From this point on, validate all decisions using the complete evidence.
    full={mode:inspect_rows(orig,request,ALL,mode) for mode in MODES}
    valid={r:all(positive(request["query_grams"][k]["four"],j,r)
                 for j in range(4) for k in MODES) for r in FAMILIES.values()}
    truth,events=maximum(full["head"],full["full"],tuple(valid))
    check_max(full["head"],full["full"],truth)
    check_max(p_keys["head"],p_keys["full"],
              {r:(proposed[k]["inversions"],proposed[k]["ray"],F(proposed[k]["t"]))
               for k,r in FAMILIES.items()})
    same={}
    for mode in MODES:
        # Uniform rescaling on the pilot must leave the restricted lines unchanged.
        reference={i:full[mode][i] for i in pilot}
        for j in range(4):
            a,b=lines(reference,j),lines(p_keys[mode],j)
            pivot=next(((i,k) for i in pilot for k in range(2) if a[i][k]),None)
            if pivot is None:
                assert all(v==(0,0) for v in b.values())
            else:
                i,k=pivot
                assert a[i][k]*b[i][k]>0
                assert all(a[u][v]*b[i][k]==b[u][v]*a[i][k] for u in pilot for v in range(2))
        center=ranking(lines(full[mode],0),F(0))
        same[mode]=center==request["choices"]["order"]["four_"+mode]
    results={}
    for k,r in FAMILIES.items():
        p=proposed[k]
        assert p["valid"]==valid[r]
        inv,j,t=truth[r]
        assert inv>=p["inversions"]
        issue=p["approve"]
        good=valid[r] and inv<=504
        results[k]=dict(pilot=p,maximum=inv,minimum_tau=1-2*inv/comb(64,2),ray=j,t=str(t),
                        good=good,wrong=issue and not good,approved=issue,
                        pilot_full=32,remaining_head=32*int(issue),fallback_full=32*int(not issue))
    if all(same.values()):
        assert results["center"]["maximum"]==request["metrics"]["four_head"]["rank"]["inversions"]
    assert [results[k]["maximum"] for k in results]==sorted(z["maximum"] for z in results.values())
    assert [results[k]["approved"] for k in results]==sorted((z["approved"] for z in results.values()),reverse=True)
    return dict(ranking=results,center_matches=same,cutoff=compare_paths(full["full"]),
                pilot_events=p_events,validation_events=events)


def summary(rows):
    out={}
    for name in FAMILIES:
        rs=[r["ranking"][name] for r in rows]
        yes=sum(r["approved"] for r in rs)
        bad=sum(r["wrong"] for r in rs)
        union=[r["cutoff"]["union"][name] for r in rows]
        individual=[v for r in rows for v in r["cutoff"]["by_ray"][name]]
        out[name]=dict(attempts=len(rows),approved=yes,good=sum(r["good"] for r in rs),
                       invalid=sum(not r["pilot"]["valid"] for r in rs),
                       missed=[r["task"] for r in rows if not r["ranking"][name]["good"]],
                       incorrect=[r["task"] for r in rows if r["ranking"][name]["wrong"]],
                       wrong=bad,wrong_per_attempt=bad/len(rows),wrong_given_pass=bad/yes if yes else None,
                       coverage=yes/len(rows),abstentions=len(rows)-yes,
                       query_full=4*len(rows),pilot_full=32*len(rows),fallback_full=32*(len(rows)-yes),
                       remaining_head=32*yes,direct_full_candidates=64*len(rows),
                       minimum_tau=stats([r["minimum_tau"] for r in rs if r["pilot"]["valid"]]),
                       trits_union=totals(union),trits_separate=totals(individual))
    paths=[p for r in rows for p in r["cutoff"]["paths"]]
    cost=totals(paths)
    cost["paths"]=len(paths)
    cost["maximum_over_all_cells"]=max(p["all_worst"] for p in paths)
    cost["max_grid"]=max(p["grid_worst"] for p in paths)
    cost["grid_probes"]=stats([p["grid_sorted"]/p["grid"] for p in paths])
    cost["guard_probes"]=stats([p["switches"] for p in paths])
    cost["never_fallback_paths"]=sum(p["switches"]==0 for p in paths)
    cost["has_ambiguous_row"]=sum(p["switches"]>0 for p in paths)
    cost["max_ambiguous_rows"]=max(p["switches"] for p in paths)
    del cost["all_worst"],cost["grid_worst"]
    return dict(families=out,cutoff=cost,center_mismatch={k:sum(not r["center_matches"][k]
                for r in rows) for k in MODES},
                pilot_events=totals([v for r in rows for v in r["pilot_events"]]),
                validation_events=totals([v for r in rows for v in r["validation_events"]]))


def study(prefix=False):
    d=setup()
    data=configuration(d)
    rows=[]
    for i,task in enumerate(d["final"]):
        p=HERE4/f"four-{i:02d}.json"
        if prefix and not p.exists():
            break
        orig,request=read(file("final",i)),read(p)
        pilots=data["indices"][task][:32]
        calc=compare_orders(orig,request,pilots)
        base=panel(d,"final",i)
        checked=trial(request,orig,i,base)
        assert checked["name"]==task
        rows.append(dict(idx=i,task=task,source=digest(p),panel=base["sha256"],
                         primary_dependency=checked["primary_dependency"],
                         extra_dependency=checked["seconds"]["combined"],**calc))
    assert len(list(HERE4.glob("four-*.json")))==len(rows)>0
    return dict(completed=len(rows),scheduled=26,secondary_draws=DRAWS_HASH,
                draw_s=data["dt"],totals=summary(rows),rows=rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser=argparse.ArgumentParser()
    parser.add_argument("--prefix",action="store_true")
    print(json.dumps(study(parser.parse_args().prefix),sort_keys=True,indent=2,allow_nan=False))
