"""Uniform-in-size and radius Kendall pilot on the four validation rays."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
import json
from hashlib import sha256
from math import comb, fsum
from statistics import median
from time import perf_counter
from pathlib import Path

from four_profile import ALL, FAMILIES, MODES, configuration, inspect_rows, HERE4, restricted
from selection import ROOT, digest, file, read, setup
from theory.optional_bound import threshold
from theory.query_sweep import (count, diff, lines, maximum, pair_events, positive)


SIZES = tuple(range(32,61,4))
PLAN = "d3df8cc17197462c4c62837a7e79d3d8a515c629de88579978305f896c3f7788"
CLOCK = ROOT/"reports/radius-clock.json"
EMPTY = F(0),False
COMPLETE = F(1),True


def limit(first,second,h):
    """First excessive count at a point or on an open interval. Include t=0."""
    assert first.keys()==second.keys()
    events = defaultdict(lambda:[0,0])
    events[F(0)]
    events[F(1)]
    x = 0
    changes = 0
    for i,j in combinations(sorted(first),2):
        a,b = diff(first,i,j),diff(second,i,j)
        x += (a[0]>=0)^(b[0]>=0)
        for t,d1,d2 in pair_events(a,b):
            events[t][0] += d1
            events[t][1] += d2
            changes += 1
    keys = sorted(events)
    for i,t in enumerate(keys):
        if t:
            x += events[t][0]
        if x>h:
            return (t,False),(t,x),changes
        if t<1:
            x += events[t][1]
            if x>h:
                return (t,True),((t+keys[i+1])/2,x),changes
    return COMPLETE,None,changes


def licensed(orig,request,ids,h):
    a = {m:inspect_rows(orig,request,ids,m) for m in MODES}
    phases = [limit(lines(a["head"],j),lines(a["full"],j),h) for j in range(4)]
    bound,j = min((p[0],j) for j,p in enumerate(phases))
    example = phases[j][1]
    return bound,example,j,sum(z for _,_,z in phases),a


def record(t):
    return dict(endpoint=str(t[0]),inclusive=t[1])


def covers(bound,request):
    return (request,True)<=bound


def verify(proposal,valid,h):
    bound,witness,j,events,a = proposal
    if witness:
        t,x = witness
        assert not covers(bound,t) and x>h
        assert count(lines(a["head"],j),lines(a["full"],j),t)==x
        example = dict(ray=j,t=str(t),count=x)
    else:
        assert bound==COMPLETE
        example = None
    checked,_ = maximum(a["head"],a["full"],tuple(FAMILIES.values()))
    for t in FAMILIES.values():
        assert covers(bound,t)==(checked[t][0]<=h)
    actual = bound if valid else EMPTY
    return actual,dict(interval=record(actual),disallowed_example=example,
                       roots=events,cap=h,invalid=not valid)


def trial(i,d,prior,timed):
    path = HERE4/f"four-{i:02d}.json"
    orig,request = read(file("final",i)),read(path)
    assert request["canonical"]==digest(file("final",i)) and request["idx"]==i
    task = request["subject"]
    assert task==d["final"][i] and orig["subject"]==task
    order = prior["indices"][task]
    timing = {}
    start = perf_counter()
    valid = all(positive(request["query_grams"][k]["four"],j,F(1))
                for k in MODES for j in range(4))
    timing["norm"] = perf_counter()-start
    candidates = {}
    for m in SIZES:
        t = perf_counter()
        candidates[m] = licensed(orig,request,order[:m],threshold(m))
        timing[str(m)] = perf_counter()-t
    # Do not use any undisclosed ID in the calculations above.
    t = perf_counter()
    truth = licensed(orig,request,ALL,504)
    valid_range,full = verify(truth,valid,504)
    best = EMPTY
    tests = {}
    passing = {k:[] for k in FAMILIES}
    for m in SIZES:
        trial_range,entry = verify(candidates[m],valid,threshold(m))
        if trial_range>best:
            best = trial_range
        tests[str(m)] = dict(**entry,wrong=trial_range>valid_range)
        for k,v in FAMILIES.items():
            if covers(trial_range,v):
                passing[k].append(m)
    def policy(k,t):
        first = min(passing[k],default=64)
        assert first==64 or first in SIZES
        return dict(first_stage=first if first<64 else None,pass32=32 in passing[k],
                    good=covers(valid_range,t),approved=first<64,
                    wrong=first<64 and not covers(valid_range,t),
                    reached=min(60,first),full=first,head=64-first,
                    fallback=4 if first==64 else 0)
    initial = {k:policy(k,t0) for k,t0 in FAMILIES.items()}
    fixed,_,_ = restricted(orig,request,order[:32])
    for k,z in initial.items():
        z["fixed32"] = fixed[k]["approve"]
        assert z["pass32"] == (valid and z["fixed32"])
    timing["validate"] = perf_counter()-t
    timed.append(timing)
    return dict(i=i,task=task,record=digest(path),valid=valid,tests=tests,
                best=record(best),overclaim=best>valid_range,truth=full,
                policies=initial)


def summary(rows,clock):
    n = len(rows)
    agg = {}
    for k in FAMILIES:
        sub = [r["policies"][k] for r in rows]
        tot = {x:sum(y[x] for y in sub) for x in ("fixed32","pass32","good","approved","wrong","full",
                                                   "head","fallback","reached")}
        hits = tot["approved"]
        assert tot["head"]+tot["full"]==64*n and tot["reached"]+tot["fallback"]==tot["full"]
        scan = fsum(ts[m] for r,ts in zip(sub,clock,strict=True) for m in ts
                    if m=="norm" or (m.isnumeric() and int(m)<=r["reached"]))
        agg[k] = dict(**tot,refused=n-hits,coverage=hits/n,
                      false_attempt=tot["wrong"]/n,false_among_passes=tot["wrong"]/hits if hits else None,
                      stops=dict(Counter(str(u["first_stage"] or "fallback") for u in sub)),
                      direct_full=64*n,query_full=4*n,sweep_s=scan)
    radii = {}
    for name,points in (("first",[r["tests"]["32"]["interval"] for r in rows]),
                        ("best",[r["best"] for r in rows]),("true",[r["truth"]["interval"] for r in rows])):
        sizes = [float(F(x["endpoint"])) for x in points]
        radii[name] = dict(empty=sum(not x["inclusive"] and x["endpoint"]=="0" for x in points),
                    open_end=sum(not x["inclusive"] and x["endpoint"]!="0" for x in points),
                    length_sum=fsum(sizes),mean=fsum(sizes)/n,median=median(sizes))
    return dict(policies=agg,radii=radii,n=n,invalid=sum(not r["valid"] for r in rows),
                any_wrong=[r["task"] for r in rows if r["overclaim"]],
                all_probes=60*n,all_completion_head=4*n,all_queries=4*n,
                scan_s=fsum(d[t] for d in clock for t in d if t!="validate"),
                validation_s=fsum(d["validate"] for d in clock))


def run():
    ap = argparse.ArgumentParser()
    ap.add_argument("--count",type=int,default=26)
    ap.add_argument("--clock",type=Path,default=CLOCK)
    ap.add_argument("--measure",action="store_true")
    args = ap.parse_args()
    assert 1<=args.count<=26 and digest(ROOT/"plans/optional-radius.md")==PLAN
    draw = setup()
    ids = configuration(draw)
    local = []
    result = [trial(i,draw,ids,local) for i in range(args.count)]
    code = ("any_radius.py","four_profile.py","selection.py","theory/optional_bound.py",
            "theory/query_sweep.py","four_report.py")
    payload = json.dumps(result,sort_keys=True,separators=(",",":"),allow_nan=False)
    frozen = dict(source=[r["record"] for r in result],plan=PLAN,
                  decisions=sha256(payload.encode("ascii")).hexdigest(),
                  permutation=digest(ROOT/"plans/query-draws.json"),
                  code={p:digest(ROOT/"t"/p) for p in code})
    if args.measure:
        out = dict(**frozen,clock=local)
    else:
        stored = read(args.clock)
        assert all(stored[k]==v for k,v in frozen.items())
        clock = stored["clock"]
        for x,y in zip(local,clock,strict=True):
            assert x.keys()==y.keys() and min(y.values())>=0
        out = dict(tasks=result,scheduled=26,results=summary(result,clock),
                   plan=PLAN,permutation=digest(ROOT/"plans/query-draws.json"),
                   draw_s=ids["dt"],clock=digest(args.clock))
    print(json.dumps(out,sort_keys=True,indent=2,allow_nan=False))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run()
