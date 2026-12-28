"""Post-study diagnostics from verified expected vertices without extending a search."""
from fractions import Fraction as F
from itertools import pairwise
import json
from statistics import median

from budget import load, read_points
from frontier import curve_digest, expected, grouped, reduce_choices


def classify(hull):
    """Use only a cost pair per exposed vertex. No deterministic state expansion."""
    steps = [(q[0]-p[0], p[1]-q[1]) for p,q in pairwise(hull)]
    assert all(c>0 and v>0 for c,v in steps)
    assert all(v*d>w*c for (c,v),(d,w) in pairwise(steps))
    chain = all(c<=d and v>=w for (c,v),(d,w) in pairwise(steps))
    worst = max((F(v,q[1]) for (_,v),q in zip(steps,hull[1:],strict=True)),default=F(0))
    overspend = max((c for c,_ in steps),default=0)
    # Where a gain would require losing more supporting-line slack than is available.
    total = hull[-1][0]-hull[0][0]
    covered = 0
    # Nearest different rate times the smallest step cost is a lower bound
    # on the minimum supporting-line slack. Round the width down to ticks.
    low = min((x for x,_ in steps),default=0)
    for j,(c,v) in enumerate(steps):
        if chain:
            covered += c
            continue
        delta = min(F(abs(x*v-y*c),x) for i in (j-1,j+1) if 0<=i<len(steps)
                    for x,y in [steps[i]])
        covered += min(c,(low*delta)//v)
    return chain,worst,overspend,F(covered,total) if total else F(1)


def analyze(i,kind,data):
    rec = data["results"][kind]
    table = grouped(data["costs"]["rows"],rec["width"])
    base,shifts = reduce_choices(table)
    hull = expected(base,shifts)
    assert curve_digest(hull)==rec["mixed_sha256"]
    assert hull[-1][1] > 0
    single = len(hull)==len(shifts)+1
    if not single:
        raise ValueError("equal-rate switches require splitting")
    chain,worst,overspend,covered = classify(hull)
    if kind=="tiled":
        det=read_points(rec,"deterministic")
        assert chain==(len(det)==len(hull))
        # For every integral breakpoint the bound holds. Between breakpoints
        # both the integral optimum and the prefix witness are constant.
        j=0
        for b,a,_ in det:
            while j+1<len(hull) and hull[j+1][0]<=b:
                j+=1
            assert a<=hull[j][1] and F(hull[j][1],a)<=1+worst
    elif rec["completed"]:
        assert chain==(rec["count"]==len(hull))
    baselines={}
    for key in ("absmax","clipped"):
        limit,named=rec[key]
        candidates=[p for p in (rec["absmax"],rec["clipped"]) if p[0]<=limit]
        best=min(a for _,a in candidates)
        assert best>0
        # The final hull mask attains the sum of the separate group minima.
        assert hull[-1][1]==sum(min(x[0],y[0]) for x,y in table)
        if hull[-1][0]<=limit:
            floor=hull[-1][1]
            baselines[key]=[str(1-F(floor,named)),str(1-F(floor,best))]
    if kind=="row":
        assert len(baselines)==2
    return dict(pos=i,kind=kind,cap=not rec["completed"],switches=len(shifts),baselines=baselines,
                chain=chain,relative_max=str(worst),certified_width=str(covered),
                max_step_second=overspend)


def summary(records):
    ratio=[F(v["relative_max"]) for v in records]
    exact=[F(v["certified_width"]) for v in records]
    baselines={}
    for key in ("absmax","clipped"):
        feasible=[r["baselines"][key] for r in records if key in r["baselines"]]
        named,uniform=([F(row[i]) for row in feasible] for i in [0,1])
        baselines[key]=dict(n=len(feasible),median_named=float(median(named)),
                            median_uniform=float(median(uniform)),
                            strict_uniform=sum(x>0 for x in uniform))
    return dict(n=len(records),chain=sum(v["chain"] for v in records),baselines=baselines,
                multiple=sum(v["switches"]>1 for v in records),
                chain_multi=sum(v["switches"]>1 and v["chain"] for v in records),
                median_worst=float(median(ratio)),max_worst=float(max(ratio)),
                median_certified=float(median(exact)),min_certified=float(min(exact)),
                max_at=records[ratio.index(max(ratio))]["pos"])


def main():
    if not __debug__:
        raise RuntimeError("assertions required")
    data={"tiled":[],"row":[]}
    for i in range(168):
        rec=load(i)
        for k in data:
            data[k].append(analyze(i,k,rec))
    capped=[r for r in data["row"] if r["cap"]]
    print(json.dumps(dict(summary={k:summary(v) for k,v in data.items()},
                          capped=summary(capped),rows=data),sort_keys=True,indent=2))


if __name__=="__main__":
    main()
