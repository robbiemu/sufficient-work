"""Reuse an audited pair of selections over an entire validation simplex."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import json
from math import isfinite
from statistics import median

from four_profile import ALL, HERE4, MODES, inspect_rows
from selection import ROOT, digest, file, read, setup

PLAN = "fc84682426ac015f136d442bd1fc1ce8cf9d2f9537e85ad7f34d4c9763dffe34"
RADII = [F(0)]+[F(1,t) for t in (4096,1024,256,64,16,4,1)]
ALL_WEIGHTS = F(1),True
EMPTY = F(0),False


def linear(augmented):
    """Solve a square system with one RHS, returning None if singular."""
    n = len(augmented)
    a = [list(map(F,r)) for r in augmented]
    assert all(len(r)==n+1 for r in a)
    for j in range(n):
        pos = next((i for i in range(j,n) if a[i][j]),None)
        if pos is None:
            return None
        a[pos],a[j] = a[j],a[pos]
        d = a[j][j]
        a[j] = [x/d for x in a[j]]
        for i,r in enumerate(a):
            if i!=j and r[j]:
                a[i] = [x-r[j]*y for x,y in zip(r,a[j],strict=True)]
    return [r[-1] for r in a]


def smallest(gram):
    d = len(gram)
    g = [[(F(gram[i][j])+F(gram[j][i]))/2 for j in range(d)] for i in range(d)]
    values = []
    for s in range(1,d+1):
        for support in combinations(range(d),s):
            matrix = [[g[i][j] for j in support]+[-1,0] for i in support]+[[1]*s+[0,1]]
            sol = linear(matrix)
            if sol is not None and min(sol[:-1])>0:
                values.append((sol[-1],support,sol[:-1]))
    answer = min(values)
    e,idx,x = answer
    assert sum(x)==1 and sum(a*b*g[i][j] for a,i in zip(x,idx,strict=True)
                             for b,j in zip(x,idx,strict=True))==e
    return answer


def selected(table,j,r,k):
    d = len(next(iter(table.values())))
    top,bottom = r.numerator,r.denominator
    values = {i:(bottom-top)*sum(row)+d*top*row[j] for i,row in table.items()}
    return frozenset(sorted(values,key=lambda i:(-values[i],i))[:k])


def bound(table,k):
    """Exact first possible membership failure, including isolated ties."""
    d = len(next(iter(table.values())))
    if not 0<k<len(table) or not all(len(r)==d and d for r in table.values()):
        raise ValueError("invalid selection bank")
    winners = selected(table,0,F(0),k)
    rest = sorted(set(table)-winners)
    cap = ALL_WEIGHTS
    why = None
    for i in sorted(winners):
        for j in rest:
            dif = [a-b for a,b in zip(table[i],table[j],strict=True)]
            a = sum(dif)
            low = min(dif)
            assert a>0 or (a==0 and i<j)
            if low>0 or (low==0 and i<j):
                continue
            b = d*low
            assert a>b
            root = F(a,a-b),i<j
            if root<cap:
                cap = root
                why = dict(inside=i,outside=j,ray=dif.index(low),start=a,end=b)
    return winners,cap,why


def audit(table,k):
    winners,cap,why = bound(table,k)
    d = len(next(iter(table.values())))
    radius,closed = cap
    if why:
        j = why["ray"]
        witness = (radius+1)/2 if closed else radius
        bad = selected(table,j,witness,k)
        assert bad!=winners and witness<=1
        why.update(witness=str(witness),lost=sorted(winners-bad),gained=sorted(bad-winners))
    for r in sorted({*RADII,radius}):
        # Fresh direct evaluation on every vertex, even when one already fails.
        vertices = [selected(table,j,r,k) for j in range(d)]
        assert all(x==winners for x in vertices)==((r,True)<=cap)
    return winners,cap,why


def breaks(cap):
    r,closed = cap
    word = r.numerator,r.denominator
    lengths = [max(1,v.bit_length()) for v in word]
    assert max(lengths)<65536
    return dict(radius=str(r),inclusive=closed,bits=35+sum(lengths))


def task(i,draw):
    path = HERE4/f"four-{i:02d}.json"
    panel = read(file("final",i))
    req = read(path)
    assert req["subject"]==panel["subject"]==draw["final"][i]
    assert req["idx"]==panel["idx"]==i and req["canonical"]==digest(file("final",i))
    caps,choices,details = {},{},{}
    for mode in MODES:
        tab = inspect_rows(panel,req,ALL,mode)
        center,radius,fail = audit(tab,16)
        lower,support,weights = smallest(req["query_grams"][mode]["four"])
        agrees = sorted(center)==req["choices"]["sets"]["four_"+mode]
        details[mode] = dict(indices=sorted(center),cap=breaks(radius),first_blocker=fail,
                             query_min=str(lower),support=support,weights=list(map(str,weights)),
                             center_match=agrees)
        caps[mode] = radius if lower>0 and agrees else EMPTY
        choices[mode] = center
    cert = min(caps.values())
    full = caps["full"]
    score = req["metrics"]["four_head"]
    hits = len(choices["head"]&choices["full"])
    c = score["centered"]
    if cert!=EMPTY:
        assert score["rank"]["overlap"]==hits
    good = dict(recall=hits>=12,direction=c is not None and isfinite(c) and c>=.8)
    if cert==EMPTY:
        good = dict(recall=False,direction=False)
    for endpoint,metric in (("recall","top"),("direction","direction")):
        if cert!=EMPTY:
            assert good[endpoint]==score["passed"][metric]
    return dict(task=req["subject"],i=i,source=digest(path),by_mode=details,eligible=cert!=EMPTY,
                common=breaks(cert),full=breaks(full),targets=good,hits=hits,centered=c)


def summary(rows):
    def get(k,x):
        return F(x[k]["radius"]),x[k]["inclusive"]
    n = len(rows)
    counts = {}
    for r in RADII:
        values = Counter()
        for x in rows:
            good = get("common",x)>=(r,True)
            values["preserved"] += good
            values["full_only"] += get("full",x)>=(r,True)
            for k,v in x["targets"].items():
                values[k] += good and v
        for k in ["recall","direction","full_only"]:
            values[k+"_direct_rows"] = 64*(n-values[k])
        counts[str(r)] = dict(values)
    info = {}
    for v in ("common","full"):
        caps = [get(v,r) for r in rows]
        lengths = [float(r) for r,_ in caps]
        bits = [r[v]["bits"] for r in rows]
        info[v] = dict(minimum=min(lengths),median=median(lengths),maximum=max(lengths),
                       closed=sum(ok for _,ok in caps),all=sum(z==ALL_WEIGHTS for z in caps),
                       empty=sum(z==EMPTY for z in caps),
                       index_bits=sum(bits),verified_mask_bits=(128 if v=="common" else 64)*n)
    return dict(attempts=n,scheduled=26,counts=counts,capacity=info,
                incompatible={k:[r["task"] for r in rows if not r["by_mode"][k]["center_match"]]
                              for k in MODES},invalid=[r["task"] for r in rows if not r["eligible"]],
                pairs=16*48*2*n,pair_coordinates=16*48*2*n*4,
                norm_systems=30*n,named_vertex_checks=n*2*4*len(RADII))


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--count",type=int,default=26)
    args = ap.parse_args()
    d = setup()
    assert digest(ROOT/"plans/selection-cell.md")==PLAN and 1<=args.count<=26
    rows = [task(i,d) for i in range(args.count)]
    print(json.dumps(dict(plan=PLAN,rows=rows,results=summary(rows)),
                     sort_keys=True,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
