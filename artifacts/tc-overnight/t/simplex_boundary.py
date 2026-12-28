"""Separate audit of four equality witnesses. No new authorization."""
from fractions import Fraction as F
from itertools import combinations
from math import lcm
import json

from four_profile import configuration, inspect_rows, HERE4, MODES
from selection import ROOT, digest, file, read, setup
from simplex_pilot import FAMILIES
from theory.optional_bound import threshold
from theory.query_sweep import sweep


PLAN = "edae04b5efa8c133e8da9d9b0ee4676b0b1d4f400444383bbe95cfafdd4a6086"
REPORT = "b50da9819f280a5a6e203cddff145727e88c737471d6912867afcdecede35944"


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def recount(tabs,w):
    ranked = [sorted(tab,key=lambda i:(-dot(tab[i],w),i)) for tab in tabs]
    back = {j:i for i,j in enumerate(ranked[1])}
    return sum(back[i]>back[j] for i,j in combinations(ranked[0],2))


def directions(tabs,p,q):
    lo = F(4-q,16)
    for j in range(4):
        yield ["vertex",j],tuple(lo+F(q,4)*(i==j) for i in range(4))
    for mode,tab in enumerate(tabs):
        order = sorted(tab,key=lambda i:(-dot(tab[i],p),i))
        for i,j in zip(order,order[1:]):
            a = [x-y for x,y in zip(tab[i],tab[j],strict=True)]
            if not dot(a,p) or max(a)==min(a):
                continue
            d = [sum(a)-4*x for x in a]
            step = min((lo-x)/v for x,v in zip(p,d) if v<0)
            if step>0:
                yield [MODES[mode],i,j],tuple(x+step*v for x,v in zip(p,d))


def inspect(tabs,p,q,bound):
    lo = F(4-q,16)
    assert sum(p)==1 and min(p)>=lo and recount(tabs,p)==bound
    roots = 0
    for attempt,(direction,end) in enumerate(directions(tabs,p,q),1):
        assert sum(end)==1 and min(end)>=lo
        den = lcm(*(z.denominator for z in (*p,*end)))
        start = [int(z*den) for z in p]
        slope = [int(z*den)-k for z,k in zip(end,start)]
        lines = [{i:(dot(cols,start),dot(cols,slope)) for i,cols in tab.items()} for tab in tabs]
        record,effort = sweep(*lines,(F(1),))
        roots += effort["roots"]
        value,t = record[F(1)]
        if value>bound:
            w = [x+t*(y-x) for x,y in zip(p,end)]
            assert min(w)>=lo and sum(w)==1 and recount(tabs,w)==value
            return dict(segments=attempt,roots=roots,direction=direction,t=str(t),weight=list(map(str,w)),value=value)
    return dict(segments=attempt,roots=roots)


def study():
    tasks = setup()
    permutations = configuration(tasks)
    assert digest(ROOT/"plans/simplex-boundary.md")==PLAN
    path = ROOT/"reports/extended.json"
    assert digest(path)==REPORT
    answers = []
    for change in read(path)["changes"]:
        if change["status"]!="unknown":
            continue
        i,key,m = (change[j] for j in ("i","key","m"))
        task = tasks["final"][i]
        ids = permutations["indices"][task][:m]
        orig,req = read(file("final",i)),read(HERE4/f"four-{i:02d}.json")
        assert orig["subject"]==req["subject"]==task
        tables = [inspect_rows(orig,req,ids,k) for k in MODES]
        x = change["split"]
        p = [F(t,x["den"]) for t in x["weight"]]
        out = inspect(tables,p,FAMILIES[key],threshold(m))
        answers.append(dict(out,key=key,m=m,subject=task,was=threshold(m)))
    assert len(answers)==4
    return dict(plan=PLAN,equality=answers)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    print(json.dumps(study(),indent=1,sort_keys=True))
