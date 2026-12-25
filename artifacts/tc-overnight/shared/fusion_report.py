"""Check all saved bank frontiers, global hulls and two stack point proofs.

The two incomplete all-budget searches are never run by this file.
"""
from collections import Counter
from fractions import Fraction as F
import json
import math
from pathlib import Path

import budget
import frontier as fr
import fusion
from shear_report import MODULI, unique
import stack_point as sp


HERE = Path(__file__).resolve().parent
STORE = HERE/"fused"


def read(p):
    return json.loads(p.read_bytes())


def rank(data,banks):
    many = [r for r in banks if len(r["ids"])>1]
    assert len(many)==48
    times = Counter()
    checks = peak = 0
    for j,r in enumerate(many):
        p = STORE/f"fused-rank-{j:02d}.json"
        assert budget.digest(p)==data["ranks"][j]
        obj = read(p)
        assert obj["source"]==budget.digest(HERE/"fused_rank.py")
        assert obj["snapshot"]==fusion.SNAPSHOT
        assert (obj["bank"],obj["positions"],obj["idx"])==(r["bank"],r["ids"],j)
        z = obj["proof"]
        g = 18 if len(r["ids"])==3 else 152
        assert z["g"]==g and z["certified"]
        assert [p for p,m in z["failed"]]+[z["prime"]]==list(MODULI[:len(z["failed"])+1])
        p = z["prime"]
        f = z["frame"]
        unique(f["keep"],64)
        unique(f["pivots"],65)
        assert 0<f["det"]<p and len(f["keep"])==len(f["pivots"])
        assert f["free"]==sorted(set(range(65))-set(f["pivots"])) and f["free"]
        for pos in r["ids"]:
            q = read(HERE/"shears"/f"shear-tile-{pos:03d}.json")
            assert q["bank"]==r["bank"] and q["sparse"]["frame"]==f
        assert z["check"]["block"]==384 and z["check"]["pivots"]==[z["check"]["det"]]
        assert 0<z["check"]["det"]<p and len(bytes.fromhex(z["check"]["residue_sha256"]))==32
        checks += obj["checked"]
        peak = max(peak,obj["peak_kib"])
        for key in ("setup_s","inputs_s","read_s","encode_s","test_s","elapsed_s"):
            assert math.isfinite(obj[key]) and obj[key]>=0
            times[key]+=obj[key]
    # Single consumers use the already tested tile frame, or the later basis test.
    earlier = read(HERE.parent/"reports"/"linear.json")["rows"]
    for row in banks:
        if len(row["ids"])==1:
            source = earlier[row["ids"][0]]["tile"]
            assert source["rank"]==1 and source["det"]>0 and source["source"] in ("basis","original")
    return dict(positions=len(many),checks=checks,peak=peak,times=times)


def compare(r):
    s,f = [r["curves"][k] for k in fusion.POLICIES]
    breaks = sorted({x[0] for x in s+f})
    infeasible = higher = equal = 0
    for b in breaks:
        xs = min(a for c,a,_ in s if c<=b)
        xf = min((a for c,a,_ in f if c<=b),default=None)
        if xf is None:
            infeasible += 1
        elif xf>xs:
            higher += 1
        else:
            assert xf==xs
            equal += 1
    return dict(bank=r["bank"],positions=r["ids"],points=[len(s),len(f)],
                identical=not (infeasible or higher),lost_feasibility=infeasible,
                worse=higher,same=equal,candidates=r["count"])


def proof(root,policy,unit):
    sub = root["answers"][policy]
    curves = [r["curves"][policy] for r in root["banks"]]
    parts = fusion.structure(root["banks"],policy)
    ordered = sorted(parts,key=lambda p:(len(p[1]),p[0]))
    used = peak = 0
    width = 1
    log = sub["work"]
    for stage,(i,choices,o,w) in zip(log["stages"],ordered):
        idx,a,b,nxt = stage
        assert (i,width,len(choices))==(idx,a,b) and 0<nxt<=a*b
        peak = max(peak,a+2*a*b)
        used += a*b
        width = nxt
    assert (used,peak)==(log["used"],log["peak"])
    assert peak<=fusion.MEMORY and used<=fusion.WORK
    j = len(log["stages"])
    assert not sub["done"] and j<len(ordered)
    idx,rows,_,_ = ordered[j]
    assert log["stop"]==[idx,width*len(rows),width+2*width*len(rows)]
    assert log["stop"][2]>fusion.MEMORY
    hull = budget.read_points(sub,"expected")
    assert fr.staircase(hull) and fr.hull(hull)==hull
    assert hull[0][0]==sum(t[0][0] for t in curves)
    assert hull[-1][1]==sum(t[-1][1] for t in curves)
    for row in hull:
        assert fusion.readback(parts,row[2])[0]==row
    # Direct lower certificates over the full local tables, one per segment.
    for (b,a,_),(s,f,_) in zip(hull,hull[1:]):
        x,y = a-f,s-b
        assert x>0 and y>0
        price = sum(min(y*p+x*q for q,p,_ in t) for t in curves)
        assert price==a*y+b*x==f*y+s*x
    worst = max((F(a-x,x),a-x) for (_,a,_),(_,x,_) in zip(hull,hull[1:]))
    drop = max(a-x for (_,a,_),(_,x,_) in zip(hull,hull[1:]))
    reply = sp.read_answer(STORE,policy)
    point = read(STORE/f"point-{policy}.json")
    reserve = STORE/f"point-{policy}.reserve"
    assert point["reserve"]==budget.digest(reserve)
    job = read(reserve)
    assert job["measure"]==budget.digest(HERE/"measure_point_checked.py")
    assert job["solver"]==budget.digest(HERE/"stack_point.py") and job["stack"]==sp.STACK
    z = point["result"]
    assert reply["status"]=="optimal" and len(reply["actions"])==168
    count = z["counter"]
    assert z["reserved"]+used<=fusion.WORK and count["opened"]==len(z["proof"])<=sp.BOXES
    inspected = sum(count[k] for k in ("local","ordered","finishing"))+point["check"]["read"]
    # Count the initial feasibility, incumbent, final witness and two current
    # entries per opened box, including repeated access to a cached row.
    inspected += (2*count["opened"]+3)*len(parts)
    assert inspected<=z["reserved"]<=sp.RESERVE
    short = {k:v for k,v in reply.items() if k!="actions"}
    assert F(short["interval_start"])<=fusion.baseline(root)<F(short["interval_end_exclusive"])
    short.update(boxes=len(z["proof"]),inspected_bound=inspected,leaves=point["check"]["prices"],
                 work=point["result"]["counter"],peak=point["peak_kib"],
                 times={k:point[k] for k in ("read_s","setup_s","solve_s","verify_s")})
    return hull,dict(vertices=len(hull),lower_second=str(hull[0][0]*unit),
                     lower_first=str(hull[-1][1]*unit),max_drop=str(drop*unit),
                     relative=str(worst[0]),midpoint=short,expected_middle=fusion.query(
                     root,"middle",policy,True)["first"],completed=j,expanded=used,peak=peak,
                     stop=log["stop"],times={k:v for k,v in sub.items() if k.endswith("_s")})


def bands(s,f,unit):
    assert f[0][0]>s[0][0]
    breaks = sorted({b for b,a,_ in f+s if b>=f[0][0]})
    intervals = []
    for i,b in enumerate(breaks):
        end = breaks[i+1] if i+1<len(breaks) else b
        lo = fr.at(f,end,True)[0]-fr.at(s,b)[0]
        hi = fr.at(f,b)[0]-fr.at(s,end,True)[0]
        assert 0<lo<=hi
        intervals.append(dict(start=str(b*unit),low=str(lo*unit),high=str(hi*unit)))
    lower = min(F(r["low"]) for r in intervals)
    upper = max(F(r["high"]) for r in intervals)
    assert lower==F(intervals[-1]["low"])==F(intervals[-1]["high"])
    return dict(events=len(breaks),low=str(lower),high=str(upper),cells=intervals)


def study():
    d = sp.load(STORE)
    for name,sha in d["pins"].items():
        path = HERE.parent/"checks" if name=="night_guard.py" else HERE
        assert budget.digest(path/name)==sha
    banks,meta = fusion.acquire()
    assert json.loads(json.dumps(banks))==d["banks"]
    assert all(meta[k]==v for k,v in d["meta"].items() if not k.endswith("_s"))
    unit = F(2)**d["meta"]["unit"]
    local = [compare(r) for r in d["banks"]]
    both = [r for r in local if len(r["positions"])>1]
    assert len(both)==48
    tally = dict(identical=sum(r["identical"] for r in both),
                 lost=sum(r["lost_feasibility"]>0 for r in both),
                 higher=sum(r["worse"]>0 for r in both),
                 alternatives=sum(sum(r["candidates"].values()) for r in local))
    sc,s = proof(d,"separate",unit)
    fc,f = proof(d,"fused",unit)
    diff = F(f["midpoint"]["first"])-F(s["midpoint"]["first"])
    band = bands(sc,fc,unit)
    assert F(band["low"])<=diff<=F(band["high"])
    return dict(meta=d["meta"],work_s=d["total_s"],peak=d["peak_kib"],tally=tally,local=local,
                separate=s,fused=f,rank=rank(d,banks),difference=str(diff),bounds=band)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    print(json.dumps(study(),indent=1,sort_keys=True))
