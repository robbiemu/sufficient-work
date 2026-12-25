"""Exact bank and layer-stack queries from the frozen shared-activation study.

The second budget is a rational squared loss over the stack. The default is
the 96-bank policy. A response includes every activation arm and weight mask.
No raw inputs or numerical packages are required.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product,groupby
import json
from pathlib import Path
from time import perf_counter

import budget
import frontier as fr
import joint_menu as jm
import wire


ROOT = Path(__file__).resolve().parent
SNAPSHOT = "83e0205f52129dd029fd7d1ca1dfd931b880214804933fb7bea6ac0ab3722514"
POLICIES = ("separate","fused")
MEMORY = 1_000_000
WORK = 50_000_000


def prune(points):
    best = []
    for z in sorted(points):
        if not best or z[1]<best[-1][1]:
            best.append(z)
    assert best
    return best


def compose(rows,shared):
    """One to three projections. The common activation pair is the only coupling."""
    keys = list(rows[0])
    assert all(list(r)==keys for r in rows)
    if shared:
        choices = [[r[arm] for r in rows] for arm in keys]
    else:
        choices = [[prune([p for arm in keys for p in r[arm]]) for r in rows]]
    points = [(sum(c[0] for c in part),sum(c[1] for c in part),tuple(c[2] for c in part))
              for group in choices for part in product(*group)]
    trace = {p[2]:p[:2] for p in points}
    assert len(trace)==len(points)
    winners = prune(points)
    assert fr.staircase(winners)
    # Check at every distinct break, including alternatives discarded at ties.
    for b in set(v[0] for v in points):
        assert min(a for y,a,_ in winners if y<=b)==min(a for y,a,_ in points if y<=b)
    return winners,len(points)


def acquire(folder=None,tick=lambda:None):
    start = perf_counter()
    snap = (folder or ROOT.parent/"checks")/"worker.json"
    assert budget.digest(snap)==SNAPSHOT
    prev = json.loads(snap.read_bytes())
    inputs = []
    names = {}
    for i in range(168):
        tick()
        p = (folder or ROOT/"private")/f"private-{i:03d}.json"
        assert budget.digest(p)==prev["files"][p.name]["sha256"]
        o = json.loads(p.read_bytes())
        assert o["pos"]==i and o["covered"] and o["result"]["complete"]
        inputs.append(o)
        names.setdefault(o["bank"],[]).append(i)
    exponent = min(v["units"]["unit"] for v in inputs)
    assert len(names)==96
    leaf = []
    weight_bytes = 0
    checks = masks = 0
    misses = []
    for i,rec in enumerate(inputs):
        tick()
        x = wire.acquire(i,folder)
        assert x["refs"]==[prev["files"][s]["sha256"] for s in
                           (f"projection-{i:03d}.json.gz",f"private-{i:03d}.json",f"lowbits-{i:03d}.json")]
        assert rec["units"]==x["units"] and rec["x_alt"] and rec["groups"]["proof"]
        unit = rec["units"]
        times = unit["gcd"]<<(unit["unit"]-exponent)
        options = {}
        rates = []
        for arm in x["arms"]:
            raw = jm.decode(rec["result"]["arms"][arm])
            jm.validate(x["tables"][arm],raw)
            copies = []
            for b,a,z in raw:
                tag = (int(arm,2)<<x["g"])|z
                size,second,first,_ = wire.realize(x,tag)
                assert (second,first)==(b,a)
                if size>wire.cap(x,14):
                    misses.append([i,arm,hex(z),size,wire.cap(x,14)])
                rates.append(size)
                masks += 1
                copies.append((times*b,times*a,(arm,z)))
            options[arm] = copies
        leaf.append((options,x["xbytes"]))
        weight_bytes += x["m"]*(x["k"]//2+2)
        checks += len(options)
    read = perf_counter()
    banks = []
    for bank,ids in names.items():
        base = inputs[ids[0]]
        assert all((inputs[i]["groups"],inputs[i]["allowed"],inputs[i]["x_alt"],leaf[i][1])==
                   (base["groups"],base["allowed"],base["x_alt"],leaf[ids[0]][1]) for i in ids)
        assert len(ids) in (1,2,3)
        rec = dict(bank=bank,ids=ids,activation=leaf[ids[0]][1],count={},curves={})
        for policy in POLICIES:
            pts,used = compose([leaf[i][0] for i in ids],policy=="fused")
            rec["count"][policy] = used
            rec["curves"][policy] = pts
        banks.append(rec)
    return banks,dict(unit=exponent,masks=masks,checks=checks,misses=misses,weight_bytes=weight_bytes,
                      separate_xbytes=sum(cost for _,cost in leaf),
                      fused_xbytes=sum(r["activation"] for r in banks),
                      read_s=read-start,combine_s=perf_counter()-read)


def structure(banks,policy):
    offset = bits = 0
    out = []
    for i,r in enumerate(banks):
        choices = r["curves"][policy]
        width = (len(choices)-1).bit_length()
        out.append((i,choices,offset,width))
        offset += width
    return out


def readback(parts,tag):
    assert tag>=0
    b = a = total = 0
    code = []
    for i,choices,off,w in parts:
        z = (tag>>off)&((1<<w)-1)
        y,x,_ = choices[z]
        a += x
        b += y
        code.append(z)
        total += w
    assert tag < 1<<total
    return (b,a,tag),code


def convex(parts):
    """Minkowski sum of convex polygons, restricted to their efficient edges."""
    b = sum(r[1][0][0] for r in parts)
    a = sum(r[1][0][1] for r in parts)
    tag = 0
    curve = [(b,a,tag)]
    steps = []
    for i,choices,offset,width in parts:
        p = fr.hull([(y,x,j) for j,(y,x,_) in enumerate(choices)])
        for (s,f,j),(t,g,k) in zip(p,p[1:]):
            steps.append((F(f-g,t-s),t-s,g-f,(k-j)<<offset))
    for _,items in groupby(sorted(steps,reverse=True),key=lambda t:t[0]):
        for _,db,da,dt in items:
            b,a,tag = b+db,a+da,tag+dt
        curve.append((b,a,tag))
    assert fr.staircase(curve)
    return curve


def exact(parts,tick=lambda:None,work=WORK,memory=MEMORY):
    points = [(0,0,0)]
    used = peak = 0
    steps = []
    for i,choices,offset,width in sorted(parts,key=lambda u:(len(u[1]),u[0])):
        tick()
        n = len(points)*len(choices)
        bound = len(points)+2*n
        if used+n>work or bound>memory:
            return None,dict(stages=steps,used=used,peak=peak,stop=[i,n,bound])
        candidates = [(y+b,x+a,t+(j<<offset)) for j,(y,x,_) in enumerate(choices) for b,a,t in points]
        assert len(candidates)==n
        # Sort in place so no third table of generated candidates is needed.
        candidates.sort()
        nxt = []
        for c in candidates:
            if not nxt or c[1]<nxt[-1][1]:
                nxt.append(c)
        used += n
        peak = max(peak,bound)
        steps.append([i,len(points),len(choices),len(nxt)])
        points = nxt
        del candidates
    return points,dict(stages=steps,used=used,peak=peak,stop=None)


def solve(banks,policy,tick=lambda:None):
    parts = structure(banks,policy)
    t0 = perf_counter()
    h = convex(parts)
    t1 = perf_counter()
    pts,work = exact(parts,tick)
    t2 = perf_counter()
    if pts is not None:
        assert fr.staircase(pts)
        assert [v[:2] for v in fr.hull(pts)]==[v[:2] for v in h]
    for curve in (h,pts):
        if curve is not None:
            for j,p in enumerate(curve):
                if j%2048==0:
                    tick()
                assert readback(parts,p[2])[0]==p
    t3 = perf_counter()
    result = dict(done=pts is not None,expected=jm.encode(h),mixed_sha256=fr.curve_digest(h),
                  work=work,convex_s=t1-t0,integer_s=t2-t1,verify_s=t3-t2)
    if pts is not None:
        result.update(deterministic=jm.encode(pts),deterministic_sha256=fr.curve_digest(pts))
    result["encode_s"] = perf_counter()-t3
    return result


def baseline(root):
    unit = F(2)**root["meta"]["unit"]
    r = root["answers"]["separate"]
    c = r["expected"]
    return unit*F(c[0][0]+c[-1][0],2)


def query(root,request,policy,mean=False):
    bits = root["meta"]
    unit = F(2)**bits["unit"]
    budget_sse = baseline(root) if request=="middle" else F(request)
    req = budget_sse/unit
    x = root["answers"][policy]
    hull = budget.read_points(x,"expected")
    info = dict(policy=policy,second_budget=str(budget_sse),mean=mean,
                minimum_second=str(unit*hull[0][0]),activation_bytes=bits[policy+"_xbytes"],
                weight_bytes=bits["weight_bytes"])
    best = fr.at(hull,req,True)
    if best is None:
        return dict(info,status="infeasible")
    if not mean and len(best[1])>1:
        if not x["done"]:
            return dict(info,status="unresolved",lower=str(best[0]*unit),
                        feasible=str(fr.at(hull,req)[0]*unit))
        best = fr.at(budget.read_points(x,"deterministic"),req)
    parts = structure(root["banks"],policy)
    modes = []
    for tag,p in best[1]:
        (b,a,_),choice = readback(parts,tag)
        actions = []
        for rec,j in zip(root["banks"],choice,strict=True):
            y,v,tags = rec["curves"][policy][j]
            if policy=="fused":
                assert len(set(arm for arm,mask in tags))==1
            actions.extend([i,arm,hex(mask)] for i,(arm,mask) in zip(rec["ids"],tags,strict=True))
        assert [r[0] for r in actions]==list(range(168))
        modes.append(dict(probability=str(p),first=str(unit*a),second=str(unit*b),actions=actions))
    assert sum(F(r["probability"])*F(r["first"]) for r in modes)==unit*best[0]
    second = sum(F(r["probability"])*F(r["second"]) for r in modes)
    assert second<=budget_sse
    return dict(info,status="optimal",first=str(unit*best[0]),second=str(second),modes=modes)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("second",help="physical second SSE or middle (separate profile)")
    ap.add_argument("--policy",choices=POLICIES,default="fused")
    ap.add_argument("--mean",action="store_true")
    args = ap.parse_args()
    out = json.loads((ROOT/"fused"/"stack.json").read_bytes())
    print(json.dumps(query(out,args.second,args.policy,args.mean),sort_keys=True,indent=1))


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    main()
