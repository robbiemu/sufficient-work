"""Two squared errors plus byte length for the frozen W4A8 transfer format.

Local query: python3.11 -B shared/wire.py 1 middle 50432 --policy joint
The second bound is in physical squared-error units or a registered alias.
The integer byte limit includes weight scales, format, and padding.
Only saved tables and the requested index are read.
"""
import argparse
import base64
from bisect import bisect_right
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter
import zlib

import budget
import joint_menu as jm


ROOT = Path(__file__).resolve().parent
W = (50,54,57,66)
HELD = 200_000
WORK = 10_000_000
POLICIES = ("base","joint")


class Limited(Exception):
    pass


def sources(i, folder=None):
    tables = folder or ROOT/"tables"
    budget.TABLES = tables
    b = budget.receipts()[i]["sha256"]
    private = (folder or ROOT/"private")/f"private-{i:03d}.json"
    low = (folder or ROOT/"transfer")/f"lowbits-{i:03d}.json"
    return [b,budget.digest(private),budget.digest(low)], private, low


def acquire(i, folder=None):
    refs,p,z = sources(i,folder)
    old = budget.load(i)
    priv = json.loads(p.read_bytes())
    low = json.loads(z.read_bytes())
    assert priv["covered"] and priv["result"]["complete"]
    assert priv["table"] == low["table"] == refs[0]
    assert priv["pos"] == low["pos"] == old["pos"] == i
    units,tables,base = jm.assemble(old,priv["extra"])
    assert units == priv["units"] and jm.encode(base) == priv["result"]["arms"]["00"]
    allowed = priv["allowed"]
    assert "00" in allowed and set(allowed) <= set(tables)
    m,k,*_ = old["costs"]["sizes"]
    assert m % 64 == 0 and k % 16 == 0
    profiles = []
    for arm in low["profiles"]:
        assert len(arm["tags"]) == m and all(16*sum(x)==k for x in arm["tags"])
        rates = [sum(a*b for a,b in zip(row,W,strict=True)) for row in arm["tags"]]
        profiles.append([sum(rates[j:j+64]) for j in range(0,m,64)])
    rates = list(zip(*profiles,strict=True))
    g = m//64
    assert len(rates) == g and all(0 < a <= b for a,b in rates)
    assert all(len(t)==g for t in tables.values())
    floor = [(s,f) for s,f,_ in base]
    joint = [(s,f) for s,f,*_ in priv["result"]["steps"]]
    assert joint and floor and len(allowed) == len(set(allowed))
    return dict(refs=refs,units=units,tables=tables,arms=allowed,rates=rates,
                m=m,k=k,g=g,base=floor,joint=joint,layer=old["layer"],name=old["name"],
                middle=F(floor[0][0]+floor[-1][0],2),xbytes=old["x_bits"]//8)


def price(x,bits):
    return 1+2*x["m"]+min(x["m"]*x["k"]//2,(bits+7)//8)


def cap(x,quarters):
    # Includes the one-byte mode. Scales charged separately, then added here.
    return quarters*x["m"]*x["k"]//32+2*x["m"]


def fields(x,tag):
    k = format(tag >> x["g"],"02b")
    assert k in x["arms"]
    return k,tag % (1 << x["g"])


def realize(x,tag):
    arm,mask = fields(x,tag)
    bits = a = b = 0
    for i,(cost,r) in enumerate(zip(x["tables"][arm],x["rates"],strict=True)):
        j = (mask >> i) & 1
        bits += r[j]
        a += cost[j][0]
        b += cost[j][1]
    return price(x,bits),b,a,tag


def prune(points,tick=lambda:None):
    """Sweep unpadded bits, then second error. Maintain a decreasing first envelope."""
    second, first, kept = [],[],[]
    for i,z in enumerate(sorted(points)):
        if i%65536 == 0:
            tick()
        _,b,a,_ = z
        j = bisect_right(second,b)
        if j and first[j-1] <= a:
            continue
        if j and second[j-1] == b:
            j -= 1
        k = j
        while k < len(first) and first[k] >= a:
            k += 1
        second[j:k] = [b]
        first[j:k] = [a]
        kept.append(z)
    return kept


def independent(points,tick=lambda:None):
    """Different sweep. Binary indexed tree of minimum rates at each first-loss prefix."""
    slots = {a:i+1 for i,a in enumerate(sorted(set(p[2] for p in points)))}
    size = len(slots)+1
    tree = [None]*size
    kept = []
    # Compare seconds first, then firsts, rates and finally witness IDs.
    for i,(b,a,c,q) in enumerate(sorted((b,a,c,q) for c,b,a,q in points)):
        if i%65536 == 0:
            tick()
        j = slots[a]
        while j and (tree[j] is None or tree[j] > c):
            j -= j & -j
        if j:
            continue
        kept.append((c,b,a,q))
        j = slots[a]
        while j < size:
            if tree[j] is not None and tree[j] <= c:
                break
            tree[j] = c
            j += j & -j
    return sorted(kept)


def brute(x,key):
    """All masks in Gray order, no dominance shortcuts."""
    t = x["tables"][key]
    r = x["rates"]
    b = sum(row[0][1] for row in t)
    a = sum(row[0][0] for row in t)
    c = sum(pair[0] for pair in r)
    tag = int(key,2) << x["g"]
    out = [(price(x,c), b, a, tag)]
    for i in range(1,1 << x["g"]):
        bit = i & -i
        j = bit.bit_length()-1
        tag ^= bit
        s = 1 if tag & bit else -1
        c += s*(r[j][1]-r[j][0])
        a += s*(t[j][1][0]-t[j][0][0])
        b += s*(t[j][1][1]-t[j][0][1])
        out.append((price(x,c), b, a, tag))
    return out


def pack(x,points):
    # This file is an offline calibration index. No tags are charged as extra decoder fields.
    w = (x["g"]+2+7)//8
    data = b"".join(tag.to_bytes(w,"little") for _,_,_,tag in points)
    return dict(n=len(points),width=w,sha256=sha256(data).hexdigest(),
                data=base64.b64encode(zlib.compress(data,6)).decode("ascii"))


def unpack(x,book):
    w = (x["g"]+2+7)//8
    assert w==book["width"]
    raw = zlib.decompress(base64.b64decode(book["data"],validate=True))
    assert sha256(raw).hexdigest()==book["sha256"] and len(raw)==w*book["n"]
    return [realize(x,int.from_bytes(raw[j:j+w],"little")) for j in range(0,len(raw),w)]


def curve(points,limit):
    h = []
    for b,a,c,t in sorted((b,a,c,t) for c,b,a,t in points if limit is None or c<=limit):
        if not h or h[-1][1]>a:
            h.append((b,a,c,t))
    return h


def optimum(points,bound,limit):
    return min(((a,b,c,t) for c,b,a,t in points
                if b<=bound and (limit is None or c<=limit)),default=None)


def describe(x,points,policy):
    """Threshold and the three prespecified budgets. Point counts include all losses."""
    top = curve(points,None)
    assert [(b,a) for b,a,_,_ in top] == x[policy]
    target = x["middle"]
    free = optimum(points,target,None)
    assert free is not None
    required = max(c for b,a,c,t in top)
    lo = min(p[0] for p in points)
    hi = price(x,sum(y for _,y in x["rates"]))
    assert lo == price(x,sum(y for y,_ in x["rates"])) <= required <= hi
    summary = {}
    for j in (13,14,15):
        limit = cap(x,j)
        now = curve(points,limit)
        mid = optimum(points,target,limit)
        same = [(b,a) for b,a,_,_ in now]==x[policy]
        assert same == (required<=limit)
        assert bool(now) == (lo<=limit)
        status = "infeasible" if mid is None else "equal" if mid[0]==free[0] else "higher"
        assert mid is None or mid[0] >= free[0]
        summary[str(j)] = dict(limit=limit,values=len(now),full=same,mid=mid,status=status,
                               floor=now[0][0] if now else None)
    return dict(points=len(points),unlimited=len(top),least=lo,all_answers=required,
                all_masks=hi,mid=free,limits=summary)


def build(x, tick=lambda:None, held=HELD, work=WORK):
    """No state is reused between activation arms. One execution budget covers them."""
    expanded = exhaustive = peak = evidence = verified = 0
    stages,results,books,byarm = {},{},{},{}
    verify_s = exhaustive_s = search_s = output_s = 0.
    stop = None
    try:
        for arm in x["arms"]:
            assert x["arms"][0]=="00"
            path = [(0,0,0,int(arm,2)<<x["g"])]
            log = dict(retained=[],expanded=0)
            stages[arm] = log
            for j,(cost,rate) in enumerate(zip(x["tables"][arm],x["rates"],strict=True)):
                tick()
                start = perf_counter()
                count = 2*len(path)
                if count + expanded > work:
                    raise Limited("expansions "+arm+" "+str(j))
                expanded += count
                log["expanded"] += count
                points = [(c+rate[d],b+cost[d][1],a+cost[d][0],q | (d<<j))
                          for c,b,a,q in path for d in (0,1)]
                path = prune(points,tick)
                search_s += perf_counter()-start
                log["retained"].append(len(path))
                peak = max(peak,len(path))
                if len(path) > held:
                    raise Limited("retained "+arm+" "+str(j))
                start = perf_counter()
                assert independent(points,tick)==path
                verified += len(points)
                verify_s += perf_counter()-start
                del points
            start = perf_counter()
            paid = [(price(x,c),b,a,t) for c,b,a,t in path]
            # Rounding and the cap can remove previously incomparable triples.
            arm_curve = prune(paid,tick)
            byarm[arm] = arm_curve
            search_s += perf_counter()-start
            start = perf_counter()
            assert independent(paid,tick)==arm_curve
            verified += len(paid)
            verify_s += perf_counter()-start
            if x["g"]<=14:
                start = perf_counter()
                all_rows = brute(x,arm)
                assert [q[:3] for q in independent(all_rows,tick)] == [q[:3] for q in arm_curve]
                exhaustive += len(all_rows)
                exhaustive_s += perf_counter()-start
                del all_rows
            log["framed"] = len(arm_curve)
            if arm=="00":
                start = perf_counter()
                results["base"] = describe(x,arm_curve,"base")
                books["base"] = pack(x,arm_curve)
                assert unpack(x,books["base"]) == arm_curve
                output_s += perf_counter()-start
        start = perf_counter()
        union = [p for a in byarm.values() for p in a]
        joint = prune(union,tick)
        search_s += perf_counter()-start
        start = perf_counter()
        assert independent(union,tick) == joint
        verified += len(union)
        evidence = len(union)
        verify_s += perf_counter()-start
        start = perf_counter()
        results["joint"] = describe(x,joint,"joint")
        books["joint"] = pack(x,joint)
        assert unpack(x,books["joint"]) == joint
        output_s += perf_counter()-start
    except Limited as exc:
        stop = str(exc)
    return dict(complete=stop is None,stop=stop,expanded=expanded,peak=peak,exhaustive=exhaustive,
                union=evidence,verified=verified,stages=stages,results=results,books=books,
                search_s=search_s,verify_s=verify_s,exhaustive_s=exhaustive_s,output_s=output_s)


def query(i, request, limit, policy):
    src = ROOT/"wire"/f"wire-{i:03d}.json"
    if not src.exists():
        return dict(status="unknown",reason="missing receipt")
    stored = json.loads(src.read_bytes())
    x = acquire(i)
    assert stored["pos"] == i and stored["refs"] == x["refs"]
    run = stored["study"]
    if policy not in run["books"]:
        return dict(status="unknown",reason=run["stop"])
    start = perf_counter()
    points = unpack(x,run["books"][policy])
    assert points == sorted(points)
    if policy=="base":
        assert all(fields(x,t)[0]=="00" for *_,t in points)
    decode = perf_counter()-start
    start = perf_counter()
    rate = jm.rational_unit(x["units"])
    presets = dict(middle=x["middle"],first=F(x["base"][0][0]),last=F(x["base"][-1][0]))
    b = presets[request] if request in presets else F(request)/rate
    feasible = optimum(points,b,limit)
    threshold = min((s for c,s,a,t in points if c<=limit),default=None)
    out = dict(pos=i,layer=x["layer"],name=x["name"],policy=policy,limit=limit,
               max_second=str(b*rate),activation_bytes=x["xbytes"],index_count=len(points),
               floor=None if threshold is None else str(rate*threshold))
    if feasible is None:
        assert threshold is None or threshold>b
        return dict(out,status="infeasible",decode_s=decode,query_s=perf_counter()-start)
    a,s,c,t = feasible
    arm,mask = fields(x,t)
    assert realize(x,t)==(c,s,a,t) and c<=limit and s<=b
    return dict(out,status="optimal",weight_bytes=c,all_bytes=c+x["xbytes"],arm=arm,
                mask_hex=hex(mask),first=str(a*rate),second=str(s*rate),decode_s=decode,
                query_s=perf_counter()-start)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pos",type=int)
    ap.add_argument("second",help="rational SSE or first, middle, last of original tiled frontier")
    ap.add_argument("bytes",type=int,help="weights including scales and flag")
    ap.add_argument("--policy",choices=POLICIES,default="joint")
    a = ap.parse_args()
    if not 0 <= a.pos < 168:
        ap.error("index out of range")
    print(json.dumps(query(a.pos,a.second,a.bytes,a.policy),indent=2,sort_keys=True))


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    main()
