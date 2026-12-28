"""Supplementary loss storage census on the pinned 168 original tile tables.

Use --measure once, targeting a NEW directory and recording stdout. Without
that flag recheck the measurements and emit the deterministic report.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from math import fsum, isfinite
from pathlib import Path
from statistics import median
from time import perf_counter

import budget
import frontier as fr
import loss_sketch as ls


ROOT = Path(__file__).resolve().parent.parent
CLOCK = ROOT/"reports/pack-clock.json"
KEYS = ("source", "group", "pack", "full_pack", "curve_pack", "unpack", "readback",
        "coefficient_check", "curve_check", "envelope_check", "reduce", "full_reduce",
        "lookup", "sketch_witness", "full_witness", "extra")
FIXED = ls.HEADER.size+ls.CHECK


def control(m,k,table,unit):
    """Same common shift format for 4 plain nonnegative costs per group."""
    values = [t*unit for row in table for pair in row for t in pair]
    return ls.frame(b"Q4A1",m,k,len(table),ls.compress(values),ls.compress([]))


def only_curve(m,k,points,unit):
    """An unsigned pair per deterministic point and one g-bit mask per point."""
    costs = [x*unit for s,f,_ in points for x in (s,f)]
    return ls.frame(b"Q4F1",m,k,len(points),ls.compress(costs),
                    (0,(m+63)//64,[mask for s,f,mask in points]))


def check_alternative(pack,data1,data2):
    header = ls.HEADER
    assert sha256(pack[:-ls.CHECK]).digest()==pack[-ls.CHECK:]
    tag,m,k,count,u,w,v,h = header.unpack_from(pack)
    assert tag in (b"Q4A1",b"Q4F1")
    assert len(data1)==count*(4 if tag==b"Q4A1" else 2)
    assert len(data2)==(0 if tag==b"Q4A1" else count)
    i = header.size+(len(data1)*w+7)//8
    first = ls.words(pack[header.size:i],len(data1),w)
    second = ls.words(pack[i:-ls.CHECK],len(data2),h)
    assert [a<<u for a in first]==data1 and [a<<v for a in second]==data2


def address(dest,i):
    return dest/f"projection-{i:03d}.q4"


def receipt(dest,i,writing):
    times = {}
    start = begin = perf_counter()

    def stop(what):
        nonlocal start
        now = perf_counter()
        assert what not in times
        times[what] = now-start
        start = now

    item = budget.load(i)
    costs = item["costs"]
    m,k,n1,n2 = costs["sizes"]
    assert n1==n2==32 and len(costs["rows"])==m
    tick = budget.ticks(costs)*ls.UNIT
    assert tick>0 and tick.denominator==1
    u = tick.numerator
    raw = item["results"]["tiled"]
    assert raw["width"]==64 and raw["completed"]
    pts = budget.read_points(raw,"deterministic")
    avg = budget.read_points(raw,"expected")
    stop("source")
    tab = fr.grouped(costs["rows"],64)
    stop("group")
    packet = ls.pack(m,k,*ls.grouped_coefficients(tab,u))
    stop("pack")
    full = control(m,k,tab,u)
    stop("full_pack")
    curve = only_curve(m,k,pts,u)
    stop("curve_pack")
    assert len(packet)<=ls.fixed_bytes(m,k)
    mm,kk,offs,diff = ls.unpack(packet)
    assert (mm,kk)==(m,k)
    stop("unpack")
    path = address(dest,i)
    if writing:
        with path.open("xb") as fp:
            fp.write(packet)
    assert path.read_bytes()==packet
    stop("readback")
    g = len(tab)
    # Separate reconstruction by forcing each single recipe change.
    common = [sum(r[0][j] for r in costs["rows"])*u for j in range(2)]
    assert common==offs
    for h in range(g):
        delta = [sum(row[1][j]-row[0][j] for row in costs["rows"][64*h:64*(h+1)])*u
                 for j in range(2)]
        assert [common[j]+delta[j] for j in range(2)]==list(ls.evaluate(offs,diff,1<<h))
    check_alternative(full,[t*u for opts in tab for pair in opts for t in pair],[])
    check_alternative(curve,[x*u for s,f,_ in pts for x in (s,f)],[mask for _,_,mask in pts])
    stop("coefficient_check")
    assert fr.staircase(pts) and fr.hull(pts)==avg
    for rows in (pts,avg):
        for s,f,mask in rows:
            assert ls.evaluate(offs,diff,mask)==(f*u,s*u)
    stop("curve_check")
    origin,moves = ls.reduce(offs,diff)
    stop("reduce")
    old,step = fr.reduce_choices(tab)
    stop("full_reduce")
    assert origin==(old[0]*u,old[1]*u,old[2])
    assert moves==[(a*u,b*u,h) for a,b,h in step]
    assert [(s*u,f*u,mask) for s,f,mask in avg]==fr.expected(origin,moves)
    # The inputs to the original exact merge agree, including all tie decisions.
    # No optimizer is rerun and no decision is inferred from an untrusted point.
    requests = [(F(p[0]),r,mean,p[1+int(not mean)]) for p in raw["probes"]
                for r,mean in ((pts,False),(avg,True))]
    assert len(requests)==12
    stop("envelope_check")
    answers = [fr.at(r,b,mean) for b,r,mean,_ in requests]
    stop("lookup")
    for (b,_,_,saved),ans in zip(requests,answers,strict=True):
        if ans is None:
            assert origin[0]>b*u and saved is None
            continue
        cost,modes = ans
        members = [(ls.evaluate(offs,diff,mask),p) for mask,p in modes]
        assert sum(p for _,p in members)==1 and all(p>0 for _,p in members)
        assert sum(x*p for (x,y),p in members)==cost*u
        assert sum(y*p for (x,y),p in members)<=b*u
        assert str(cost)==saved
    stop("sketch_witness")
    for (b,_,_,_),ans in zip(requests,answers,strict=True):
        fr.verify_choice(tab,b,ans)
    stop("full_witness")
    digest = sha256(packet).hexdigest()
    _,_,_,_,e0,w0,ed,wd = ls.HEADER.unpack_from(packet)
    info = dict(pos=i,name=item["name"],layer=item["layer"],shape=[m,k],g=g,
                bank=item["bank"],points=len(pts),mean_points=len(avg),
                raw=128*k, bound=ls.fixed_bytes(m,k), sketch=len(packet),
                full=len(full), curve=len(curve), offset_bits=w0, change_bits=wd,
                offset_unit=e0-532, change_unit=ed-313, sha256=digest,
                archive=budget.receipts()[i]["sha256"], acquisition_s=item["cost_s"])
    stop("extra")
    assert set(times)==set(KEYS)
    return info,times


def summary(rows):
    banks = {}
    for r in rows:
        assert banks.setdefault(r["bank"],r["raw"])==r["raw"]
    n = len(rows)
    out = {key:sum(r[key] for r in rows)
           for key in ("g","points","mean_points","raw","bound","sketch","full","curve")}
    out.update(n=n,distinct_banks=len(banks),unique_raw=sum(banks.values()),
               checked_masks=sum(1+r["g"] for r in rows),
               queries=12*n, acquisition_s=fsum(r["acquisition_s"] for r in rows))
    for dst in ("raw","bound","full","curve"):
        out["less_than_"+dst] = sum(r["sketch"]<r[dst] for r in rows)
    out["precheck"] = sum(r["bound"]<r["raw"] for r in rows)
    for key in ("offset_bits","change_bits","sketch"):
        z = [r[key] for r in rows]
        out[key+"_range"]=[min(z),median(z),max(z)]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--measure",type=Path,help="fresh destination, write raw times on stdout")
    ap.add_argument("--bank",type=Path,default=ls.BANK)
    ap.add_argument("--clock",type=Path,default=CLOCK)
    args = ap.parse_args()
    writing = args.measure is not None
    dest = args.measure if writing else args.bank
    t0 = perf_counter()
    if writing:
        dest.mkdir()
    assert set(budget.receipts())==set(range(168))
    recs,times = zip(*(receipt(dest,i,writing) for i in range(168)))
    elapsed = perf_counter()-t0
    assert sorted(dest.glob("*.q4"))==[address(dest,i) for i in range(168)]
    pins = [r["sha256"] for r in recs]
    if writing:
        out = dict(packets=pins, total_s=elapsed, timings=times)
    else:
        clock = json.loads(args.clock.read_bytes())
        assert clock["packets"]==pins and len(clock["timings"])==168
        for x in clock["timings"]:
            assert set(x)==set(KEYS) and all(isfinite(a) and a>=0 for a in x.values())
        stages = {k:fsum(x[k] for x in clock["timings"]) for k in KEYS}
        assert fsum(stages.values())<=clock["total_s"]+1e-7
        by_family = defaultdict(list)
        for row in recs:
            by_family[row["name"]].append(row)
        out = dict(all=summary(recs),family={k:summary(v) for k,v in by_family.items()},
                   clock=sha256(args.clock.read_bytes()).hexdigest(),reported_s=stages,
                   total_s=clock["total_s"],fixed_bytes=FIXED,records=recs)
    print(json.dumps(out,sort_keys=True,indent=2,allow_nan=False))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
