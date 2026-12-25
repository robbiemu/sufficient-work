"""Run from artifacts/tc-overnight. Only toy tables use subset enumeration."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from math import ceil, floor
from pathlib import Path
from statistics import median
import gzip
import json
import subprocess
import sys


TABLES = Path("shared/tables")
W, M = 50_000_000, 1_000_000
NAMES = ("absmax", "clipped")
CAPS = {123:1570, 138:1390, 144:2713, 151:3182, 158:5796, 165:1372, 166:1975}


def chain(cs, vs):
    return all(c <= d for c,d in pairwise(cs)) and all(v >= w for v,w in pairwise(vs))


def toys():
    # All ordered pairs of small positive switches, including both orders of ties.
    def best(ps, b):
        return max(g for k,g in ps if k <= b)

    cases = 0
    for items in product(product(range(1, 4), repeat=2), repeat=2):
        (c,v), (d,w) = sorted(items, key=lambda x: F(*x))
        pairs = [(0,0), (c,v), (d,w), (c+d,v+w)]
        prefixes = pairs[:2] + pairs[-1:]
        assert chain([c,d],[v,w]) == all(best(pairs,b)==best(prefixes,b) for b,_ in pairs)
        for (b,a),(e,h) in pairwise(prefixes):
            rho = F(h-a, e-b)
            slack = abs(rho*c-v) + abs(rho*d-w)  # One incident term vanishes.
            for t in range(2*b,2*e):
                x = F(t,2)
                optimum = best(pairs,x)
                assert a <= optimum <= a+rho*(x-b)
                if rho*(x-b) <= slack:
                    assert optimum == a
            cases += 1
    # Two identical switches. Coalescing misses a feasible strict improvement.
    assert best([(0,0),(2,2)],1) < best([(0,0),(1,1),(2,2)],1)
    print("Toy tables", cases//2, "prefix intervals", cases)


def add(ps):
    a = b = 0
    for x,y in ps:
        a += x
        b += y
    return a,b


def cost(table, mask):
    assert 0 <= mask < 1 << len(table)
    return add(row[mask >> i & 1] for i,row in enumerate(table))


def reconstruct(table):
    # Begin at the first-loss floor. Undo switches at increasing prices.
    a,b = add(min(row) for row in table)
    mask = sum((y < x) << i for i,(x,y) in enumerate(table))
    switches = []
    for i, ((l,r),(u,t)) in enumerate(table):
        if (l-u)*(r-t) < 0:
            v,c = abs(l-u),abs(r-t)
            switches.append((F(v,c), c, v, i))
    assert len({x[0] for x in switches}) == len(switches)
    switches.sort()
    points = [(a,b,mask)]
    for _,c,v,i in switches:
        a += v
        b -= c
        mask ^= 1 << i
        points.append((a,b,mask))
    assert cost(table,mask) == (a,b)
    assert (b,a) == add(min((y,x) for x,y in row) for row in table)
    return points[::-1], switches[::-1]


def metrics(points, steps):
    cs = [q[1] for q in steps]
    vs = [q[2] for q in steps]
    rates = [q[0] for q in steps]
    exact = chain(cs,vs)
    excess = max((F(a,u)-1 for (a,_,_),(u,_,_) in pairwise(points)), default=F(0))
    width = F(1)
    if not exact:
        smallest = min(cs)
        total = 0
        for j,rate in enumerate(rates):
            # Distance to a neighboring rate as a fraction of the active rate.
            gap = min(abs(rates[k]/rate-1) for k in (j-1,j+1) if 0 <= k < len(rates))
            total += min(cs[j], floor(smallest*gap))
        width = F(total,sum(cs))
    return exact,excess,width,max(cs,default=0)


def midpoint(i, table, points, unit):
    budget = F(points[0][1]+points[-1][1],2)
    (a,b,m),(u,t,_) = next((p,q) for p,q in pairwise(points) if p[1] <= budget < q[1])
    n,d = a-u,t-b
    support = sum(min(x*d+y*n for x,y in row) for row in table)
    assert support == a*d+b*n
    lower = (support-budget*n)/d
    # Even the exact local slack test is inconclusive here.
    shortfalls = [abs(d*(x-u)+n*(y-t)) for (x,y),(u,t) in table if (x-u)*(y-t)<0]
    assert shortfalls.count(0) == 1
    assert min(s for s in shortfalls if s) < (budget-b)*n
    # Check the CLI separately from the supporting line and mask reconstruction.
    args = [sys.executable, "-B", "shared/budget.py", str(i), "middle", "--policy", "row"]
    z = json.loads(subprocess.check_output(args))
    assert z["status"] == "unresolved" and F(z["max_second"]) == unit*budget
    assert F(z["lower_first"]) == lower*unit and F(z["feasible_first"]) == a*unit
    assert int(z["feasible_mask_hex"],16) == m and cost(table,m) == (a,b)
    assert floor(lower*unit*100000) == 99463495 and ceil(a*unit*100000) == 99466066
    print("Position", i, "midpoint, lower, upper", *(f"{float(unit*y):.9f}" for y in (budget,lower,a)))


def audit(i, kind, table, rec, saved, out, gains, unit):
    points,steps = reconstruct(table)
    A,B,mask = points[-1]
    assert A > 0 and (A,B) == cost(table,mask)
    data = "".join(f"{b} {a} {m:x}\n" for a,b,m in points).encode("ascii")
    assert sha256(data).hexdigest() == rec["mixed_sha256"]
    assert rec["mixed_count"] == len(points) == rec["conflicts"] + 1
    assert rec["blocks"] == len(table) and rec["reserve"] == 65+len(steps)
    assert rec["first"] == [points[0][1],points[0][0]] and rec["last"] == [B,A]
    chain_ok,ratio,width,max_cost = metrics(points,steps)
    cap = not rec["completed"]
    if not cap:
        assert chain_ok == (rec["count"] == len(points))
        assert rec["high_pair"] + rec["reserve"] <= rec["start_slots"]
    else:
        ref = rec["refusal"]
        sizes = ref["sizes"]
        assert kind == "row" and not chain_ok and ratio < F(58,10000)
        assert ceil(ratio*10**6) == CAPS[i]
        fixed = F(points[0][0],A)-1
        assert fixed > F(5,100)  # One fixed mask cannot work across all budgets.
        assert ref["next_group"] == steps[len(sizes)-1][3] and ref["before"] == sizes[-1]
        assert rec["expanded"] == ref["expanded"] == 2*sum(sizes[:-1])
        assert rec["expanded"] <= rec["start_work"] < rec["expanded"]+2*sizes[-1]
        assert ref["worst_resident"] == 3*sizes[-1]
        assert 3*max(sizes)+rec["reserve"] <= rec["start_slots"]
        at_max = next(j for j,(_,_,v,_) in enumerate(steps) if F(v,points[j+1][0]) == ratio)
        print("Cap",i,"count",len(steps),"worst step",at_max+1,"bound",ratio,"ceiling",CAPS[i],
              "ppm, fixed mask excess at least",f"{floor(10**8*fixed)/10**6:.6f}%")
        if i == 158:
            midpoint(i,table,points,unit)

    if kind == "tiled":
        det = [(a,b,int(m,16)) for b,a,m in rec["deterministic"]]
        assert len(det) == rec["count"] and set(points) <= set(det)
        assert all(cost(table,m) == (a,b) for a,b,m in det)
        assert all(a>u and b<t for (a,b,_),(u,t,_) in pairwise(det))
        # Every extra point must be strictly above the adjacent expected chord.
        pset = set(points)
        for a,b,m in det:
            if (a,b,m) in pset:
                continue
            (x,y,_),(u,t,_) = next((p,q) for p,q in pairwise(points) if p[1]<b<q[1])
            assert (a-x)*(t-y) > (u-x)*(b-y) and F(x,a)-1 <= ratio
        out["size_after_reduction"] += 1 << len(steps)
        out["pareto"] += len(det)
        out["unsupported"] += len(det)-len(points)
        out["midgap"] += F(rec["probes"][2][1]) < F(rec["probes"][2][2])
    out["switches"] += len(steps)
    out["conflicts"] += bool(steps)
    out["chains"] += chain_ok
    out["multiple"] += len(steps)>1
    out["chain_multi"] += chain_ok and len(steps)>1
    out["complete"] += not cap
    out["max_count"] = max(out["max_count"], rec.get("count",0))
    assert rec["probes"][0] == [str(points[0][1]-1),None]+([] if cap else [None])

    baselines = {}
    uniform = [add(row[j] for row in table) for j in range(2)]
    out["clipped_improves_at_absmax"] += (uniform[1][0]<uniform[0][0] and uniform[1][1]<=uniform[0][1])
    for j,key in enumerate(NAMES):
        named,limit = uniform[j]
        assert rec[key] == [limit,named]
        best = min(a for a,b in uniform if b<=limit)
        opt = A if kind=="row" else min(a for a,b,_ in det if b<=limit)
        assert 0 < A <= opt <= best <= named
        pair = (1-F(opt,named),1-F(opt,best))
        gains[key].append(pair)
        probe = rec["probes"][4+j]
        assert F(probe[0])==limit and (cap or F(probe[2])==opt)
        if B <= limit:
            assert opt==A and F(probe[1])==A
            baselines[key] = list(map(str,pair))
        else:
            assert kind=="tiled" and opt>A
            out["excluded_"+key] += 1
    assert saved == dict(pos=i, kind=kind, switches=len(steps), chain=chain_ok, cap=cap,
                         certified_width=str(width), relative_max=str(ratio), max_step_second=max_cost,
                         baselines=baselines)


def summarize(name, records, summary):
    assert summary["n"] == len(records)
    rs = [F(z["relative_max"]) for z in records]
    widths = [F(z["certified_width"]) for z in records]
    assert float(median(rs)) == summary["median_worst"] and float(max(rs)) == summary["max_worst"]
    assert records[rs.index(max(rs))]["pos"] == summary["max_at"]
    assert float(median(widths)) == summary["median_certified"]
    assert float(min(widths)) == summary["min_certified"]
    assert summary["chain"] == sum(z["chain"] for z in records)
    assert summary["multiple"] == sum(z["switches"]>1 for z in records)
    assert summary["chain_multi"] == sum(z["switches"]>1 and z["chain"] for z in records)
    for key in NAMES:
        pairs = [z["baselines"][key] for z in records if key in z["baselines"]]
        named,uniform = [[F(x) for x in values] for values in zip(*pairs)]
        assert summary["baselines"][key] == dict(n=len(pairs),median_named=float(median(named)),
            median_uniform=float(median(uniform)),strict_uniform=sum(x>0 for x in uniform))
    print(name, len(records), "median and maximum percent bounds",
          *(f"{float(x*100):.9f}" for x in (median(rs),max(rs))))


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    toys()
    saved = json.loads(Path("reports/rates.json").read_bytes())
    reports = saved["rows"]
    inputs = (TABLES/"capture.json").read_bytes()
    capture = json.loads(inputs)
    source = {p.name:sha256(p.read_bytes()).hexdigest()
              for p in Path("shared").glob("*.py") if p.name in (
                  "capture_shared.py","dyadic.py","frontier.py","measure_shared.py","measurement.py")}
    assert len(source) == 5
    assert set(reports) == {"row","tiled"} and all(len(a)==168 for a in reports.values())
    receipts = [json.loads(line) for p in sorted(TABLES.glob("quant*.out"))
                for line in p.read_bytes().splitlines()]
    assert [r["pos"] for r in receipts] == list(range(168))
    counts = {kind:Counter() for kind in reports}
    gains = {kind:defaultdict(list) for kind in reports}
    total,clock,setup = Counter(),Counter(),{}
    for i,r in enumerate(receipts):
        assert r["file"] == f"projection-{i:03d}.json.gz"
        buf = (TABLES/r["file"]).read_bytes()
        assert sha256(buf).hexdigest() == r["sha256"] and len(buf)==r["compressed_bytes"]
        raw = gzip.decompress(buf)
        assert len(raw) == r["source_bytes"]
        z = json.loads(raw)
        run,c,p = z["run"],z["costs"],z["results"]
        assert i == z["pos"] and run["capture"] == sha256(inputs).hexdigest()
        assert source.items() <= run["source"].items() and run["threads"] == 1
        assert z["layer"] == [0,12,*range(1,12),*range(13,24)][i//7]
        assert z["name"] == ("q","k","v","o","gate","up","down")[i%7]+"_proj"
        m,d,h,k = c["sizes"]
        rows = c["rows"]
        assert m == len(rows) and h == k == 32
        assert all(len(row)==2 and row[0]!=row[1] for row in rows)
        assert all(type(v) is int and v>=0 for row in rows for pair in row for v in pair)
        assert z["zero_weight"]==0 and z["w_bits"]==m*(4*d+16) and z["x_bits"]==64*(8*d+16)
        unit = F(2)**c["unit"] * c["gcd"]
        assert unit>0
        tiles = [[add(ps) for ps in zip(*rows[j:j+64])] for j in range(0,m,64)]
        t,w = p["tiled"],p["row"]
        n = (1<<len(tiles)) if m<=1024 else 0
        assert t.get("assignments",0) == n and t["control_expanded"] == max(0,2*n-1)
        assert w["control_expanded"] == 0 and t["width"] == 64 and w["width"] == 1
        assert t["start_work"] == W == run["expansion_cap"]
        assert t["start_slots"] == M == run["resident"]
        assert w["start_slots"] == M-t["output_points"]-64
        assert w["start_work"] == W-t["expanded"]-t["control_expanded"]
        assert p["expanded"] == W-w["start_work"]+w["expanded"] <= W
        assert (not w["completed"]) == (i in CAPS)
        for kind,table in [("tiled",tiles),("row",rows)]:
            audit(i,kind,table,p[kind],reports[kind][i],counts[kind],gains[kind],unit)
        total.update(eligible=int(bool(n)),assignment=n,control=t["control_expanded"],
                     visits=p["expanded"],compressed=len(buf),weight=z["w_bits"],activation=z["x_bits"])
        assert setup.setdefault(run["first"], run["setup_s"]) == run["setup_s"]
        total["peak_kib"] = max(total["peak_kib"],z["peak_kib"])
        clock.update(wall=r["wall_s"],save=r["save_verify_s"],table=z["cost_s"],solve=p["total_s"])
        clock.update(c["timing"])
        if n:
            clock.update(control=t["exhaustive_s"],merge=t["deterministic_s"],group=t["group_s"])
        for kind in reports:
            clock.update({kind+"_"+k:v for k,v in p[kind].items() if k.endswith("_s")})
    for kind in reports:
        print(kind,dict(counts[kind]))
        summarize(kind,reports[kind],saved["summary"][kind])
        for key in NAMES:
            print(kind,key,"full n, strict and percent medians",len(gains[kind][key]),
                  *((sum(x>0 for x in arr),round(float(median(arr)*100),6))
                    for arr in zip(*gains[kind][key])))
    summarize("capped",[reports["row"][i] for i in CAPS],saved["capped"])
    print("Capture", {k:round(v,8) for k,v in capture.items() if k.endswith("_s") or k=="peak_kib"})
    print("Accounting",dict(total))
    clock.update(setup=sum(setup.values()))
    print("Seconds",{k:round(v,8) for k,v in sorted(clock.items())})


if __name__ == "__main__":
    main()
