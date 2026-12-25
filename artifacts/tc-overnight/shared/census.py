"""Offline census. Enumerate only actual crossed binary tile choices.

Checks all stored tile optima and both expected curves. The large deterministic
row staircases are summarized from the issued logs. See budget.py for optional
individual reconstruction on a measurement host.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd, isclose
from pathlib import Path
from statistics import median
import json

from budget import TABLES, digest, load, read_points, receipts, ticks
from frontier import at, curve_digest, evaluate, expected, grouped, reduce_choices, verify_choice

ROOT = TABLES.parent.parent
FAMILIES = ("q_proj","k_proj","v_proj","o_proj","gate_proj","up_proj","down_proj")
LAYERS = [0,12,*range(1,12),*range(13,24)]
LIMIT = 50_000_000
SLOTS = 1_000_000
CLOCKS = ("group_s","expected_s","deterministic_s","curve_checks_s","exhaustive_s",
          "compare_s","queried_s","witness_s","output_s","total_s")


def code(k):
    hits = [p for d in ("checks","t","shared") if (p:=ROOT/d/k).is_file()]
    assert len(hits)==1
    return digest(hits[0])


def check_tile(table, remaining):
    """Direct enumeration after discarding only dominated alternatives."""
    menu = []
    for x,y in table:
        if x[0]<=y[0] and x[1]<=y[1]:
            menu.append((x,))
        elif y[0]<=x[0] and y[1]<=x[1]:
            menu.append((y,))
        else:
            menu.append((x,y))
    n = 1<<sum(len(a)==2 for a in menu)
    assert n<=1024 and 2*n-1<=remaining
    minima = {}
    for selected in product(*menu):
        a,b = map(sum,zip(*selected))
        minima[b] = min(a,minima.get(b,a))
    out = []
    for b,a in sorted(minima.items()):
        if not out or a<out[-1][1]:
            out.append((b,a))
    return out,n


def verify_curves(rows,z,tiled,extra):
    table = grouped(rows,z["width"])
    base,moves = reduce_choices(table)
    mix = expected(base,moves)
    assert len(moves)==z["conflicts"] and len(table)==z["blocks"]
    assert z["reserve"]==len(moves)+65 and z["mixed_count"]==len(mix)
    assert curve_digest(mix)==z["mixed_sha256"]
    assert list(mix[0][:2])==z["first"] and list(mix[-1][:2])==z["last"]
    assert z["absmax"]==list(evaluate(table,0)[:2])
    assert z["clipped"]==list(evaluate(table,(1<<len(table))-1)[:2])
    assert z["expanded"]+z["control_expanded"]<=z["start_work"]
    counted = 0
    det = None
    if tiled:
        assert z["completed"] and z["width"]==64
        assert mix==read_points(z,"expected")
        det = read_points(z,"deterministic")
        assert z["count"]==len(det) and z["output_points"]==len(mix)+len(det)
        assert all(evaluate(table,p[2])==p for p in det)
        exact,counted = check_tile(table,extra)
        assert [(p[0],p[1]) for p in det]==exact
        if len(table)<=16:
            assert z["assignments"]==1<<len(table) and z["control_expanded"]==2*z["assignments"]-1
        else:
            assert z["control_expanded"]==0
    else:
        assert z["width"]==1 and z["control_expanded"]==0
    if z["completed"]:
        assert z["count"]>=len(mix) and len(z["deterministic_sha256"])==64
        assert z["high_states"]>=z["count"] and z["high_pair"]+z["reserve"]<=z["start_slots"]
    else:
        ref = z["refusal"]
        assert ref["expanded"]==z["expanded"]==2*sum(ref["sizes"][:-1])
        assert ref["before"]==ref["sizes"][-1]
        assert (z["expanded"]+2*ref["before"]>z["start_work"] or
                ref["worst_resident"]+z["reserve"]>z["start_slots"])
        assert "count" not in z
    a,b = mix[0][0],mix[-1][0]
    bounds = [a-1,a,F(a+b,2),b,z["absmax"][0],z["clipped"][0]]
    for j,(limit,recorded) in enumerate(zip(bounds,z["probes"],strict=True)):
        assert limit==F(recorded[0]) and len(recorded)==2+z["completed"]
        value = at(mix,limit,True)
        verify_choice(table,limit,value)
        assert recorded[1]==(str(value[0]) if value else None)
        if det is not None:
            got = at(det,limit)
            verify_choice(table,limit,got)
            assert recorded[2]==(str(got[0]) if got else None)
        if z["completed"]:
            if j==0:
                assert recorded[2] is None
            else:
                assert value[0]<=F(recorded[2])<=at(mix,limit)[0]
                if j in (1,3):
                    assert value[0]==F(recorded[2])
    return counted


def sum_times(q,keys):
    return {k:sum(z.get(k,0.) for z in q) for k in keys}


def gains(x):
    # Same second-loss budget as one of two globally uniform clipping choices.
    results = []
    for idx,base in ((4,"absmax"),(5,"clipped")):
        b,a = x[base]
        assert b==F(x["probes"][idx][0])
        results.append(1-F(x["probes"][idx][2])/a if a else None)
    return results


def describe(q):
    if not q:
        return None
    return dict(n=len(q),minimum=float(min(q)),median=float(median(q)),maximum=float(max(q)),
                mean=float(sum(q)/len(q)))


def group(rows):
    return dict(n=len(rows),eligible=sum(r["eligible"] for r in rows),
                conflicts=sum(r["conflicts"]>0 for r in rows),
                max_conflicts=max(r["conflicts"] for r in rows),
                same_at_both_floors=sum(r["conflicts"]==0 for r in rows),
                solved=sum(r["completed"] for r in rows),
                nonconvex=sum(r.get("count",0)>r["mixed_count"] for r in rows),
                worst=max((r["pos"] for r in rows),key=lambda p:next(
                    z.get("count",0) for z in rows if z["pos"]==p)),
                max_count=max(r.get("count",0) for r in rows),
                counts=describe([r["count"] for r in rows if r["completed"]]),
                max_hull=max(r["mixed_count"] for r in rows),
                probes_with_gap=sum(r["middle_strict"] for r in rows),
                strict_absmax=sum(r.get("gain_absmax",0)>0 for r in rows if r["completed"]),
                strict_clipped=sum(r.get("gain_clipped",0)>0 for r in rows if r["completed"]),
                gain_absmax=describe([r["gain_absmax"] for r in rows if r["completed"]]),
                gain_clipped=describe([r["gain_clipped"] for r in rows if r["completed"]]),
                work=sum(r["expanded"] for r in rows),
                stopped=[r["pos"] for r in rows if not r["completed"]])


def census():
    cap = json.loads((TABLES/"capture.json").read_bytes())
    assert cap["capture_sha256"]==code("capture_shared.py")
    assert cap["transformers"]==json.loads((ROOT/"t/panels/development-00.json").read_bytes())["run"]["transformers"]
    assert len(cap["banks"])==96 and len(cap["inputs"])==2 and cap["threads"]==1
    assert all(z["rows"]==32 for z in cap["inputs"])
    assert set(receipts())==set(range(168))
    by_policy = {"tiled":[],"row":[]}
    policy_times = {"tiled":[],"row":[]}
    setup, activation = {},{}
    clock,details = [],[]
    for i in range(168):
        r = load(i)
        j,name = LAYERS[i//7],FAMILIES[i%7]
        path,k,m,d = cap["layout"][name]
        assert (r["layer"],r["name"],r["bank"],r["tensor"])==(
            j,name,f"b{j:02d}_{k}",f"model.layers.{j}.{path}.{name}.weight")
        v = r["run"]
        for key in ("checkpoint","data_sha256","draw_sha256","panels_sha256","guard_sha256",
                    "revision","threads","torch","numpy","label_ids"):
            assert v[key]==cap[key]
        assert all(code(src)==h for src,h in v["source"].items())
        assert v["resident"]==SLOTS and v["expansion_cap"]==LIMIT and v["first"]<=i<v["through"]
        key = (v["first"],v["through"])
        assert setup.setdefault(key,v["setup_s"])==v["setup_s"]
        resv = json.loads((TABLES/f"reserved-{i:03d}.json").read_bytes())
        assert resv==dict(pos=i,cap=LIMIT,slots=SLOTS,sources=v["source"])
        c = r["costs"]
        rows = c["rows"]
        assert c["sizes"]==[m,d,32,32] and len(rows)==m
        assert r["w_bits"]==m*(4*d+16) and r["x_bits"]==64*(8*d+16)
        assert c["gcd"]>0 and gcd(*(y for row in rows for pair in row for y in pair)) in (0,1)
        assert c["unit"]==min([-96]+[x["unit"] for x in c["pieces"]])
        assert c["x_info"]["gram_bits"]==8*d+16
        assert activation.setdefault(r["bank"],c["x_sha256"])==c["x_sha256"]
        assert len(c["pieces"])==(m+127)//128
        for z,piece in enumerate(c["pieces"]):
            assert piece["first"]==128*z and piece["count"]==min(128,m-128*z)
            assert d*((1<<piece["arithmetic"]["digit_bits"])-1)**2<2**53
            assert all(y["gram_bits"]==4*d+16 for y in piece["choices"])
        assert r["degenerate_pairs"]==sum(a==b for a,b in rows)
        result = r["results"]
        t,w = result["tiled"],result["row"]
        assert t["start_slots"]==SLOTS and t["start_work"]==LIMIT
        assert w["start_slots"]==SLOTS-t["output_points"]-64
        assert w["start_work"]==LIMIT-t["expanded"]-t["control_expanded"]
        assert result["expanded"]==LIMIT-w["start_work"]+w["expanded"]<=LIMIT
        assert t["absmax"]==w["absmax"] and t["clipped"]==w["clipped"]
        assert w["first"][0]<=t["first"][0] and w["last"][1]<=t["last"][1]
        unit = ticks(c)
        counts = {}
        for which,z in (("tiled",t),("row",w)):
            counted = verify_curves(rows,z,which=="tiled",LIMIT-result["expanded"])
            summary = dict(pos=i,name=name,layer=j,eligible=z["blocks"]<=16,
                           middle_strict=z["completed"] and F(z["probes"][2][2])>F(z["probes"][2][1]),
                           lower_second=str(unit*z["first"][0]),lower_first=str(unit*z["last"][1]),
                           checked_assignments=counted,
                           **{a:z[a] for a in ("conflicts","completed","mixed_count","expanded","blocks")})
            if z["completed"]:
                g0,g1 = gains(z)
                assert min(g0,g1)>=0
                summary.update(count=z["count"],gain_absmax=float(g0),gain_clipped=float(g1))
            else:
                x = z["refusal"]
                summary.update(stop_work=z["expanded"]+2*x["before"]>z["start_work"],
                               stop_space=x["worst_resident"]+z["reserve"]>z["start_slots"])
            by_policy[which].append(summary)
            policy_times[which].append({key:z[key] for key in CLOCKS if key in z})
            counts[which] = summary
        receipt = receipts()[i]
        assert r["before_output_s"]+1e-6>=r["read_s"]+r["cost_s"]+result["total_s"]
        assert isclose(receipt["wall_s"],r["before_output_s"]+receipt["save_verify_s"],abs_tol=.0001)
        assert r["cost_s"]+1e-6 >= sum(c["timing"].values())
        clock.append(dict(**c["timing"],read_s=r["read_s"],cost_s=r["cost_s"],
                          solver_s=result["total_s"],save_verify_s=receipt["save_verify_s"],wall_s=receipt["wall_s"]))
        details.append(dict(pos=i,name=name,layer=j,m=m,d=d,w_bits=r["w_bits"],x_bits=r["x_bits"],
                           peak_kib=r["peak_kib"],unit=str(unit),zeros=r["zero_weight"],
                           identical=r["degenerate_pairs"],**counts))
    assert len(activation)==96
    groups = {}
    for k,rows in by_policy.items():
        groups[k] = dict(all=group(rows),families={n:group([r for r in rows if r["name"]==n]) for n in FAMILIES},
                         times=sum_times(policy_times[k],CLOCKS))
    small = [(t,p) for t,p in zip(by_policy["tiled"],policy_times["tiled"],strict=True) if t["eligible"]]
    assert len(small)==120 and all(t["completed"] for t,_ in small)
    small_times = sum_times([p for _,p in small],CLOCKS)
    return dict(summary=groups,eligible_tiled=group([t for t,_ in small]),small_times=small_times,
                larger_tiled=group([t for t in by_policy["tiled"] if not t["eligible"]]),
                capture_s=cap["total_s"],setups=list(setup.values()),times=sum_times(clock,tuple(clock[0])),
                peak_kib=max(u["peak_kib"] for u in details),
                compressed_bytes=sum(z["compressed_bytes"] for z in receipts().values()),
                tiny_assignments=sum(t["checked_assignments"] for t in by_policy["tiled"]),
                all_weight_bits=sum(z["w_bits"] for z in details),
                layerwise_input_bits=sum(z["x_bits"] for z in details),
                zero_weight_rows=sum(z["zeros"] for z in details),
                identical_pairs=sum(z["identical"] for z in details),projections=details)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    print(json.dumps(census(),sort_keys=True,indent=2,allow_nan=False))
