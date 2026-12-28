"""Query a shared-weight frontier with two independent batch-level menus.

Inputs are exact tables in binary ticks. Commands read only sealed receipts.
The measurement script computes new frontiers. The CLI reads witnesses
without searching again or requiring any checkpoint data.
"""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import math

import budget
from frontier import (ResourceLimit, deterministic, evaluate, grouped,
                      reduce_choices, staircase)

ARMS = ("00","01","10","11")
UNIFORM = ("00","11")
RESIDENT = 1_000_000
EXPANSIONS = 50_000_000
ROOT = Path(__file__).resolve().parent


def possible(counts):
    """Each row is one active class, ordered by batch, transposed from the note."""
    assert all(len(z)==2 and all(type(x) is int and x>=0 for x in z) and sum(z)>0 for z in counts)
    if not counts:
        return ("00",)
    if not any(a for a,b in counts):
        return ("00","01")
    if not any(b for a,b in counts):
        return ("00","10")
    x,y = counts[0]
    return ARMS if any(x*b != y*a for a,b in counts) else UNIFORM


def rational_unit(c):
    return c["gcd"]*F(2)**c["unit"]


def assemble(old, extra):
    ordinary = old["costs"]
    e = min(ordinary["unit"], extra["unit"])
    mul = {i:v["gcd"] << (v["unit"]-e) for i,v in enumerate((ordinary,extra))}
    g = math.gcd(*mul.values())
    mul = {i:y//g for i,y in mul.items()}
    tables = [grouped(ordinary["rows"],64), extra["tiles"]]
    assert len(tables[0]) == len(tables[1]) and len(tables[0]) > 0
    by_arm = {}
    for key in ARMS:
        a,b = map(int,key)
        by_arm[key] = [tuple((u[j][0]*mul[a], v[j][1]*mul[b]) for j in range(2))
                       for u,v in zip(tables[a],tables[b],strict=True)]
    points = [(s*mul[0],f*mul[0],m) for s,f,m in
              budget.read_points(old["results"]["tiled"],"deterministic")]
    return dict(unit=e,gcd=g), by_arm, points


def encode(points):
    return [[s,f,format(m,"x")] for s,f,m in points]


def decode(rows):
    return [(s,f,int(m,16)) for s,f,m in rows]


def validate(table, points):
    assert points and staircase(points)
    assert all(evaluate(table,m) == (s,f,m) for s,f,m in points)
    assert points[0][0] == sum(min(a[1],b[1]) for a,b in table)
    assert points[-1][1] == sum(min(a[0],b[0]) for a,b in table)


def union(arms, allowed):
    points = []
    for y in sorted((s,f,k,m) for k in allowed for s,f,m in arms[k]):
        if not points or y[1]<points[-1][1]:
            points.append(y)
    assert points and staircase(points)
    return points


def solve(tables, baseline, allowed, tick=lambda: None,
          resident=RESIDENT, expansions=EXPANSIONS):
    """Separate limits from the original quantizer. Charge all new arms together."""
    curves = {"00":baseline}
    stages = {}
    prior = len(baseline)
    expanded = 0
    # Keep cumulative curve counts below one eighth of resident.
    # At merge allow room for the four curves, sorted union, result,
    # serialized arms, output records and small temporary lists.
    reserve = 2048
    keep = (resident-reserve)//8
    peak = reserve+prior
    stop = None
    if prior > keep:
        stop = "saved curve size"
    for k in ARMS[1:]:
        if stop:
            break
        base, changes = reduce_choices(tables[k])
        # Also reserve one expansion for each received list's origin.
        if expanded+1 > expansions or prior >= keep:
            stop = "start "+k
            break
        expanded += 1
        try:
            active, log = deterministic(base,changes,(keep-prior),expansions-expanded,tick)
        except ResourceLimit as exc:
            expanded += exc.args[0]["expanded"]
            stages[k] = dict(stop=exc.args[0])
            peak = max(peak,reserve+prior+max(exc.args[0]["sizes"])*3)
            stop = "merge "+k
            break
        stages[k] = dict(expanded=log["expanded"], conflicts=len(changes), sizes=log["sizes"])
        curves[k] = active
        expanded += log["expanded"]
        peak = max(peak,reserve+prior+max((3*x for x in log["sizes"][:-1]),default=1))
        prior += len(active)
        assert prior <= keep
    if not stop and expanded+prior > expansions:
        stop = "union"
    if stop:
        return dict(complete=False, stop=stop, expanded=expanded, peak=peak, stages=stages)
    expanded += prior
    peak = max(peak,reserve+8*prior)
    assert expanded <= expansions and peak <= resident
    for k in ARMS:
        validate(tables[k],curves[k])
    steps = union(curves,allowed)
    return dict(complete=True, expanded=expanded, peak=peak, stages=stages,
                arms={k:encode(v) for k,v in curves.items()},
                steps=[[s,f,k,format(m,"x")] for s,f,k,m in steps])


def at(points, bound):
    """Largest second coordinate at or below a rational bound in ticks."""
    lo, hi = -1, len(points)
    while hi > lo+1:
        j = (lo+hi)//2
        if points[j][0] <= bound:
            lo = j
        else:
            hi = j
    return None if lo < 0 else points[lo]


def optima(arms, allowed, bound):
    hits = {k:at(arms[k],bound) for k in allowed}
    vals = [x[1] for x in hits.values() if x is not None]
    return [] if not vals else sorted(k for k,x in hits.items() if x is not None and x[1]==min(vals))


def read(i):
    path = ROOT/"private"/f"private-{i:03d}.json"
    rec = json.loads(path.read_bytes())
    orig = budget.load(i)
    assert rec["pos"]==i and rec["table"]==budget.receipts()[i]["sha256"]
    return orig, rec


def query(old, rec, request):
    result = rec["result"]
    valid = rec["covered"]
    if not result["complete"]:
        return dict(status="unknown",reason="resource limit")
    units,tables,base = assemble(old,rec["extra"])
    assert units == rec["units"] and encode(base)==result["arms"]["00"]
    factors = rational_unit(units)
    data = {k:decode(c) for k,c in result["arms"].items()}
    allowed = tuple(rec["allowed"])
    steps = union(data,allowed)
    assert [[s,f,k,format(m,"x")] for s,f,k,m in steps] == result["steps"]
    options = dict(middle=F(base[0][0]+base[-1][0],2), first=steps[0][0],
                   last=steps[-1][0], below=steps[0][0]-1)
    ticks = F(options[request]) if request in options else F(request)/factors
    answer = dict(pos=old["pos"], layer=old["layer"], projection=old["name"],
                  budget=str(ticks*factors), allowed=list(allowed), covered=valid,
                  weight_bits=old["w_bits"], activation_bits=old["x_bits"],
                  feasible_threshold=str(steps[0][0]*factors))
    x = at(steps,ticks)
    if x is None:
        assert all(sum(min(r[0][1],r[1][1]) for r in tables[k])>ticks for k in allowed)
        return dict(**answer,status="infeasible")
    b,a,k,m = x
    assert evaluate(tables[k],m) == (b,a,m) and b<=ticks
    modes = optima(data,allowed,ticks)
    assert k in modes and all(at(data[j],ticks)[1]==a for j in modes)
    if not valid:
        return dict(**answer,status="lower bound",lower_first=str(factors*a))
    return dict(**answer,status="optimal",first=str(factors*a),second=str(factors*b),
                activation=k,weight_mask_hex=format(m,"x"),optimal_batches=modes)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index", type=int, choices=range(168), metavar="index")
    parser.add_argument("budget", help="physical rational, first, last, middle (original), or below")
    args = parser.parse_args()
    print(json.dumps(query(*read(args.index),args.budget),sort_keys=True,indent=2))
