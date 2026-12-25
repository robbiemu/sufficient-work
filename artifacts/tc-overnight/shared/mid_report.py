"""Verify the saved trees and report all six prespecified row queries. No search."""
from collections import Counter
from fractions import Fraction as F
import json
import sys
from pathlib import Path
from statistics import median

import budget
from frontier import at, expected
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"checks"))
from measure_tree import CODE, PINS, old_check
from price_tree import prep, limit, verify

ROOT = Path(__file__).resolve().parent
HERE = ROOT/"midpoints"


def read_logs():
    assert {k:budget.digest(ROOT/"tables"/k) for k in PINS}==PINS
    logs = {}
    for p in sorted(HERE.glob("tree*.out")):
        for line in p.read_text().splitlines():
            v = json.loads(line)
            assert v["pos"] not in logs
            logs[v["pos"]] = v
    assert set(logs)==set(range(168))
    return logs


def get(pos, logs):
    f = HERE/f"midpoint-{pos:03d}.json"
    log = logs[pos]
    assert budget.digest(f)==log["sha256"] and len(f.read_bytes())==log["bytes"]
    m = json.loads(f.read_bytes())
    d = budget.load(pos)
    assert m["table"]==budget.receipts()[pos]["sha256"] and m["pos"]==pos
    for name in CODE:
        path = ROOT/name if (ROOT/name).is_file() else ROOT.parent/"checks"/name
        assert m["sources"][name]==budget.digest(path)
    rows = d["costs"]["rows"]
    base,steps = prep(rows)
    q = base[0]+F(sum(x for x,_,_ in steps),2)
    cap = limit(d)
    assert str(q)==m["budget"] and m["cap"]==cap
    p = m["proof"]
    assert m["reserved"]==4*len(p["tree"])
    r = verify(rows,base,steps,q,p,cap)
    assert r==m["check"] and old_check(d,r)==m["comparison"]
    old = d["results"]
    assert old["expanded"]+m["reserved"]<=50_000_000
    live = old["tiled"]["output_points"]+128+old["row"]["reserve"]+m["reserved"]
    assert live<=1_000_000
    return d,m,base,steps,q


def row(pos, logs):
    d,m,base,steps,q = get(pos,logs)
    r = m["check"]
    old = d["results"]
    p = m["proof"]
    log = logs[pos]
    intervals = {k:m[k+"_s"] for k in ("read","prep","search","verify","compare")}
    intervals["save"] = log["save_s"]
    intervals["wall"] = log["wall_s"]
    assert intervals["wall"]>=sum(x for k,x in intervals.items() if k!="wall")
    mixed = expected(base,steps)
    assert len(mixed)==1+len(steps)  # no tied tradeoff slopes
    prefix = at(mixed,q)[0]
    relaxation = at(mixed,q,True)[0]
    end = r["before_tick"]
    solved = r["status"]=="exact"
    if solved:
        assert r["second"]<=q and (end is None or q<end)
        assert relaxation<=r["first"]<=prefix
    return dict(pos=pos,layer=d["layer"],projection=d["name"],status=m["comparison"],
                original=old["expanded"],cap=m["cap"],nodes=len(p["tree"]),peak_heap=p["peak"],
                charge=m["reserved"],headroom=50_000_000-old["expanded"]-m["reserved"],
                steps_checked=p["checks"],bounds_checked=r["checks"],leaves=r["leaves"],
                peak_kib=log["peak_kib"],bytes=log["bytes"],proof_sha256=log["sha256"],
                setup=m["process_setup_s"] if m["first"]==pos else 0.,timing=intervals,
                second_budget=str(q),tick=str(budget.ticks(d["costs"])),first=r["first"],
                first_bound=r["lower"],valid_from=r["second"],before=end,
                mixed_gap=solved and relaxation<r["first"],prefix_exact=solved and prefix==r["first"],
                prefix=int(prefix),continuous=str(relaxation),
                max_regret=float((r["first"]-r["lower"])/r["lower"]) if r["lower"] else None)


def summary(rows):
    return dict(n=len(rows),results=dict(Counter(r["status"] for r in rows)),
        unsupported=sum(r["status"] in ("match","new") and not r["prefix_exact"] for r in rows),
        mixed_gap=sum(r["mixed_gap"] for r in rows),
        prefix_exact=sum(r["prefix_exact"] for r in rows),
        nodes=sum(r["nodes"] for r in rows),charge=sum(r["charge"] for r in rows),
        min_headroom=min(r["headroom"] for r in rows),peak_kib=max(r["peak_kib"] for r in rows),
        median_nodes=median(r["nodes"] for r in rows),max_nodes=max(r["nodes"] for r in rows),
        max_heap=max(r["peak_heap"] for r in rows),bytes=sum(r["bytes"] for r in rows),
        steps_checked=sum(r["steps_checked"] for r in rows),
        bounds_checked=sum(r["bounds_checked"] for r in rows),
        setup_s=sum(r["setup"] for r in rows),
        stage_s={k:sum(r["timing"][k] for r in rows) for k in rows[0]["timing"]})


if __name__=="__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    logs = read_logs()
    rows = [row(i,logs) for i in range(168)]
    capped = [r for r in rows if r["status"] in ("new","stopped")]
    assert len(capped)==7
    print(json.dumps(dict(all=summary(rows),capped=summary(capped),rows=rows),
                     sort_keys=True,indent=2,allow_nan=False))
