"""Exact error for the original short block support after accounting for forced rows.

Example: python3.11 -B shared/fixed_query.py 83 middle
For full row staircases only previously completed searches may be reconstructed
with --rebuild-row. This is for a measurement host.
"""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import budget
import frontier as fr


ROOT = Path(__file__).resolve().parent
RECEIPT = ROOT/"shears"/"fixed-loss.json"


def shifts(rows,factors):
    da = db = flip = 0
    trade = []
    for r in factors:
        j,b = r["row"],r["bit"]
        a,s = rows[j][b]
        y,t = rows[j][1-b]
        if a>y and s>t:
            da += a-y
            db += s-t
            flip |= 1<<j
        elif a<y and s<t:
            continue
        else:
            assert (a-y)*(s-t)<0
            trade.append((y-a,t-s,j))
    return da,db,flip,trade


def answer(old,entry,bound,mean=False,rebuild=False):
    assert entry["proof"]["certified"] and entry["pos"]==old["pos"]
    i = old["pos"]
    rows = old["costs"]["rows"]
    unit = budget.ticks(old["costs"])
    packet = old["results"]["row"]
    assert packet["completed"]
    da,db,flip,trade = shifts(rows,entry["factors"])
    first,last = packet["first"][0],packet["last"][0]
    preset = dict(first=first,last=last,below=first-1,middle=F(first+last,2))
    target = F(preset[bound]) if bound in preset else F(bound)/unit
    lo = first+db
    if trade:
        obj = entry["curve"]
        assert i==83 and obj["completed"]
        points = budget.read_points(obj,"expected" if mean else "deterministic")
        lo = points[0][0]
        ans = fr.at(points,target,mean)
    else:
        reply = budget.select(old,"row-mean" if mean else "row",str((target-db)*unit),rebuild)
        if reply["status"]=="unresolved":
            return dict(status="unresolved",pos=i,reason=reply["reason"],
                        lower_first=str(F(reply["lower_first"])+da*unit),
                        feasible_first=str(F(reply["feasible_first"])+da*unit),
                        feasible_mask_hex=hex(int(reply["feasible_mask_hex"],16)^flip))
        ans = None if reply["status"]=="infeasible" else (
            F(reply["first_error"])/unit+da,
            [(int(mode["mask_hex"],16)^flip,F(mode["probability"])) for mode in reply["modes"]])
    info = dict(pos=i,max_second=str(target*unit),mean=mean,min_second=str(lo*unit))
    if ans is None:
        assert target < lo
        return dict(info,status="infeasible")
    fr.verify_choice(rows,target,ans)
    assert mean or len(ans[1])==1
    modes = []
    for mask,p in ans[1]:
        assert all((mask>>h["row"])&1==h["bit"] for h in entry["factors"])
        b,a,_ = fr.evaluate(rows,mask)
        modes.append(dict(probability=str(p),mask_hex=hex(mask),first=str(a*unit),second=str(b*unit)))
    return dict(info,status="optimal",first=str(ans[0]*unit),
                second=str(sum(F(t["probability"])*F(t["second"]) for t in modes)),modes=modes)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pos",type=int)
    p.add_argument("budget",help="rational SSE or first, last, below, middle from the free row frontier")
    p.add_argument("--mean",action="store_true")
    p.add_argument("--rebuild-row",action="store_true")
    a = p.parse_args()
    obj = json.loads(RECEIPT.read_bytes())
    items = [r for r in obj["results"] if r["pos"]==a.pos and r["proof"]["certified"]]
    if len(items)!=1:
        p.error("supply one of the 18 blocked projections with a certificate")
    print(json.dumps(answer(budget.load(a.pos),items[0],a.budget,a.mean,a.rebuild_row),indent=2))


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    main()
