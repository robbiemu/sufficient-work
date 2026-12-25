"""Check a row request using saved certificates. Never runs an optimizer search."""
import argparse
from fractions import Fraction as F
import json

import budget
from mid_report import get, read_logs


def request(pos,bound):
    data,m,_,_,_ = get(pos,read_logs())
    base = budget.select(data,"row",bound)
    if base["status"]!="unresolved":
        base["certificate"]="feasibility or sorted-rate endpoint"
        return base
    tick = F(base["units"])
    q = F(base["max_second"])/tick
    r = m["check"]
    if r["status"]=="exact" and r["second"]<=q and (r["before_tick"] is None or q<r["before_tick"]):
        w = m["proof"]["candidate"]
        got = F(r["first"])*tick
        assert F(base["lower_first"])<=got<=F(base["feasible_first"])
        for field in ("feasible_mask_hex","lower_first","feasible_first","reason"):
            del base[field]
        base.update(status="optimal",certificate=f"midpoint-{pos:03d}.json",
                    certified_from=str(r["second"]*tick),
                    certified_before=None if r["before_tick"] is None else str(r["before_tick"]*tick),
                    first_error=str(got),second_error=str(r["second"]*tick),
                    modes=[dict(probability="1",mask_hex=w,first=str(got),second=str(r["second"]*tick))])
        return base
    base["certificate"]="mean lower bound and feasible prefix only"
    return base


if __name__=="__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index",type=int,choices=range(168),metavar="index")
    parser.add_argument("budget",help="rational squared loss or below, first, middle, last, absmax, clipped")
    args = parser.parse_args()
    print(json.dumps(request(args.index,args.budget),sort_keys=True,indent=2))
