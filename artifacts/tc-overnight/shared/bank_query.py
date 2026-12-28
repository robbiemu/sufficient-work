"""Return a witnessed exact answer for one activation bank at an arbitrary budget.

The input is the hash-checked offline calibration receipt. Use fusion_report.py to
rebuild the curves from their constituent arm tables and stack certificates.
"""
import argparse
from bisect import bisect_right
from fractions import Fraction as F
import json

import frontier as fr
import fusion
import stack_point


def query(root, name, request, policy="fused", mean=False):
    record = next((row for row in root["banks"] if row["bank"]==name), None)
    if record is None:
        raise ValueError("unknown bank "+str(name))
    scale = F(2)**root["meta"]["unit"]
    reference = record["curves"]["separate"]
    budget = scale*F(reference[0][0]+reference[-1][0],2) if request=="middle" else F(request)
    amounts = record["curves"][policy]
    assert amounts and fr.staircase(amounts)
    points = [(y,x,i) for i,(y,x,_) in enumerate(amounts)]
    base = dict(bank=name, policy=policy, mean=mean, second_budget=str(budget),
                minimum_second=str(scale*points[0][0]),
                activation_bytes=record["activation"]*(1 if policy=="fused" else len(record["ids"])))
    if mean:
        points = fr.hull(points)
    solution = fr.at(points,budget/scale,mean)
    if solution is None:
        return dict(base,status="infeasible")
    optimum, mix = solution
    modes = []
    paid = 0
    for index, mass in mix:
        y,x,tags = amounts[index]
        if policy=="fused":
            assert len({arm for arm,_ in tags})==1
        actions = [[i,arm,hex(mask)] for i,(arm,mask) in zip(record["ids"],tags,strict=True)]
        modes.append(dict(probability=str(mass),first=str(scale*x),second=str(scale*y),
                          index=index,actions=actions))
        paid += mass*y
    assert sum(F(t["probability"]) for t in modes)==1
    assert sum(F(t["probability"])*F(t["first"]) for t in modes)==scale*optimum
    assert scale*paid<=budget
    if mean:
        j = bisect_right(points,budget/scale,key=lambda s:s[0])
        b,a,_ = points[j-1]
        price = F(a-points[j][1],points[j][0]-b) if j<len(points) else F(0)
        bound = min(x+price*y for y,x,_ in amounts)
        assert bound-price*(budget/scale)==optimum
        proof = dict(price=str(price),minimum_priced_cost=str(scale*bound))
    else:
        k = mix[0][0]+1
        proof = dict(next_second=str(scale*amounts[k][0]) if k<len(amounts) else None)
    return dict(base,status="optimal",first=str(scale*optimum),second=str(scale*paid),
                certificate=proof,modes=modes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bank",help="bank name such as b00_qkv, or list")
    parser.add_argument("second",nargs="?",help="exact SSE as a rational, or middle for the separate endpoints")
    parser.add_argument("--policy",choices=fusion.POLICIES,default="fused")
    parser.add_argument("--mean",action="store_true")
    args = parser.parse_args()
    root = stack_point.load(fusion.ROOT/"fused")
    if args.bank=="list":
        print("\n".join(r["bank"] for r in root["banks"]))
        return
    if not args.second:
        parser.error("second budget required")
    try:
        out = query(root,args.bank,args.second,args.policy,args.mean)
    except (ValueError,ZeroDivisionError) as exc:
        parser.error(str(exc))
    print(json.dumps(out,sort_keys=True,indent=1))


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    main()
