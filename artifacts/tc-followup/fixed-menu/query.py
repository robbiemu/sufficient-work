"""Produce a hard configuration or a distribution over at most two."""
from bisect import bisect_right
from fractions import Fraction as F
import argparse
import json
import sys

import check
sys.path.insert(0,str(check.DATA))
import run as driver


def serve(ps,ids,hard,budget):
    b = budget*check.UNIT
    k = bisect_right(ids,b,key=lambda i:ps[i][0])-1
    if k<0:
        return []
    x = ps[ids[k]][0]
    if hard or k==len(ids)-1 or b==x:
        return [(k,F(1))]
    p = (b-x)/(ps[ids[k+1]][0]-x)
    assert 0<p<1
    return [(k,1-p),(k+1,p)]


def query(name,allow,kind,budget):
    ps,ids = check.run(name,allow,kind)
    law = serve(ps,ids,kind=="hard",budget)
    answer = dict(stack=name,rule=kind,budget=str(budget),allowance=str(allow),
                  entries=len(ids),address_bits=(len(ids)-1).bit_length(),
                  minimum_second=str(F(ps[0][0],check.UNIT)))
    if not law:
        return dict(answer,status="infeasible")
    banks = json.loads(driver.checked("fused/stack.json"))["banks"]
    menu = driver.fusion.structure(banks,name)
    aa,bb = 0,0
    options = []
    for j,p in law:
        i = ids[j]
        x,y,t = ps[i]
        point,labels = driver.fusion.readback(menu,t)
        assert point==ps[i]
        actions = [[r,a,hex(w)] for bank,k in zip(banks,labels,strict=True)
                   for r,(a,w) in zip(bank["ids"],bank["curves"][name][k][2],strict=True)]
        assert [r for r,_,_ in actions]==list(range(168))
        options.append(dict(index=j,row=i,mass=str(p),actions=actions))
        aa += p*y/check.UNIT
        bb += p*x/check.UNIT
    assert bb<=budget and sum(p for _,p in law)==1
    return dict(answer,status="feasible",second=str(bb),first=str(aa),options=options)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stack",choices=check.SIZE)
    ap.add_argument("allowance",type=F)
    ap.add_argument("rule",choices=("hard","mean","vertices"))
    ap.add_argument("budget",type=F)
    a = ap.parse_args()
    if a.allowance<0:
        ap.error("give a nonnegative first-loss allowance")
    print(json.dumps(query(a.stack,a.allowance,a.rule,a.budget),indent=2))


if __name__=="__main__":
    assert __debug__
    main()
