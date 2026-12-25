"""Probe every knot, every intervening midpoint, infeasibility and the tail."""
from fractions import Fraction as F

import bank_query
import fusion
import stack_point


def verify(root,row,request,policy,mean):
    reply = bank_query.query(root,row["bank"],request,policy,mean)
    budget = F(reply["second_budget"])
    unit = F(2)**root["meta"]["unit"]
    points = row["curves"][policy]
    assert F(reply["minimum_second"])==points[0][0]*unit
    if points[0][0]*unit>budget:
        assert reply["status"]=="infeasible"
        return "infeasible"
    assert reply["status"]=="optimal" and 1<=len(reply["modes"])<=1+mean
    b = a = total = 0
    for choice in reply["modes"]:
        p = F(choice["probability"])
        assert p>0
        total += p
        y,x,tags = points[choice["index"]]
        assert [item[0] for item in choice["actions"]]==row["ids"]
        assert [[arm,int(mask,16)] for i,arm,mask in choice["actions"]]==tags
        assert F(choice["second"])==y*unit and F(choice["first"])==x*unit
        b += p*y*unit
        a += p*x*unit
    assert total==1 and b==F(reply["second"])<=budget and a==F(reply["first"])
    proof = reply["certificate"]
    if mean:
        price = F(proof["price"])
        assert price>=0 and F(proof["minimum_priced_cost"])==a+price*budget
        assert all(x*unit+price*y*unit>=a+price*budget for y,x,_ in points)
    else:
        assert a==min(x*unit for y,x,_ in points if y*unit<=budget)
        next_b = min((y*unit for y,x,_ in points if x*unit<a),default=None)
        assert proof["next_second"]==(None if next_b is None else str(next_b))
    return "mix" if len(reply["modes"])>1 else "one"


def replay(root):
    unit = F(2)**root["meta"]["unit"]
    for policy in fusion.POLICIES:
        count = dict(one=0,mix=0,infeasible=0)
        for row in root["banks"]:
            xs = [y*unit for y,x,_ in row["curves"][policy]]
            cases = xs+[(b+c)/2 for b,c in zip(xs,xs[1:])]+[xs[0]-unit,xs[-1]+unit,"middle"]
            for mean in (False,True):
                for b in cases:
                    count[verify(root,row,b,policy,mean)] += 1
        print(policy,len(root["banks"]),count)


if __name__=="__main__":
    trap = [[0,8,[["00",1]]],[2,7,[["01",2]]],[4,0,[["11",3]]]]
    replay(dict(meta=dict(unit=-1),banks=[dict(bank="trap",ids=[3],activation=80,
                                              curves=dict(separate=trap,fused=trap))]))
    replay(stack_point.load(fusion.ROOT/"fused"))
