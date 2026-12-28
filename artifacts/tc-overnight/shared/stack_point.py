"""One exact multiclass budget certificate using the earlier complete bank tables.

No partial stack frontier is read. A replay needs only a witness and price leaves.
"""
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path

import budget
import frontier as fr
import fusion


STACK = "dc8ffa6976749970e12b2495ad783a89987b0daaef47b4eaec1125e8ac2b9fc9"
BOXES = 12001
RESERVE = 40_000_000


def load(folder):
    p = folder/"stack.json"
    assert budget.digest(p)==STACK
    return json.loads(p.read_bytes())


def tables(root,policy):
    lists = [r["curves"][policy] for r in root["banks"]]
    assert all(pts and fr.staircase(pts) for pts in lists)
    return [[(b,a) for b,a,_ in p] for p in lists]


def value(tab,choice):
    y = x = 0
    for rows,j in zip(tab,choice,strict=True):
        assert isinstance(j,int) and 0<=j<len(rows)
        b,a = rows[j]
        y += b
        x += a
    return x,y,list(choice)


def verify(tab,target,answer,tick=lambda:None):
    """Read only the claimed partition. Scan every allowed choice in each leaf."""
    assert answer["status"]=="optimal"
    witness = answer["witness"]
    best,spend,proposed = value(tab,witness)
    assert best==answer["first"] and spend==answer["second"]<=target
    # Integers strictly better than best are at most best - 1.
    upper = None
    pending = [[(0,len(r)-1) for r in tab]]
    read = prices = floors = 0
    for node in answer["proof"]:
        tick()
        box = pending.pop()
        if node[0]=="split":
            _,i,m = node
            assert 0<=i<len(tab) and box[i][0]<=m<box[i][1]
            left = list(box)
            right = list(box)
            left[i],right[i] = (box[i][0],m),(m+1,box[i][1])
            pending.extend((right,left))
            continue
        if node==["floor"]:
            y = sum(t[s][0] for t,(s,h) in zip(tab,box,strict=True))
            read += len(tab)
            assert y>target
            bound = F(y)
            floors += 1
        else:
            label,num,den = node
            assert label=="price" and num>=0 and den>0
            c = 0
            for t,(s,h) in zip(tab,box,strict=True):
                c += min(den*t[j][1]+num*t[j][0] for j in range(s,h+1))
                read += h+1-s
            assert c-num*target>den*(best-1)
            bound = F(c-den*(best-1),num) if num else None
            prices += 1
        if bound is not None:
            upper = bound if upper is None else min(upper,bound)
    assert not pending and 2*(prices+floors)-1==len(answer["proof"])
    assert upper is None or target<upper
    return dict(prices=prices,floors=floors,read=read,lower=spend,
                strict_upper=None if upper is None else str(upper))


def solve(tab,target,tick=lambda:None,max_nodes=BOXES,expense=RESERVE):
    n = sum(map(len,tab))
    reserve = (4*n+2*len(tab))*max_nodes+len(tab)
    assert reserve<=expense and max_nodes<=BOXES
    if sum(t[0][0] for t in tab)>target:
        return dict(status="infeasible")
    counter = dict(opened=0,local=0,ordered=0,finishing=0)
    best = value(tab,[0]*len(tab))
    proof = []
    pending = [[(0,len(row)-1) for row in tab]]

    @lru_cache(None)
    def edges(i,lo,hi):
        row = tab[i]
        counter["local"] += hi+1-lo
        points = fr.hull([(*row[j],j) for j in range(lo,hi+1)])
        return [(F(a-v,y-b),i,l,h,y-b,a-v)
                for (b,a,l),(y,v,h) in zip(points,points[1:])]

    depth = 1
    while pending:
        if len(proof)==max_nodes:
            return dict(status="unknown",reason="box limit",counter=counter,
                        incumbent=best,reserved=reserve)
        tick()
        depth = max(depth,len(pending))
        box = pending.pop()
        counter["opened"] += 1
        choice = [s for s,h in box]
        x,y,_ = value(tab,choice)
        if y>target:
            proof.append(["floor"])
            continue
        acts = [edge for i,(s,h) in enumerate(box) for edge in edges(i,s,h)]
        counter["ordered"] += len(acts)
        step = None
        for fee,i,l,h,db,da in sorted(acts,key=lambda z:z[0],reverse=True):
            assert choice[i]==l
            if y+db>target:
                step = fee,i,(l+h)//2
                break
            x -= da
            y += db
            choice[i] = h
        guessed = (x,y,choice)
        # Optionally use a single additional affordable local alternative.
        gain = extra = 0
        mark = None
        for j,row in enumerate(tab):
            center = choice[j]
            b,a = row[center]
            for q in range(center+1,box[j][1]+1):
                z,c = row[q]
                counter["finishing"] += 1
                if y+z-b>target:
                    break
                if (a-c,b-z)>(gain,-extra):
                    gain,extra,mark = a-c,z-b,(j,q)
        if mark:
            copy = list(choice)
            copy[mark[0]] = mark[1]
            guessed = x-gain,y+extra,copy
        best = min(best,guessed)
        rate = F(0) if step is None else step[0]
        if x-rate*(target-y)>best[0]-1:
            proof.append(["price",rate.numerator,rate.denominator])
            continue
        assert step is not None
        _,i,m = step
        proof.append(["split",i,m])
        left = list(box)
        right = list(box)
        left[i],right[i] = (box[i][0],m),(m+1,box[i][1])
        pending.extend((right,left))
    assert depth+len(proof)<65536
    assert all(v<=n*max_nodes for k,v in counter.items() if k!="opened")
    return dict(status="optimal",first=best[0],second=best[1],witness=best[2],
                proof=proof,peak_pending=depth,counter=counter,reserved=reserve)


def read_answer(folder,policy):
    root = load(folder)
    unit = F(2)**root["meta"]["unit"]
    bound = fusion.baseline(root)
    table = tables(root,policy)
    packet = json.loads((folder/f"point-{policy}.json").read_bytes())
    answer = packet["result"]
    assert packet["policy"]==policy and packet["stack"]==STACK and packet["budget"]==str(bound/unit)
    if answer["status"]!="optimal":
        return fusion.query(root,"middle",policy)
    proof = verify(table,bound/unit,answer)
    assert proof==packet["check"]
    parts = fusion.structure(root["banks"],policy)
    tag = sum(z<<part[2] for z,part in zip(answer["witness"],parts,strict=True))
    assert fusion.readback(parts,tag)[1]==answer["witness"]
    actions = []
    for rec,j in zip(root["banks"],answer["witness"],strict=True):
        tags = rec["curves"][policy][j][2]
        assert policy=="separate" or len({arm for arm,_ in tags})==1
        actions.extend([i,arm,hex(mask)] for i,(arm,mask) in zip(rec["ids"],tags,strict=True))
    return dict(status="optimal",policy=policy,second_budget=str(bound),
                first=str(answer["first"]*unit),second=str(answer["second"]*unit),
                interval_start=str(proof["lower"]*unit),interval_end_exclusive=(
                    str(F(proof["strict_upper"])*unit) if proof["strict_upper"] else None),
                actions=actions)


if __name__=="__main__":
    import argparse
    if not __debug__:
        raise ValueError("assertions required")
    ap = argparse.ArgumentParser()
    ap.add_argument("--policy",choices=fusion.POLICIES,default="fused")
    args = ap.parse_args()
    print(json.dumps(read_answer(Path(__file__).resolve().parent/"fused",args.policy),indent=1))
