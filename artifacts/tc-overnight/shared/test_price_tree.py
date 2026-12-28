"""Exhaust small price-tree calls without any measurement tables."""
from fractions import Fraction as F
from itertools import product
from random import Random
from copy import deepcopy

import price_tree as pt


def all_losses(rows):
    return [(sum(row[j][1] for row,j in zip(rows,bits)),
             sum(row[j][0] for row,j in zip(rows,bits))) for bits in product((0,1),repeat=len(rows))]


def exercise(rows,cap):
    global checked, gaps,largest
    pairs = all_losses(rows)
    lo,hi = min(c for c,v in pairs),max(c for c,v in pairs)
    for b in [F(2*i+1,2) for i in range(lo-1,hi+2)]:
        result = pt.solve(rows,b,cap)
        proof = result["proof"]
        r = result["check"]
        checked += 1
        largest = max(largest,len(proof["tree"]))
        opts = [(c,v) for c,v in pairs if c<=b]
        if not opts:
            assert r==dict(status="infeasible",from_tick=lo)
            continue
        obj = min(v for c,v in opts)
        assert (r["second"],r["first"]) in opts
        assert r["lower"]<=obj<=r["first"]
        if r["status"]=="open":
            assert len(proof["tree"])+2>cap
            gaps += 1
            continue
        assert r["status"]=="exact" and obj==r["first"]==r["lower"]
        for c,v in pairs:
            if v<obj:
                assert r["before_tick"] is not None and c>=r["before_tick"]>b


if __name__=="__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    rng = Random(316)
    checked = gaps = largest = 0
    for n in range(1,8):
        for i in range(6):
            table = [[[rng.randint(0,9) for _ in range(2)] for __ in range(2)] for _ in range(n)]
            for cap in [1,4,pt.MAX_TREE]:
                exercise(table,cap)
    # The two-row unsupported point and its exact endpoints, plus an equal-rate tie.
    rows = [[(1,5329),(262144,0)],[(4,85264),(1048576,0)]]
    for b,a in [(0,1310720),(5329,1048577),(85264,262148),(90593,5)]:
        out = pt.solve(rows,F(b))["check"]
        assert out["status"]=="exact" and out["first"]==a
    exercise([[(6,0),(0,6)],[(2,0),(0,2)],[(7,1),(7,1)]],pt.MAX_TREE)
    cert = pt.solve(rows,F(85264))["proof"]
    print("unsupported",cert)
    assert len(cert["tree"])>1
    rejected = 0
    for f in range(5):
        bad = deepcopy(cert)
        if f==0: bad["tree"][0]=(1,0)
        if f==1: bad["tree"].append(0)
        if f==2: bad["candidate"]="ffff"
        if f==3: bad["tree"][0]=(-5,1)
        if f==4: bad["tree"]=[-1]
        try:
            pt.verify(rows,*pt.prep(rows),F(85264),bad,pt.MAX_TREE)
        except (AssertionError,ValueError):
            rejected += 1
    assert rejected==5
    print("budget/cap checks",checked,"open",gaps,"largest tree",largest,
          "bad certificates rejected",rejected)
