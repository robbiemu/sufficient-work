"""Independent exhaustive controls for all-budget and tie checks."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from random import Random

from private_report import ARMS, policy_check, verify_cover


def exact(table):
    rows = []
    for m in range(1 << len(table)):
        price, limit = map(sum,zip(*(t[(m>>i)&1] for i,t in enumerate(table))))
        rows.append((limit,price,m))
    pts, events = [], {}
    for b in sorted({z[0] for z in rows}):
        winning = min(z[1] for z in rows if z[0]<=b)
        count = sum(a==winning and t<=b for t,a,m in rows)
        if not pts or winning<pts[-1][1]:
            pts.append(min(z for z in rows if z[0]<=b and z[1]==winning))
        if any(t==b and a==winning for t,a,m in rows):
            events[b] = winning,count
    used = [0]
    assert verify_cover(table,pts,used) == events
    return pts,events


def exchange():
    # Both recipes have the same first loss. The second mask joins later.
    assert exact([[(1,0),(1,2)]])[1] == {0:(1,1),2:(1,2)}
    # A competing private policy joins the optimum between union events.
    arms = {"00":{4:(1,1)},"01":{2:(1,1)},"10":{5:(3,1)},"11":{7:(6,1)}}
    sample = policy_check(arms,ARMS,[[2,1,"01","0"]],4)
    assert sample["mixed_required"] and sample["policy_tie"]
    assert sample["midpoint_winners"] == {"00":1,"01":1} and not sample["midpoint_mixed"]
    # Exact witnesses at both endpoints still miss the optimum at budget one.
    table = [[(2,0),(0,1)],[(1,0),(0,2)]]
    pts, events = exact(table)
    assert events == {0:(3,1),1:(1,1),3:(0,1)}
    try:
        verify_cover(table,[pts[0],pts[-1]],[0])
    except AssertionError:
        pass
    else:
        raise RuntimeError("accepted missing breakpoint")
    print("Later mask and policy ties recovered, missing interior price rejected")


def small():
    rng = Random(8937)
    t = Counter()
    for j in range(300):
        n = j%7+1
        records = {k:exact([[tuple(rng.randrange(5) for _ in range(2))
                           for h in range(2)] for i in range(n)]) for k in ARMS}
        allowed = ARMS if j%3 else ("00","11")
        union = []
        for v in sorted((b,a,k,m) for k in allowed for b,a,m in records[k][0]):
            if not union or v[1]<union[-1][1]:
                union.append(v)
        base = records["00"][0]
        mid = F(base[0][0]+base[-1][0],2)
        arms = {k:r[1] for k,r in records.items()}
        outcome = policy_check(arms,allowed,union,mid)
        events = []
        for b in [*range(4*n+1),mid]:
            active = {}
            for k in allowed:
                if b >= min(arms[k]):
                    active[k] = arms[k][max(x for x in arms[k] if x<=b)]
            if not active:
                continue
            best = min(a for a,_ in active.values())
            chosen = {k:c for k,(a,c) in active.items() if a==best}
            if b==mid:
                assert outcome["midpoint_winners"]==chosen
            events.append(chosen)
        assert outcome["policy_tie"] == any(len(e)>1 for e in events)
        assert outcome["weight_tie"] == any(max(e.values())>1 for e in events)
        assert outcome["mixed_required"] == any(not {"00","11"}.intersection(e) for e in events)
        t.update({k:outcome[k] for k in ("policy_tie","weight_tie","mixed_required")})
    print("1200 arms, 300 unions",dict(t))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    exchange()
    small()
