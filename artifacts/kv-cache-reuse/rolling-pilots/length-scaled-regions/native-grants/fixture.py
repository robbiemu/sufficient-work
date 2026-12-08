#!/usr/bin/env python3
"""An exact two-head example with a rejected proposal and a later one-head hit."""
from fractions import Fraction as F
import json

rows = {
    1: ((F(1,32),F(1,16)),F(1,5)),
    2: ((F(1,8),F(1,32)),F(3,10)),
    3: ((F(1,32),F(1,4)),F(4,5)),
    4: ((F(1,16),F(1,8)),F(1,10)),
}
# Region complement only. A known row zero of arbitrary weight is outside this mark experiment.
stages = [(F(1,2),F(1)),(F(1,4),F(1,2))]
b = tuple(max(v[0][h] for v in rows.values()) for h in range(2))
assert b == (F(1,8),F(1,4))
cutoff = F(0)
read = set()
receipt = []
for levels in stages:
    proposed = min(F(1),max(c/t for c,t in zip(b,levels,strict=True)))
    chance = (proposed-cutoff)/(1-cutoff)
    fresh = [i for i,(_,u) in rows.items() if cutoff < u <= proposed]
    assert all(i not in read for i in fresh)
    read.update(fresh)
    reached = [[i for i in sorted(read) if rows[i][1] <= rows[i][0][h]/levels[h]] for h in range(2)]
    dense = [[i for i,(w,u) in rows.items() if u <= w[h]/levels[h]] for h in range(2)]
    assert reached == dense
    receipt.append(dict(proposal_cutoff=str(proposed),conditional_probability=str(chance),
                        new_raw_K_rows=fresh,per_head_hits=reached))
    cutoff = proposed
assert receipt == [
    {'proposal_cutoff':'1/4','conditional_probability':'1/4','new_raw_K_rows':[1,4],'per_head_hits':[[4],[4]]},
    {'proposal_cutoff':'1/2','conditional_probability':'1/3','new_raw_K_rows':[2],'per_head_hits':[[2,4],[4]]},
]
print(json.dumps(receipt,indent=2))
