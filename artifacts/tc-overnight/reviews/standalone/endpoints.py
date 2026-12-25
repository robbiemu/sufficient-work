"""Check the two-batch mixture driver against explicit small integer gradients."""
from fractions import Fraction
from itertools import combinations
from math import fsum
from pathlib import Path
import sys
from unittest.mock import patch

if not __debug__:
    raise RuntimeError("enable assertions")
root = Path(sys.argv[1]).resolve()
sys.path[:0] = [str(root/"t"),str(root/"checks")]
import torch
from night_score import Block, Embedding, Full, Head
import night_mixture as driver

torch.set_num_threads(1)
torch.set_num_interop_threads(1)
torch.manual_seed(142)


def factor(n):
    def values(*shape):
        return torch.randint(-2,3,(n,*shape)).float()
    ids = torch.randint(0,5,(n,3))
    ids[:,1] = ids[:,0]
    emb = Embedding(ids,values(3,3),Head(values(3),values(5)))
    blocks = [Block(*(values(3,w) for w in (2,5,3,2,3,3,4,2))) for _ in range(2)]
    return Full(emb,values(4),blocks)


def explicit(v, mode):
    # Build every entry before taking any means, including repeated tied input rows.
    rows = []
    e = v.emb
    for j in range(len(e.ids)):
        r = torch.outer(e.readout.residual[j].double(), e.readout.h[j].double())
        if mode == "head":
            rows.append(r.flatten())
            continue
        for i,d in zip(e.ids[j],e.dx[j],strict=True):
            r[i] += d
        parts = [r.flatten(),v.small[j].double()]
        for b in v.blocks:
            for x,dy in ((b.q,b.dq),(b.o,b.do),(b.u,b.du),(b.v,b.dv)):
                parts.append((dy[j].double().T @ x[j].double()).flatten())
        rows.append(torch.cat(parts))
    return torch.stack(rows).mean(dim=0)


def direct(factors, mode, gram):
    z = torch.stack([explicit(v,mode) for v in factors])
    assert gram == (z @ z.T).tolist()
    # Each endpoint is the mean of four integer vectors. The scaled grid is integral.
    q,a,b = z*4
    def key(i):
        c = (64-i)*a+i*b
        num = int(q@c)
        return Fraction(num*abs(num),int(c@c))
    return sorted(range(65), key=key, reverse=True)


def check(lengths):
    enc = [([33],1,1,[])] + [([i],1,l,[]) for i,l in enumerate(lengths)]
    seq = [i for _,i in sorted(zip(lengths,range(64),strict=True))]
    groups = [seq[:4],seq[-4:]]
    expected = [enc[:1]] + [[enc[i+1] for i in g] for g in groups]
    raw = {"panels":{"toy":enc[:1]*4+enc[1:]}}
    factors = []
    def evaluate(model,rows,full):
        assert full and rows == expected[len(factors)]
        factors.append(factor(len(rows)))
        return factors[-1],dict(count=len(rows))
    with (patch.object(driver,"poll",return_value=None),patch.object(driver,"evaluate",evaluate),
          patch.object(driver,"encode",lambda rows,code,labels: rows)):
        r = driver.subject(None,raw,None,dict(label_ids=[]),"toy")
    assert r["ids"] == groups and r["lengths"] == lengths
    assert [x["count"] for x in r["gradients"]] == [1,4,4]
    h,f = (direct(factors,k,r["grams"][k]) for k in ("head","full"))
    d = r["decision"]
    assert d["valid"]
    exact,gate = d["exact"],d["gate"]
    assert h == exact["head"] and f == exact["full"]
    inv = sum(f.index(i)>f.index(j) for i,j in combinations(h,2))
    assert inv == exact["inversions"] and len(set(h[:16])&set(f[:16])) == exact["overlap"]
    assert exact["exact_order"] == (f==h) and (not gate["certify_order"] or f==h)
    a,b = [sum(o[:16])-16*32 for o in (h,f)]
    def sign(x):
        return int(x>0)-int(x<0)
    assert gate["sides"] == [sign(a),sign(b)] and gate["certify_direction"] == (a*b>0)
    assert exact["centered"] == (sign(a*b) or None)
    assert exact["offsets"] == [str(Fraction(x,16*64)) for x in (a,b)]
    costs = [v for k,v in d.items() if k.endswith("_s")]
    costs.extend(r[k] for k in ("encode_and_sort_s","probe_s","full_gram_s","head_gram_and_release_s"))
    assert min(costs)>=0 and fsum(costs)<=r["wall_s"]+1e-6
    return r["grams"],f


for i in range(12):
    # Include ties at both cuts and many uncapped lengths above the model limit.
    lengths = [97]*64 if not i else torch.randint(60,76,(64,)).tolist()
    grams,order = check(lengths)
print("12 singleton and 24 four-row calls, 24 explicit Grams and 24 complete grid orders passed")
print("All 12 length splits, inversion counts, centered signs and component clock bounds passed")
for bad in ([[1,1,1],[1,1,1],[1,1,1]], [[0,0,0],[0,1,0],[0,0,1]], [[1,2,2],[2,1,0],[2,0,1]]):
    r = driver.decisions(dict(head=bad,full=grams["full"]))
    assert not r["valid"] and r["fallback"] == order
    r = driver.decisions(dict(head=grams["head"],full=bad))
    assert not r["valid"] and "fallback" not in r
print("Dependent endpoints, zero query and indefinite Gram each declined in both maps")
print("Head-only invalidity returned the full fallback order in all three cases")
