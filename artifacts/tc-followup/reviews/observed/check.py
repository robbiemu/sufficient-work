"""Probe the two corrections separately and charge the reader from its callbacks."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
from math import comb, isqrt, prod
from pathlib import Path
import json
import sys

X = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(X/"information"), str(X/"reviews/common-replay")]
import observed as obs
from receipt import panels, reference

U = 1 << 64
PAID = {(i,j) for i,j in combinations_with_replacement(range(68),2) if i==j or j>=64}


def scale():
    a,b = (1<<17)-3, (1<<17)-2
    basis = [tuple(int(i==j) for i in range(4)) for j in range(4)]
    rows = basis[:2]+[basis[3]]*62+basis
    rows[20:22] = [(-1,0,0,0), (0,-1,0,0)]
    gram = [[sum(x*y for x,y in zip(u,v)) for v in rows] for u in rows]
    gram[20][20] = gram[21][21] = 16
    # A second realization inside the original boxes can pass at the same switch norm.
    assert F(15,128**2) < F(1,1024) and 60 < 64 < 15*(2+F(45,128))**2
    box = obs.cp.r.span.prepare(rows[:64], [gram[i][i] for i in range(64)], basis)
    cuts = [m for _,m in obs.cp.sw.thresholds(box,a,b)]
    assert max(cuts)<2
    for dot in (F(), F(1,4)):
        gram[20][21] = gram[21][20] = dot
        table,s,_ = obs.cp.actual.moments.certify(gram)
        old = obs.cp.Paid([table[i][i] for i in range(64)], [r[64:] for r in table])
        out = obs.cp.policy(old,a,b,lambda i,prev: [table[i][j] for j in prev],Counter())
        top = F(4*(isqrt(15*s**5)+1)**2,s**5)
        assert s==dot.denominator and top==(64 if s==1 else F(961,16))
        assert out["probes"]==([0,1,20] if s==1 else [0,1])
        paid = obs.prepare(lambda i,j: gram[i][j] if (i,j) in PAID else None)
        calls = []
        def read(i,prev):
            assert i==len(calls)<2 and prev==tuple(calls)
            calls.append(i)
            return [gram[i][j] for j in prev]
        answer = obs.screen(paid,a,b,"variable",cuts,read,Counter())
        assert calls==[0,1] and answer[:2]==(False,["no"])
        print("hidden",dot,"old upper",top,"old rows",out["probes"],"new",calls)
    # Tight switch cutoff falls through. A strictly larger one releases.
    for cut,expected in [(F(2),False), (2+F(1,2**100),True)]:
        calls.clear()
        assert obs.screen(paid,a,b,"variable",[cut],read,Counter())[0] is expected
    tiny = F(1,2*U)
    for test in (lambda: obs.prepare(lambda i,j: tiny),
                 lambda: obs.screen(paid,a,b,"variable",cuts,lambda i,p:[tiny]*len(p),Counter())):
        try:
            test()
        except ArithmeticError:
            continue
        raise AssertionError("off-grid reading accepted")


def limits():
    k = (1,1,0,0,0,0)
    before = Counter()
    assert obs.an.query(k,0,0,1,before,cap=2) is False and before["nodes"]==3
    for cap in (0,1,2,3,4,32,100,190,191,512):
        stats = Counter()
        assert obs.query(k,0,0,1,stats,cap) is (None if cap<3 else False)
        assert stats["visits"]==min(3,cap)
        stats = Counter()
        assert obs.query(k,3,3,-1,stats,cap) is None
        assert stats["visits"]==min(191,cap) and stats["max_depth"]<=48
    assert stats["max_depth"]==48
    assert obs.an.classify(k,(3,3),(3,3))=="unknown"
    for u,expected in [(3,"no"),(4,"yes"),(5,"yes")]:
        assert obs.certify(k,(u,u),(u,u),Counter())==expected
    for z,expected in [(4,"yes"),(-4,"no")]:
        assert obs.certify((5,5,z,1,1,0),(0,0),(0,0),Counter())==expected
    print("cap 2 old visits",before["nodes"],"new 2, depth",stats["max_depth"],
          "strict cutoff, off-grid rejection and signed equality passed")


def setup(gram):
    allowed = set(PAID)
    def read(i,j):
        allowed.remove((i,j))
        return F(gram[i][j],U)
    paid = obs.prepare(read)
    assert not allowed
    q = []
    for i in range(64,68):
        if gram[i] in gram[64:i]:
            continue
        q.append(i)
        det = sum((-1)**sum(x>y for j,x in enumerate(p) for y in p[j+1:]) *
                  prod(gram[j][k] for j,k in zip(q,p)) for p in permutations(q))
        assert det>0
    assert paid.det==det
    return paid,q


def direct(g,a,b):
    c,d = [[4*((mask>>i)&1)-1 for i in range(64)] for mask in (a,b)]
    def dot(v,w):
        return sum(x*y for x,y in zip(v,w))
    p,q = [[dot(r,v) for r in g[:64]] for v in (c,d)]
    x,y,z = dot(c,p),dot(d,q),dot(c,q)
    assert min(x,y)>0
    return z>0 and 25*z*z>=16*x*y


def coverage(paid,a,b,ids):
    weights = {i:(9 if a>>i&1 else 1)*v for i,v in enumerate(paid.variance)
               if v and not ((a^b)>>i&1)}
    assert ids==sorted(weights,key=lambda i:(-weights[i],i))
    top = weights[ids[0]]
    low = [isqrt(weights[i]) for i in ids]
    high = [t+int(t*t<weights[i]) for t,i in zip(low,ids)]
    h = 0
    for j in range(1,len(ids)):
        if sum(low[j+1:])**2>=top:
            h = j
        else:
            assert sum(high[j+1:])**2<top
    return h


def audit():
    assert obs.fx.UNIT==U and len(PAID)==330
    totals,stats,gaps = Counter(),Counter(),Counter()
    archive = json.loads((X/"span/rays.json").read_bytes())
    linear = json.loads((X/"information/linear.json").read_bytes())["records"]
    for (source,common),rays,menu in zip(panels(),archive,linear,strict=True):
        assert source["idx"]==rays["idx"]==menu["idx"]
        cases = {(t["a"],t["b"]): t for t in source["rows"]}
        assert len(cases)==len(source["rows"])
        assert set(cases)=={tuple(pair) for path in rays["paths"] for _,_,pair in path}
        assert {k:t["status"] for k,t in cases.items()}=={
            (a,b):status for a,b,status,_ in menu["archive"]["rows"]}
        left = {(t["a"],t["b"]):t for t in common}
        assert len(left)==len(common)
        raw = reference(source)
        if common:
            gaps[max(d for row in raw for _,d in row).bit_length()
                 -max(raw[i][j][1] for i,j in PAID).bit_length()] += 1
        assert all(U%d==0 for row in raw for _,d in row)
        g = [[n*(U//d) for n,d in row] for row in raw]
        paid,q = setup(g)
        totals["initial"] += len(PAID)
        if len(q)<4:
            assert source["subject"]=="moral_scenarios" and q==[64,66,67]
            assert all(t["status"].startswith("constant") for t in cases.values())
            totals["duplicate panel requests"] += len(cases)
            g[63][65] += 1
            try:
                setup(g)
            except AssertionError:
                g[63][65] -= 1
            else:
                raise AssertionError("inconsistent duplicate accepted")
        for (a,b),t in cases.items():
            kind = t["status"]
            cuts = [F(m) for _,m in t.get("points",())]
            changed = [j for j in range(64) if (a^b)>>j&1] if kind=="variable" else []
            record = left.pop((a,b),None)
            chain = record["chain"] if record else []
            order = record["order"] if record else []
            want = changed + order[:max(0,len(chain)-1)]
            got = []
            def acquire(i,prev):
                assert i==want[len(got)] and i not in got and prev==tuple(got)
                got.append(i)
                totals["dots"] += len(prev)
                return [F(g[i][j],U) for j in prev]
            positive,path,ids,h = obs.screen(paid,a,b,kind,cuts,acquire,stats)
            assert path==chain and ids==order and got==want
            assert positive==t["truth"]==direct(g,a,b)
            if changed:
                sign = {i:1 if a>>i&1 else -1 for i in changed}
                d = F(sum(sign[i]*sign[j]*g[i][j] for i in changed for j in changed),U)
                assert d==F(t["switch"]) and (d>=max(cuts))==bool(record)
            if record:
                assert h==coverage(paid,a,b,order)
                assert chain[:-1]==["both"]*(len(chain)-1) and chain[-1] in ("yes","no")
                assert len(got)==record["charged"]
                totals["prefixes"] += len(path)
                totals["horizons"] += len(order)-1
                totals["covered"] += h
                totals["within"] += int(len(path)-1<=h)
            name = "common" if record else "switch" if changed else "constant"
            totals[name] += 1
            totals[name+" rows"] += len(got)
            totals[name+" pairs"] += comb(len(got),2)
            totals["positive"] += int(positive)
        assert not left
    print("extra denominator bits",sorted(gaps.items()))
    print("costs",sorted(totals.items()))
    print("search",sorted(stats.items()))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    scale()
    limits()
    audit()
