"""Reference reader for the exact switched and common-row audit, with a hard visit limit.

Use only verified, exact observations on the public dyadic grid and known masks.
The precomputed constant verdicts and switch thresholds are derived from entry boxes.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json

import fixed_access as fx
from order_law import headroom

cp = fx.cp
an = cp.annulus


def query(known,l,u,orientation,stats,cap=512):
    """A cap counts all cells visited, including pruned cells and the initial cell."""
    seek = orientation==1
    todo = [(an.system(known,l,u,orientation),0)]
    uncertain = False
    stats["questions"] += 1
    for i in range(cap):
        if not todo:
            break
        polynomials,depth = todo.pop()
        stats["visits"] += 1
        stats["max_depth"] = max(stats["max_depth"],depth)
        stats["max_visits"] = max(stats["max_visits"],i+1)
        if an.cert(polynomials,not seek):
            continue
        left,right = zip(*(an.halves(p) for p in polynomials))
        if an.cert(tuple((p[-1],) for p in left),seek):
            return True
        if depth>=48:
            uncertain = True
        else:
            todo.extend(((right,depth+1),(left,depth+1)))
    return None if uncertain or todo else False


def certify(known,inner,outer,stats):
    x,y,z,p,q,v = known
    i,j = inner
    l,u = outer
    assert 0<=l<=i<=j<=u and min(x-p,y-q)>0
    if u==0 or (l==u and p==q==v==0):
        # The missing vector has fixed length and zero dot with both known offsets.
        t = z+u
        stats["fixed"] += 1
        return "yes" if t>0 and 25*t*t>=16*(x+u)*(y+u) else "no"
    universal = query(known,l,u,1,stats)
    if universal is True:
        return "yes"
    possible = query(known,l,u,-1,stats)
    if possible is False:
        return "no"
    if possible and universal is False:
        if inner==outer or (query(known,i,j,1,stats) is False and query(known,i,j,-1,stats)):
            return "both"
    return "unknown"


def prepare(read):
    # One paid table per panel, read upper triangle only.
    n = [fx.input_integer(read(i,i)) for i in range(64)]
    d = [[fx.input_integer(read(i,k)) for k in range(64,68)] for i in range(64)]
    h = [[None]*4 for _ in range(4)]
    for j,k in combinations_with_replacement(range(4),2):
        h[j][k] = h[k][j] = fx.input_integer(read(64+j,64+k))
    # Some panels include a repeated query. Keep one copy after verifying
    # all 68 observed entries of each duplicated column.
    indices = []
    for j,row in enumerate(h):
        if row in h[:j]:
            first = h.index(row)
            assert all(r[first]==r[j] for r in d)
        else:
            indices.append(j)
    block = d+[h[j] for j in indices]
    return cp.Paid(n,[[r[j] for j in indices] for r in block])


def screen(paid,a,b,kind,thresholds,acquire,stats):
    """Return verdict, its common-row chain and the prospective order and horizon."""
    assert 0<=a<1<<64 and 0<=b<1<<64 and a.bit_count()==b.bit_count()==16
    if kind in ("constant_yes","constant_no"):
        return kind=="constant_yes",[],[],None
    assert kind=="variable"
    t = cp.Profile(paid,a,b)
    def probe(i,old):
        dots = tuple(acquire(i,old))
        assert len(dots)==len(old)
        return [fx.input_integer(x) for x in dots]
    for i in t.changed:
        t.probe(i,probe)
    x,y,z = t.known()[:3]
    d = F(x+y-2*z,16*fx.UNIT*paid.det)
    assert d>=0
    if any(d<cut for cut in thresholds):
        return True,[],[],None
    order = t.common
    h = headroom(dict(order=order,variance=t.V)) if order else 0
    chain = []
    for j in range(len(order)+1):
        if j:
            t.probe(order[j-1],probe)
        verdict = certify(t.known(),*cp.intervals(t.V,order[j:]),stats)
        chain.append(verdict)
        if verdict in ("yes","no"):
            return verdict=="yes",chain,order,h
    raise ArithmeticError("explicit comparison must decide after last positive length")


def regression():
    known = (1,1,0,0,0,0)
    for cap in range(4):
        count = Counter()
        res = query(known,0,0,1,count,cap)
        assert count["visits"]==min(3,cap)
        assert res is (None if cap<3 else False)
    for u,verdict in ((3,"no"),(4,"yes"),(5,"yes")):
        assert certify(known,(u,u),(u,u),Counter())==verdict
    for unseen in (F(),F(1,4)):
        # Four unit queries, read only diagonal and query columns.
        # Rows 20 and 21 have unknown residual squares 15, hidden mutual dot unseen.
        rows = [(0,0,0,1)]*64+[tuple(int(i==j) for i in range(4)) for j in range(4)]
        rows[0],rows[1] = rows[64],rows[65]
        rows[20],rows[21] = (-1,0,0,0),(0,-1,0,0)
        def read(i,j):
            assert i==j or j>=64
            return F(cp.r.dot(rows[i],rows[j])+15*(i==j and i in (20,21)))
        assert 15*15>unseen*unseen
        calls = []
        def acquire(i,old):
            assert i==len(calls) and i<2
            calls.append(i)
            return [F(0)]*i
        v,chain,_,_ = screen(prepare(read),2**17-3,2**17-2,"variable",(),acquire,Counter())
        assert calls==[0,1] and not v and chain==["no"]
    print("visit caps 0..3, fixed radii 3,4,5, scale regression passed")


def main():
    regression()
    totals,stats = Counter(),Counter()
    prior = (fx.HERE/"switch.json").read_bytes()
    later = (fx.HERE/"common.json").read_bytes()
    assert sha256(prior).hexdigest()==cp.SOURCE and sha256(later).hexdigest()==fx.BASE
    for source,ref in zip(json.loads(prior)["panels"],json.loads(later)["panels"],strict=True):
        idx = source["idx"]
        assert ref["idx"]==idx
        base = fx.panel(idx,source["sha256"])
        seen = set()
        def read(i,j):
            assert (i==j or j>=64) and i<=j and (i,j) not in seen
            seen.add((i,j))
            return base[i,j]
        paid = prepare(read)
        assert len(seen)==330
        totals["paid"] += len(seen)
        remaining = {(r["a"],r["b"]):r for r in ref["rows"]}
        for t in source["rows"]:
            a,b,kind = t["a"],t["b"],t["status"]
            precomputed = tuple(F(cut) for trial,cut in t.get("points",()))
            got,dots = [],set()
            def acquire(i,old):
                assert tuple(got)==old and i not in got
                got.append(i)
                keys = [(min(i,j),max(i,j)) for j in old]
                dots.update(keys)
                return [base[k] for k in keys]
            positive,chain,order,h = screen(paid,a,b,kind,precomputed,acquire,stats)
            assert positive==t["truth"]
            assert dots==set(combinations(sorted(got),2))
            totals["requests"] += 1
            totals["positive"] += int(positive)
            totals["bought"] += len(got)
            totals["pairs"] += len(dots)
            if not chain:
                assert (a,b) not in remaining
                assert got==(cp.r.ids(a^b) if kind=="variable" else [])
                totals["switched_only"] += len(got)
                totals["switched_only_pairs"] += len(dots)
            else:
                r = remaining.pop((a,b))
                assert chain==r["chain"] and order==r["order"] and len(got)==r["charged"]
                assert got==cp.r.ids(a^b)+order[:len(chain)-1]
                totals["tests"] += len(chain)
                totals["horizons"] += len(order)-1
                totals["covered"] += h
                totals["within"] += int(len(chain)<=h+1)
            totals["stage "+("common" if chain else kind)] += 1
        assert not remaining
    print("audit",sorted(totals.items()))
    print("queries",sorted(stats.items()))
    assert totals["requests"]==2040 and totals["bought"]==33040
    assert totals["covered"]==25150 and totals["within"]==446 and stats["max_visits"]<=512


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
