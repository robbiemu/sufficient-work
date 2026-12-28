"""Offline aggregate-only replay. Unit prices refer to full-vector reductions."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json

import observed as ob
from observed import fx,cp

PRICES = (F(1,64),F(1,4),F(1),F(4))
BATCH = (1,2,4,8,16,32,64)


def batch(m,b):
    return tuple(range(b,m,b))+(m,) if m else ()


@lru_cache(None)
def optimum(m,price):
    """Choose longest early intervals at minimal worst-case additive regret."""
    assert price>0 and m>0
    num,den = price.numerator,price.denominator
    def stages(budget):
        span = 0
        for j in range(m):
            step = 1+(budget-2*j*num)//den
            if step<1:
                break
            span = min(m,span+step)
            yield span
            if span==m:
                break
    lo,hi = -1,(m-1)*den
    while hi>lo+1:
        mid = (lo+hi)//2
        if m in stages(mid):
            hi = mid
        else:
            lo = mid
    return F(hi,den),tuple(stages(hi))


def worst(policy,price):
    return max(b-a-1+2*j*price for j,(a,b) in enumerate(zip((0,)+policy[:-1],policy,strict=True)))


def controls():
    count = 0
    for m in range(1,11):
        policies = [t+(m,) for n in range(m) for t in combinations(range(1,m),n)]
        for p in PRICES:
            regret,s = optimum(m,p)
            assert min(worst(t,p) for t in policies)==worst(s,p)==regret
            count += len(policies)
    print("small schedules",count)
    for p in PRICES:
        regret,path = optimum(52,p)
        print("m 52 price",p,"regret",regret,"checks",path)


def evaluate(paid,a,b,cuts,reduction,stats):
    # Simulate purchasing the prefixes for all tested schedules at once.
    # The running vectors are represented by their coefficients here.
    t = cp.Profile(paid,a,b)
    w = {i:t.c[i]-t.f[i] for i in t.changed}
    v = {i:t.c[i]+t.f[i] for i in t.changed}

    def proj(first,second):
        return sum(c*d*paid.p[i][j] for i,c in first.items() for j,d in second.items())

    D = reduction(w,w)
    if any(F(D,16*fx.UNIT)<c for c in cuts):
        return len(w),[],[]
    hd = paid.det*D-proj(w,w)
    assert hd>=0
    # Keep the two scalar projection updates incremental as well.
    vp = proj(v,v)
    wp = proj(v,w)
    chain = []
    for j in range(1+len(t.common)):
        if j:
            i = t.common[j-1]
            coefficient = 2*t.c[i]
            assert coefficient==2*t.f[i] and i not in v
            u = {i:coefficient}
            wp += proj(u,w)
            vp += 2*proj(u,v)+proj(u,u)
            v.update(u)
        hr = paid.det*reduction(v,v)-vp
        ht = paid.det*reduction(v,w)-wp
        assert hr>=0 and hr*hd>=ht*ht
        result = [hr+hd+2*ht,hr+hd-2*ht,hr-hd]
        assert all(x%4==0 for x in result)
        t.triple = tuple(x//4 for x in result)
        chain.append(ob.certify(t.known(),*cp.intervals(t.V,t.common[j:]),stats))
    return len(w),t.common,chain


def main():
    controls()
    raw = (fx.HERE/"switch.json").read_bytes()
    ref = (fx.HERE/"common.json").read_bytes()
    assert sha256(raw).hexdigest()==cp.SOURCE and sha256(ref).hexdigest()==fx.BASE
    answers = Counter()
    totals = Counter()
    stats = Counter()
    cases = []
    for s,r in zip(json.loads(raw)["panels"],json.loads(ref)["panels"],strict=True):
        idx = s["idx"]
        assert idx==r["idx"]
        observed = fx.panel(idx,s["sha256"])
        def read(i,j):
            assert i==j or j>=64
            return observed[i,j]
        paid = ob.prepare(read)
        # Test fixture. All ordered prefix reductions are calculated offline.
        table = [[fx.input_integer(observed[min(i,j),max(i,j)]) for i in range(64)]
                 for j in range(64)]
        lookup = {(u["a"],u["b"]):u for u in r["rows"]}
        for row in s["rows"]:
            totals["requests"] += 1
            if row["status"]!="variable":
                continue
            a,b = row["a"],row["b"]
            cuts = [F(c) for trial,c in row["points"]]
            calls = []
            def reduction(left,right):
                calls.append(frozenset(left.keys()|right.keys()))
                return sum(c*sum(table[i][j]*v for j,v in right.items()) for i,c in left.items())
            changed,order,chain = evaluate(paid,a,b,cuts,reduction,stats)
            switched = frozenset(cp.r.ids(a^b))
            assert calls[0]==switched and changed==len(switched)
            totals["switches"] += changed
            totals["variable"] += 1
            if not chain:
                assert (a,b) not in lookup and row["truth"] and len(calls)==1
                totals["early"] += changed
                continue
            item = lookup.pop((a,b))
            for j in range(len(chain)):
                ids = switched|frozenset(order[:j])
                assert calls[2*j+1]==calls[2*j+2]==ids
            h = len(item["chain"])-1
            label = "yes" if row["truth"] else "no"
            assert order==item["order"] and chain[:h+1]==item["chain"]
            assert chain==["both"]*h+[label]*(1+len(order)-h)
            answers.update(chain)
            cases.append((len(order),h,changed))
        assert not lookup
    print("audit",sorted(totals.items()),"all prefixes",sorted(answers.items()))
    print("query stats",sorted(stats.items()))
    # Costs each include the same constant and switch prechecks where applicable.
    requests,variable = totals["requests"],totals["variable"]
    print("direct",64*requests,3*requests)
    print("direct after constants",64*variable,3*variable)
    print("direct after threshold",totals["early"]+64*len(cases),variable+2*len(cases))
    print("direct after prefix zero",totals["early"]+sum(64 if h else s for m,h,s in cases),
          variable+2*len(cases)+2*sum(h>0 for m,h,s in cases))
    assert len(cases)==648
    def cost(plan):
        rows = totals["switches"]
        contractions = variable+2*len(cases)
        for m,h,s in cases:
            if h:
                for j,stop in enumerate(plan(m),1):
                    if h<=stop:
                        rows += stop
                        contractions += 2*j
                        break
                else:
                    raise AssertionError("unterminated plan")
        return rows,contractions
    for b in BATCH:
        print("batch",b,*cost(lambda m:batch(m,b)))
    for p in PRICES:
        rows,dots = cost(lambda m:optimum(m,p)[1])
        print("robust",p,rows,dots,"aggregate",rows+p*dots)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
