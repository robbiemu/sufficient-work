"""Conditional audit of a paid service. Re-select on each admissible full completion."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import comb
import json

import diagnostic as span
from diagnostic import dot, root_bound
from extremal import ROOT, PIN, EPS
from robust_pairs import safe, ar, ids, witness

REPEAT = "8c1a17994c8f79815ca1f105c12fba65ea85dfd5193cb31d0a768821e5084719"
MIXES = ((1,1,1,1),)+tuple(tuple(int(i==j) for i in range(4)) for j in range(4))
N, K = 64, 16
ALL = (1<<N)-1
GOALS = ("kendall","recall","exact","direction")


def cases():
    a,b = (ROOT/"rays.json").read_bytes(), (ROOT/"qwen-classes.json").read_bytes()
    assert sha256(a).hexdigest()==PIN and sha256(b).hexdigest()==REPEAT
    for i,(z,r) in enumerate(zip(json.loads(a),json.loads(b),strict=True)):
        assert i==z["idx"]==r["idx"]
        yield z, r["repeated"]


def mask(order):
    return sum(1<<i for i in order[:K])


def rank(values):
    assert len(values)==N
    return sorted(range(N),key=lambda i:(-values[i],i))


def inversions(head,full):
    pos = [0]*N
    for i,t in enumerate(full):
        pos[t] = i
    return sum(pos[i]>pos[j] for i,j in combinations(head,2))


def key(v,n):
    assert n>0
    return v*abs(v)/n


def true_order(p,m):
    v = [key(dot(row,p),n) for row,n in zip(m.d,m.n,strict=True)]
    return rank(v),len(set(v))


def originals(z):
    h = z["H"]["full"]
    g = [[(Q(x)+Q(h[j][i]))/2 for j,x in enumerate(row)] for i,row in enumerate(h)]
    return safe.Gram(z["d"]["full"],z["n"]["full"],g,EPS)


def labels(groups):
    rep = list(range(68))
    for row in groups:
        for i in row:
            assert rep[i]==i
            rep[i] = row[0]
    return rep


def envelope(p,m,rep):
    # Squaring with sign avoids rounding division by each true row norm.
    assert len(p)==4 and sum(p)>0 and min(p)>=0
    h = [m.g[i][i] for i in range(4)]
    w = sum(x*y*(m.g[i][j]-EPS*root_bound(h[i]*h[j],upper=True))
            for i,x in enumerate(p) for j,y in enumerate(p))
    assert w>0
    lo,hi = [],[]
    for d,n in zip(m.d,m.n,strict=True):
        r = EPS*sum(x*root_bound(n*y,upper=True) for x,y in zip(p,h,strict=True))
        a,b = dot(d,p)-r,dot(d,p)+r
        lo.append(key(a,n*(1+EPS if a>=0 else 1-EPS)))
        hi.append(key(b,n*(1-EPS if b>=0 else 1+EPS)))
    # Intersect boxes within an equal-gradient class. Equal scores use original ID.
    for row in set(rep[:N]):
        group = [i for i in range(N) if rep[i]==row]
        a,b = max(lo[i] for i in group),min(hi[i] for i in group)
        assert a<=b
        for i in group:
            lo[i],hi[i] = a,b
    return lo,hi


def predecessors(lo,hi,rep):
    def forces(i,j):
        return i<j if rep[i]==rep[j] else (lo[i],-i)>(hi[j],-j)
    return [sum(1<<i for i in range(N) if forces(i,j)) for j in range(N)]


def outer(p,head,m,rep):
    before = predecessors(*envelope(p,m,rep),rep)
    after = [sum(1<<j for j in range(N) if before[j]>>i&1) for i in range(N)]
    assert all(not (l&r) for l,r in zip(before,after))
    allowed = sum(1<<i for i in range(N) if before[i].bit_count()<K)
    required = sum(1<<i for i in range(N) if after[i].bit_count()>=N-K)
    assert required&allowed==required and required.bit_count()<=K<=allowed.bit_count()
    ambiguous = ids(allowed^required)
    take = K-required.bit_count()
    count = comb(len(ambiguous),take)
    ok = []
    if count<=2000:
        for chosen in combinations(ambiguous,take):
            win = required+sum(1<<i for i in chosen)
            if all(not (before[i]&~win) for i in ids(win)):
                ok.append(win)
        assert ok
    discord = sum(1-(before[j]>>i&1) for i,j in combinations(head,2))
    return dict(potential_inversions=discord,required=required,allowed=allowed,
                proposals=count,filtered=len(ok) if ok else None),ok


def inside(x,y,a,b):
    return (x-y)**2<=EPS*EPS*a*b


class Realization:
    """A single H permits independent choices in each of these row segments."""
    def __init__(self,m,p,rep):
        h = [m.g[j][j] for j in range(4)]
        queries = {rep[64+j]:j for j in range(4)}
        t = [queries[j] for j in rep[64:]]
        gram = [[m.g[i][j]+(EPS*h[i] if i==j else 0) for j in t] for i in t]
        for i in range(4):
            for j in range(4):
                assert inside(gram[i][j],m.g[i][j],h[i],h[j])
        solve = span.psd_solver(gram)
        assert solve
        active = {t[j] for j in range(4) if p[j]}
        self.g = gram
        self.rep = rep
        self.p = p
        self.stations = {}
        self.fallbacks = Counter()
        self.lo,self.hi = [],[]
        for i in range(N):
            if rep[i] not in self.stations:
                n,d = m.n[i],m.d[i]
                def feasible(row,length):
                    w = solve(row)
                    return span.matvec(gram,w)==tuple(row) and dot(row,w)<=length
                if rep[i] in queries:
                    j = queries[rep[i]]
                    left = right = (gram[j],gram[j][j])
                else:
                    def endpoint(s):
                        # Move inward from the score extremum only if PSD requires it.
                        row = [v+s*EPS*root_bound(n*h[j],upper=False)*(t[j] in active)
                               for j,v in enumerate(d)]
                        target = n*(1-EPS if s*dot(row,p)>=0 else 1+EPS)
                        for k in range(16):
                            y = [a+(b-a)/(1<<k) for a,b in zip(d,row,strict=True)]
                            u = n*(1+EPS)
                            w = u+(target-u)/(1<<k)
                            if feasible(y,w):
                                self.fallbacks[k] += 1
                                return y,w
                        raise ArithmeticError("no inner point")
                    left,right = endpoint(-1),endpoint(1)
                self.stations[rep[i]] = left,right
            for out,(row,norm) in zip((self.lo,self.hi),self.stations[rep[i]],strict=True):
                assert abs(norm-m.n[i])<=EPS*m.n[i]
                assert all(inside(x,y,m.n[i],h[j])
                           for j,(x,y) in enumerate(zip(row,m.d[i],strict=True)))
                out.append(key(dot(row,p),norm))
            assert self.lo[-1]<=self.hi[-1]


def components(before):
    # Incomparability components. There is a total order between them.
    after = [sum(1<<j for j in range(N) if before[j]>>i&1) for i in range(N)]
    rest = ALL
    while rest:
        todo = rest&-rest
        block = 0
        while todo:
            bit = todo&-todo
            i = bit.bit_length()-1
            todo ^= bit
            block |= bit
            todo |= rest&~(block|before[i]|after[i])
        rest ^= block
        yield ids(block)


def exact_orders(head,before,real,masks):
    """Count feasible full orders, with an attainable inversion range per mask."""
    from math import factorial
    from functools import cache

    pos = {v:i for i,v in enumerate(head)}
    blocks = sorted(components(before),key=lambda b:min(before[i].bit_count() for i in b))
    prior = 0
    units = []
    chunks = []
    tied = []
    for block in blocks:
        selected = sum(1<<i for i in block)
        assert all(before[i]&~selected==prior for i in block)
        prior |= selected
        if len(block)==1:
            group = [tuple(block)]
        else:
            group = []
            for r in sorted({real.rep[i] for i in block}):
                unit = tuple(i for i in block if real.rep[i]==r)
                assert list(unit)==[i for i in range(N) if real.rep[i]==r]
                assert all(real.lo[i]<real.hi[i] for i in unit)
                if len(unit)>1:
                    # An outside ID could split a tied class if exactly tied with it.
                    assert not any(unit[0]<i<unit[-1] and i not in unit for i in block)
                    tied.append(unit)
                group.append(unit)
            for i in block:
                for j in block:
                    if real.rep[i]!=real.rep[j] and not (before[i]>>j&1):
                        assert real.hi[i]>real.lo[j]
        chunks.append(((1<<len(group))-1)<<len(units))
        units.extend(group)
    assert prior==ALL
    needs = []
    for unit in units:
        row = 0
        for t,other in enumerate(units):
            if unit==other:
                continue
            forced = {before[i]>>j&1 for i in unit for j in other}
            assert len(forced)==1
            row |= forced.pop()<<t
        needs.append(row)
    # Order independence between blocks. Each tuple is count, best, worst.
    def concat(x,y):
        return x[0]*y[0],x[1]+y[1],x[2]+y[2]

    def cost(order):
        return sum(pos[i]>pos[j] for i,j in combinations(order,2))

    @cache
    def solve(left):
        if not left:
            return 1,(),()
        first = [i for i in ids(left) if not needs[i]&left]
        assert first
        if len(first)==left.bit_count() and all(len(units[i])==1 for i in first):
            order = tuple(sorted((units[i][0] for i in first),key=pos.get))
            return factorial(len(order)),order,order[::-1]
        rows = [concat((1,units[i],units[i]),solve(left^(1<<i))) for i in first]
        return sum(r[0] for r in rows),min((r[1] for r in rows),key=cost),max(
            (r[2] for r in rows),key=cost)

    def full(winners):
        result = 1,(),()
        for group in chunks:
            a = winners&group
            result = concat(result,concat(solve(a),solve(group^a)))
        return result

    rows = []
    total,best,worst = full(0)
    for w in masks:
        assert all(len({w>>i&1 for i in u})==1 for u in tied)
        chosen = sum(1<<t for t,u in enumerate(units) if w>>u[0]&1)
        count,a,b = full(chosen)
        assert mask(a)==mask(b)==w
        rows.append(dict(full=w,count=count,hits=(mask(head)&w).bit_count(),
                         minimum=cost(a),maximum=cost(b)))
    assert sum(x["count"] for x in rows)==total
    assert min(x["minimum"] for x in rows)==cost(best)
    assert max(x["maximum"] for x in rows)==cost(worst)
    return dict(count=total,minimum=cost(best),maximum=cost(worst),
                best=best,worst=worst,blocks=list(map(len,blocks)),
                units=len(units),states=solve.cache_info().currsize),rows


def realization(real,full):
    # Raise every winner and lower every loser, sharing all tied stations.
    win = {real.rep[i] for i in ids(full)}
    rows = [real.stations[r][int(r in win)] for r in real.rep[:N]]
    d,n = zip(*rows)
    w = safe.Gram(d,n,real.g)
    assert w.ok and mask(true_order(real.p,w)[0])==full
    return w


def duplicates(w,labels):
    by_class = {}
    for i,j in enumerate(labels):
        value = (w.d[i],w.n[i]) if i<N else (w.g[i-N],w.g[i-N][i-N])
        assert by_class.setdefault(j,value)==value


def common(w,labels,a,b,t):
    # For adverse witnesses only. Duplicate residuals are tied into one vector.
    c,d = ar.weights(ids(a),ids(b))
    coeff = Counter()
    for i,r in enumerate(labels[:N]):
        if r in labels[N:]:
            assert w.hi[i]==0
        if labels[:N].count(r)>1:
            assert c[i]==d[i]
        if c[i]==d[i]:
            coeff[r] += c[i]
    edges = [(abs(v)*w.lo[r],abs(v)*w.hi[r]) for r,v in coeff.items()]
    length = sum(x for x,y in edges)
    assert length>=abs(t) and all(x+y<=length for x,y in edges)


def companion(w,rep,a,b):
    # Preserve the whole order and every paid entry. Change only free orientations.
    c,d = ar.weights(ids(a),ids(b))
    signs = [1 if x!=y or x>0 else -1 for x,y in zip(c,d)]
    assert all(not w.hi[i] or signs[i]==signs[rep[i]] for i in range(N))
    def interval(weights):
        coef = [x*t for x,t in zip(weights,signs,strict=True)]
        return [sum(f*(lo if (f>=0)^k else hi)
                    for f,lo,hi in zip(coef,w.lo,w.hi,strict=True)) for k in (0,1)]
    l,h = interval(c)
    r,s = interval(d)
    u,v = (ar.combine(g,w.d) for g in (c,d))
    ca,cb = (ar.combine(g,w.fits) for g in (c,d))
    x,y,z = dot(u,ca),dot(v,cb),dot(u,cb)
    assert min(l,r,z+l*r)>0
    bound = (z+l*r)**2/((x+h*h)*(y+s*s))
    assert bound>Q(24,25)**2
    from math import isqrt
    scaled = bound*10**12
    return isqrt(scaled.numerator//scaled.denominator)


def angles(m,s,real,head,rows):
    a = mask(head)
    v = ids(a)
    nom = mask(true_order(real.p,m)[0])
    failures = 0
    for row in rows:
        b = row["full"]
        u = ids(b)
        if s.check(v,u)["span_residual"]:
            row["proof"] = "span"
            continue
        if m.ok:
            test = m.decide(v,u)
            if test["box"]=="guaranteed":
                row.update(proof="support",scalar=test["trial"])
                continue
        # Use exactly the same observations for membership and angle.
        if m.ok and nom==b and test["exact"]["answer"]=="adverse":
            kind,w,adverse = "original",m,test["exact"]
        else:
            kind,w = "stations",realization(real,b)
            adverse = w.decide(v,u)
        if adverse["answer"]!="adverse":
            failures += 1
            row["proof"] = "unknown"
            continue
        assert mask(true_order(real.p,w)[0])==b
        t = Q(adverse["common"])
        duplicates(w,real.rep)
        common(w,real.rep,a,b,t)
        upper = witness(m,w,(a,b),t)
        row.update(proof="adverse",source=kind,shift=str(t),display=round(upper,9),
                   companion_millionths=companion(w,real.rep,a,b))
    return failures


def solve(z,groups):
    m = originals(z)
    s = span.prepare(m.d,m.n,m.g,EPS)
    assert s.feasible
    answers = []
    rep = labels(groups)
    for p in MIXES:
        head_keys = [dot(x,p) for x in z["tables"][0]]
        head = rank(head_keys)
        obs,possible = outer(p,head,m,rep)
        assert possible
        before = predecessors(*envelope(p,m,rep),rep)
        w = Realization(m,p,rep)
        bounds,rows = exact_orders(head,before,w,possible)
        assert bounds["maximum"]<=obs["potential_inversions"]
        unknown = angles(m,s,w,head,rows)
        success = dict(kendall=bounds["maximum"]<=504,
                       recall=min(r["hits"] for r in rows)>=12,
                       exact=all(r["hits"]==16 for r in rows),
                       direction=False if any(r["proof"]=="adverse" for r in rows)
                       else None if unknown else True)
        answers.append(dict(p=p,head=head,head_distinct=len(set(head_keys)),
                            obs=obs,orders=bounds,results=rows,outcomes=success,
                            stations=sorted(w.fallbacks.items())))
    return dict(idx=z["idx"],subject=z["subject"],identities=groups,requests=answers)


def summary(rows):
    items = [a for z in rows for a in z["requests"]]
    print(len(rows),len(items),"guarantees",
          *[(g,sum(i["outcomes"][g] is True for i in items)) for g in GOALS])
    print("proposal count",sum(i["obs"]["proposals"] for i in items),
          "possible masks",sum(len(i["results"]) for i in items),
          "ambiguous",sum(len(i["results"])>1 for i in items))
    print("by full mask",dict(Counter(r["proof"] for i in items for r in i["results"])))
    examples = [r for i in items for r in i["results"] if r["proof"]=="adverse"]
    print("ambiguous directions",len(examples),"minimum companion in millionths",
          min(r["companion_millionths"] for r in examples),
          "sources",dict(Counter(r["source"] for r in examples)))
    print("bounds improved",sum(i["orders"]["maximum"]<i["obs"]["potential_inversions"]
                              for i in items))
    names = ("center","Q1","Q2","Q3","Q4")
    for i,name in enumerate(names):
        print(name,*[sum(z["requests"][i]["outcomes"][g] is True for z in rows) for g in GOALS])
    for z in rows:
        for i,q in enumerate(z["requests"]):
            r = q["results"]
            x = [u["hits"] for u in r]
            if len(r)>1 or any(u["proof"]=="unknown" for u in r) or not q["outcomes"]["kendall"]:
                print(z["idx"],names[i],q["orders"]["minimum"],q["orders"]["maximum"],
                      len(r),min(x),max(x),dict(Counter(u["proof"] for u in r)))


def main():
    import argparse
    from pathlib import Path
    ap = argparse.ArgumentParser()
    ap.add_argument("--save",type=Path)
    ap.add_argument("--compare",type=Path)
    arg = ap.parse_args()
    free,tied = [],[]
    for z,g in cases():
        out = solve(z,[])
        free.append(out)
        tied.append(solve(z,g) if g else out)
    summary(free)
    summary(tied)
    data = dict(measurements=PIN,classes=REPEAT,unrestricted=free,
                adjusted=[z for z in tied if z["identities"]])
    wire = (json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
    print(len(wire),sha256(wire).hexdigest())
    if arg.save:
        with arg.save.open("xb") as f:
            f.write(wire)
    if arg.compare:
        assert arg.compare.read_bytes()==wire


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
