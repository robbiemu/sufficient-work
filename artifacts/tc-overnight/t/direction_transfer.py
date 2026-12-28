"""Safe propagation of an already measured centered cosine using only row lengths.

All interval tests below have a conditional input contract. They are not
enclosures of the floating-point model kernel.
"""
from fractions import Fraction as F
from itertools import combinations
import json
from math import isqrt

from four_profile import ALL, HERE4, MODES, inspect_rows
from selection import ROOT, digest, file, read, setup
from selection_cell import RADII
from theory.query_sweep import lines, positive, ranking

PLAN = ROOT/"plans/direction-transfer.md"
PIN = "5289210134f3f2a11ce9b05475967a41f6dacaa3a0e9da795ca390cbfa20c102"
DELTA = F(1,1024)
RHO = F(4,5)
BITS = 40
SCALE = 1<<BITS
METHODS = ("same","separate","shared","either")


def sqrt_floor(x):
    assert x>=0
    return F(isqrt(x.numerator*SCALE**2//x.denominator),SCALE)


def sqrt_up(x):
    s = sqrt_floor(x)
    return s if s*s==x else s+F(1,SCALE)


def centers(x,y,z,delta=DELTA):
    """Enclose squared lengths and dot, then test nonemptiness of the model."""
    assert 0<=delta<1
    if x<=0 or y<=0:
        return None
    xl,xh = (1-delta)*x,(1+delta)*x
    yl,yh = (1-delta)*y,(1+delta)*y
    zl,zh = z-delta*(x+y)/2,z+delta*(x+y)/2
    if max(zl,-zh,0)**2>xh*yh:
        return None
    a,b = sqrt_floor(xl),sqrt_floor(yl)
    if not a or not b:
        return None
    c = max(0,zl)/sqrt_up(xh*yh)
    # c=0 is a rejection marker when the lower dot is nonpositive.
    trials = []
    for t in sorted({F(1),sqrt_floor(x/y)}):
        if t>0:
            lo = xl+t*t*yl+2*t*zl
            hi = xh+t*t*yh-2*t*zl
            assert hi>=0
            margin = sqrt_floor(max(0,lo))-3*sqrt_up(hi)
            if margin>0:
                trials.append((t,margin))
    return (a,b,c,trials)


def separate(data,r,s):
    """Independent aggregate edit balls. Use outward dyadic angle bounds."""
    a,b,c,_ = data
    if c<RHO or r>=a or s>=b:
        return False
    v,w = r/a,s/b
    one,two = 1-v*v,1-w*w
    lower = sqrt_floor(one*two)-v*w
    if lower<=0:
        return False
    upper = v*sqrt_up(two)+w*sqrt_up(one)
    return c*lower-sqrt_up(1-c*c)*upper>=RHO


def shared(data,r,s,both,opposite):
    """Sums of distances for paired changes. All masses include the divisor k."""
    for t,slack in data[3]:
        used = 4*(r+t*s)+(1+t+3*abs(1-t))*both+(3*(1+t)+abs(1-t))*opposite
        if used<=slack:
            # The positive slack requires a nonzero lower bound on the sum,
            # except if all the slack would be consumed by its corrections.
            if used<slack or r+t*s+abs(1-t)*both+(1+t)*opposite>0:
                return True
    return False


def certify(data,base,pair,length):
    if data is None:
        return {key:False for key in METHODS}
    head,full = pair
    a,b = base
    c = a^head
    d = b^full
    # t is the relative scale of the full selection. The sign of each
    # correction is fixed by entering vs leaving its center set.
    same = {i for i in c&d if (i in head)==(i in full)}
    def cost(ids):
        return sum((length[i] for i in ids),F(0))
    one,two = separate(data,cost(c),cost(d)),shared(data,cost(c-d),cost(d-c),cost(same),cost((c&d)-same))
    return dict(same=base==pair and data[2]>=RHO,separate=one,shared=two,either=one or two)


def cells(keys,j):
    """Exact first point and open interval of every new selection pair."""
    tables = [lines(keys[mode],j) for mode in MODES]
    events = {F(0),F(1)}
    for tab in tables:
        for a,b in combinations(tab.values(),2):
            v,w = a[0]-b[0],b[1]-a[1]
            if w and 0<=v*w<=w*w:
                events.add(F(v,w))
    seq = sorted(events)
    out = []
    for n,t in enumerate(seq):
        for after in (False,True):
            if after and t==1:
                continue
            query = (t+seq[n+1])/2 if after else t
            pair = tuple(frozenset(ranking(tab,query)[:16]) for tab in tables)
            if not out or pair!=out[-1][2]:
                out.append((t,after,pair))
    checked = len(seq)*2-1
    return out,checked


def features(orig,rec):
    # 4 and 5 are the center head and full sets. Index 0 is the pool mean.
    gram = rec["gram"]
    assert rec["order"][4:6]==["four_head","four_full"] and rec["order"][0]=="pool"
    def dot(i,j):
        return F(gram[i][j])+F(gram[0][0])-F(gram[i][0])-F(gram[0][j])
    x,y,z = dot(4,4),dot(5,5),(dot(4,5)+dot(5,4))/2
    lengths = [sqrt_up((1+DELTA)*F(v[0]))/16 for v in orig["full"]["rows"]]
    return centers(x,y,z),lengths


def ok_at(first,r):
    return first is None or r<F(first[1]) or r==F(first[1]) and first[2]


def trial(i,name):
    p = file("final",i)
    f = HERE4/f"four-{i:02d}.json"
    orig,rec = read(p),read(f)
    assert rec["subject"]==orig["subject"]==name and rec["canonical"]==digest(p)
    keys = {mode:inspect_rows(orig,rec,ALL,mode) for mode in MODES}
    assert all(positive(rec["query_grams"][k]["four"],j,F(1)) for k in MODES for j in range(4))
    params,lengths = features(orig,rec)
    base = tuple(frozenset(rec["choices"]["sets"]["four_"+mode]) for mode in MODES)
    cache = {}
    paths = []
    checked = 0
    for j in range(4):
        path,n = cells(keys,j)
        checked += n
        assert path[0][2]==base
        for t,after,pair in path:
            if pair not in cache:
                cache[pair] = certify(params,base,pair,lengths)
        paths.append(path)
    first = {}
    for key in METHODS:
        failures = [(t,after,j) for j,path in enumerate(paths) for t,after,pair in path
                    if not cache[pair][key]]
        if not failures:
            first[key] = None
        else:
            t,after,j = min(failures)
            first[key] = [j,str(t),after]
    rows = {}
    for r in RADII:
        part = {pair for path in paths for t,after,pair in path if t<r or t==r and not after}
        verdict = {key:all(cache[pair][key] for pair in part) for key in METHODS}
        assert all(v==ok_at(first[k],r) for k,v in verdict.items())
        rows[str(r)] = dict(verdict,n=len(part))
    # Only after constructing every path certificate use the measured one-query outcome.
    endpoint = paths[0][-1][2]
    truth = tuple(frozenset(rec["choices"]["sets"]["one_"+mode]) for mode in MODES)
    comparable = endpoint==truth
    measured = rec["metrics"]["one_head"]["centered"] if comparable else None
    validation = dict(comparable=comparable,changed=base!=endpoint,approved=cache[endpoint]["either"],
                      measured=measured,wrong=(measured is not None and cache[endpoint]["either"]
                                               and F(measured)<RHO))
    return dict(pos=i,subject=name,source=digest(f),valid=params is not None,
                ranked=checked,intervals=sum(map(len,paths)),distinct=len(cache),
                moving_approved=sum(q!=base and v["either"] for q,v in cache.items()),
                first=first,grid=rows,endpoint=validation)


def study():
    assert digest(PLAN)==PIN
    names = setup()["final"]
    rows = [trial(i,name) for i,name in enumerate(names)]
    grid = {}
    for r in map(str,RADII):
        v = [row["grid"][r] for row in rows]
        grid[r] = {k:sum(q[k] for q in v) for k in METHODS}
        grid[r]["gain"] = [i for i,q in enumerate(v) if not q["same"] and q["either"]]
    ends = [row["endpoint"] for row in rows]
    checks = {k:sum(q[k] for q in ends) for k in ("comparable","approved","changed","wrong")}
    checks["verified"] = sum(q["measured"] is not None and q["approved"] for q in ends)
    checks["changed_verified"] = sum(q["changed"] and q["measured"] is not None and q["approved"] for q in ends)
    totals = {k:sum(r[k] for r in rows) for k in ("valid","ranked","intervals","distinct","moving_approved")}
    return dict(plan=PIN,totals=totals,grid=grid,endpoints=checks,rows=rows)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    print(json.dumps(study(),indent=1,sort_keys=True))
