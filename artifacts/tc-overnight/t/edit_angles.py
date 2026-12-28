"""Sufficient interval implementation of theory/edit-angles.md on the four rays."""
from functools import lru_cache
from fractions import Fraction as F
import json

import direction_transfer as dt
from selection import ROOT,digest,read,file,setup
from theory.query_sweep import positive

PLAN = ROOT/"plans/edit-angles.md"
PIN = "6ea13dcdff80cb0d3c33d423045b6475d5adbb47c39cfcedef409cf1ba99cb44"
INITIAL = ROOT/"reports/direction-transfer.json"
REFERENCE = "b11140167b1d4c414f22ce7ee8744804ca9790b37c9483635b66a2873e7297e6"
N = 256


def ratio_up(x,lo,hi):
    assert 0<lo<=hi
    return x/(lo if x>=0 else hi)


@lru_cache(None)
def boundary(l,sign):
    """Upper bound f_sigma at t=l/N. Also bound g_sigma by reflecting l."""
    u,v = N-l,l
    c = sign*dt.RHO
    h = u*u+v*v+2*u*v*c
    assert h>0
    return min(1,ratio_up(u+c*v,dt.sqrt_floor(h),dt.sqrt_up(h)))


def acceptable(x,y,required):
    if x+y<=0:
        return True
    return dt.sqrt_floor((1-x*x)*(1-y*y))-x*y>=required


def passes(anchor,p,q,c,d):
    a,ah,b,bh,k = anchor
    if k<dt.RHO or p+c+d>=a or q+c+d>=b:
        return False,0
    # cos(theta - acos(k)) is no smaller than the true required cosine.
    required = dt.RHO*k+F(3,5)*dt.sqrt_up(1-k*k)
    def project(cost,l,lo,hi):
        v = cost+c*boundary(l,-1)+d*boundary(l,1)
        return min(1,ratio_up(v,lo,hi))
    work = 0
    stack = [(0,N)]
    while stack:
        l,h = stack.pop()
        x = project(p,l,a,ah)
        y = project(q,N-h,b,bh)
        assert -1<=x<=1 and -1<=y<=1
        work += 1
        if acceptable(x,y,required):
            continue
        if h-l<=1 or c+d==0:
            return False,work
        m = (l+h)//2
        stack.extend(((m,h),(l,m)))
    return True,work


def bounds(data,rec):
    if data is None:
        return None
    gram = rec["gram"]
    def high(i):
        r = F(gram[i][i])+F(gram[0][0])-F(gram[i][0])-F(gram[0][i])
        return dt.sqrt_up(r*(1+dt.DELTA))
    return data[0],high(4),data[1],high(5),data[2]


def edits(base,pair,length):
    head,full = pair
    a,b = base
    h,f = a^head,b^full
    def cost(ids):
        return sum((length[i] for i in ids),F(0))
    return (cost(h-f),cost(f-h),cost({i for i in h&f if (i in a)==(i in b)}),
            cost({i for i in h&f if (i in a)!=(i in b)}))


def trial(i,name,initial):
    p = file("final",i)
    f = dt.HERE4/f"four-{i:02d}.json"
    orig,rec = read(p),read(f)
    assert name==rec["subject"]==orig["subject"]==initial["subject"]
    assert initial["source"]==digest(f) and rec["canonical"]==digest(p)
    keys = {k:dt.inspect_rows(orig,rec,dt.ALL,k) for k in dt.MODES}
    assert all(positive(rec["query_grams"][k]["four"],j,F(1)) for k in dt.MODES for j in range(4))
    data,lengths = dt.features(orig,rec)
    anchor = bounds(data,rec)
    base = tuple(frozenset(rec["choices"]["sets"]["four_"+mode]) for mode in dt.MODES)
    cache = {}
    paths = []
    work = tested = 0
    for j in range(4):
        path,n = dt.cells(keys,j)
        assert path[0][2]==base
        for t,after,pair in path:
            if pair in cache:
                continue
            already = dt.certify(data,base,pair,lengths)["either"]
            if already or anchor is None:
                cache[pair] = (already,already)
                continue
            tested += 1
            ok,count = passes(anchor,*edits(base,pair,lengths))
            work += count
            cache[pair] = (False,ok)
        paths.append(path)
    assert len(cache)==initial["distinct"]
    fail = [(t,after,j) for j,path in enumerate(paths) for t,after,pair in path if not cache[pair][1]]
    first = None
    if fail:
        t,after,j = min(fail)
        first = [j,str(t),after]
    counts = {}
    for r in dt.RADII:
        valid = {pair for path in paths for t,after,pair in path if t<r or (t==r and not after)}
        old = all(cache[pair][0] for pair in valid)
        final = all(cache[pair][1] for pair in valid)
        assert old==initial["grid"][str(r)]["either"]
        assert dt.ok_at(first,r)==final
        counts[str(r)] = [old,final]
    pair = paths[0][-1][2]
    assert cache[pair][0]==initial["endpoint"]["approved"]
    measured = initial["endpoint"]["measured"]
    return dict(pos=i,subject=name,first=first,grid=counts,additional=tested,price_checks=work,
                saved=sum(b and not a for a,b in cache.values()),
                endpoint=dict(old=cache[pair][0],final=cache[pair][1],
                              measured=measured,changed=pair!=base,
                              wrong=measured is not None and cache[pair][1] and F(measured)<dt.RHO))


def study():
    assert digest(INITIAL)==REFERENCE and digest(PLAN)==PIN
    initial = read(INITIAL)
    assert initial["plan"]==dt.PIN==digest(dt.PLAN)
    rows = [trial(i,name,initial["rows"][i]) for i,name in enumerate(setup()["final"])]
    counts = {str(r):[sum(x["grid"][str(r)][j] for x in rows) for j in (0,1)] for r in dt.RADII}
    totals = {k:sum(r[k] for r in rows) for k in ("additional","price_checks","saved")}
    ends = [r["endpoint"] for r in rows]
    verified = [e for e in ends if e["final"] and e["measured"] is not None]
    return dict(plan=PIN,initial=REFERENCE,rows=rows,grid=counts,totals=totals,
                endpoints=dict(approved=sum(e["final"] for e in ends),verified=len(verified),
                               wrong=sum(e["wrong"] for e in verified),changed=sum(e["changed"] for e in verified)))


if __name__=="__main__":
    if not __debug__:
        raise ValueError("assertions required")
    print(json.dumps(study(),indent=1,sort_keys=True))
