"""Test every first refusal with a constructive adverse completion.

No optimization, floating-point decision or fresh model data in the witnesses.
Use the binary64 observations as exact dyadics, then change within the stated box.
"""
import json
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt, sqrt
from pathlib import Path
from collections import Counter
from itertools import product

ROOT = Path(__file__).resolve().parent
PIN = "b989f8f565820657b635c3923eba33661e13580693722657f842673c4f4c3b10"
EPS = F(1,1024)
RADII = (F(0),F(1,16),F(1,4),F(1))


def inverse(a):
    n = len(a)
    rows = [x+[F(i==j) for j in range(n)] for i,x in enumerate(a)]
    for k in range(n):
        scale = rows[k][k]
        assert scale>0  # Sylvester via the Schur pivots.
        y = rows[k] = [x/scale for x in rows[k]]
        for i in range(n):
            if k!=i:
                rows[i] = [u-rows[i][k]*v for u,v in zip(rows[i],y,strict=True)]
    return [r[n:] for r in rows]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def enclosure(x):
    n = 1<<80
    z = isqrt(x.numerator*n*n//x.denominator)
    return F(z,n),F(z+1,n)


def instance(rec,e):
    a = rec["H"]["full"]
    h = [[(F(x)+F(a[j][i]))/2 for j,x in enumerate(r)] for i,r in enumerate(a)]
    n = list(map(F,rec["n"]["full"]))
    d = [list(map(F,r)) for r in rec["d"]["full"]]
    assert len(h)==4 and len(n)==len(d)==64
    assert all(x*x<=n[i]*h[j][j] for i,r in enumerate(d) for j,x in enumerate(r))
    for j in range(4):
        h[j][j] *= 1+e
    a = inverse(h)
    d = [[x*(1-e) for x in r] for r in d]
    lengths = []
    for r,u in zip(d,n,strict=True):
        lengths.append(enclosure(u*(1+e)-dot(r,[dot(x,r) for x in a])))
    return a,d,lengths


def score(row,p):
    return dot(row,p)


def radial(p):
    assert min(p)>=0 and sum(p)>0
    return 1-F(4*min(p),sum(p))


def witness_region(keys,rec):
    """Strict/weak membership on a whole segment, endpoints given in homogeneous coordinates."""
    w = rec["witness"]
    a,b = w["limit"],w["inside"]
    assert radial(a)==F(rec["radius"]) and (a==b)==w["hit"]
    assert w["hit"] or radial(b)>radial(a)
    for table,mask in zip(keys,w["masks"],strict=True):
        win = [i for i in range(64) if mask>>i&1]
        assert len(win)==16
        for i,j in product(win,set(range(64))-set(win)):
            assert score(table[i],a)>=score(table[j],a)
            assert (score(table[i],b),-i)>(score(table[j],b),-j)


def witness_path(keys,ray):
    # At a knot use slopes only for the state immediately to its right.
    j,t = ray["ray"],F(ray["radius"])
    assert 0<=j<4 and 0<=t<=1 and (t<1 or ray["hit"])
    for table,mask in zip(keys,ray["masks"],strict=True):
        def key(i):
            a = sum(table[i])
            slope = 4*table[i][j]-a
            return (a+t*slope,0 if ray["hit"] else slope,-i)
        ids = sorted(range(64),key=key,reverse=True)
        assert mask==sum(1<<i for i in ids[:16])


def angle(data,masks,shift):
    g,d,lengths = data
    c,f = [[F(3 if m>>i&1 else -1,4) for i in range(64)] for m in masks]
    fixed = [(abs(c[i])*x,abs(c[i])*y) for i,(x,y) in enumerate(lengths) if c[i]==f[i]]
    lo = sum(x for x,y in fixed)
    # A closed polygon is feasible for every possible set of enclosed true lengths.
    assert all(x+y<=lo for x,y in fixed) and abs(shift)<=lo
    u,v = [[dot(w,r) for r in zip(*d,strict=True)] for w in (c,f)]
    left,right = [[dot(r,w) for r in g] for w in (u,v)]
    a,b,z = dot(left,u),dot(right,v),dot(left,v)
    assert a>0 and b>0
    def total(edge):
        return [sum(t[j] for i,t in enumerate(lengths) if c[i]-f[i]==edge) for j in range(2)]
    p,q = total(1),total(-1)
    l = [shift+(3*x+y)/4 for x,y in zip(p,q,strict=True)]
    r = [shift-(x+3*y)/4 for x,y in zip(p,q,strict=True)]
    def lower(x):
        return min(j*j for j in x) if x[0]*x[1]>0 else F(0)
    x,y = a+lower(l),b+lower(r)
    top = z+max(i*j for i in l for j in r)
    assert top<0 or 25*top*top<16*x*y
    return float(max(F(0),top))/sqrt(float(x*y))


def inside(row,r,ray):
    if ray:
        row = row["ray"]
    if row is None or row["radius"] is None:
        return True
    t = F(row["radius"])
    hit = row["hit"] if ray else row["witness"]["hit"]
    return r<t or (r==t and not hit)


def main():
    raw = (ROOT/"rays.json").read_bytes()
    assert sha256(raw).hexdigest()==PIN
    cases = json.loads(raw)
    bank = {k:[] for k in ("span","union","exact","measured")}
    assert len(cases)==26
    for i,rec in enumerate(cases):
        def read(k):
            z = json.loads((ROOT/f"regions/{k}-{i:02}.json").read_bytes())
            assert z["idx"]==rec["idx"]==i and z["subject"]==rec["subject"]
            return z
        obs = read("critical")
        bank["measured"].append(obs)
        v = read("paid")
        assert v["nominal"]==(i!=14)
        for name in ("span","union","exact"):
            if name not in v:
                assert i==14 and name=="exact"
                continue
            row = v[name]
            bank[name].append(row)
            assert row["status"]=="complete"
            witness_region(rec["tables"],row)
            if name=="span":
                continue
            e = EPS if name=="union" else F(0)
            s = F(-256 if e and i==11 else 0)
            data = instance(rec,e)
            w = row["witness"]
            bound = angle(data,w["masks"],s)
            ray = row["ray"]
            witness_path(rec["tables"],ray)
            along = angle(data,ray["masks"],F(0))
            print(i,name,row["radius"],"closed" if not w["hit"] else "excluded",s,
                  f"{bound:.9f}",ray["radius"],"excluded" if ray["hit"] else "closed",
                  f"{along:.9f}")
        if obs["radius"] is not None:
            r = F(obs["radius"])
            assert F(v["union"]["radius"])<=r
            if obs["witness"]["hit"]:
                assert not inside(v["union"],r,False)
    for name,rows in bank.items():
        assert all(t["status"]=="complete" for t in rows)
        n = Counter("entire" if not t["witness"] else
                    ("excluded" if t["witness"]["hit"] else "closed") for t in rows)
        print(name,len(rows),dict(n))
        for ray in (False,True):
            print("rays" if ray else "all",*[sum(inside(t,r,ray) for t in rows) for r in RADII])


if __name__=="__main__":
    assert __debug__
    main()
