"""A fixed request strictly inside the 1/16 neighborhood on public relations."""
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
from hashlib import sha256
import json
import gzip

import extremal as e

BASE = Path(__file__).resolve().parent


def cosine_interval(g,d,lengths,coeff):
    u,v = [[e.dot(c,row) for row in zip(*d,strict=True)] for c in coeff]
    p,q = [[e.dot(w,row) for row in g] for w in (u,v)]
    a,b = coeff
    x,y,z = e.dot(u,p),e.dot(v,q),e.dot(v,p)
    assert x>0 and y>0 and z==e.dot(u,q)
    common = [(abs(a[i])*j,abs(a[i])*k) for i,(j,k) in enumerate(lengths) if a[i]==b[i]]
    assert sum(t for t,_ in common)>=max(t+w for t,w in common)
    def bounds(s):
        result = []
        for d in (a,b):
            part = [(d[i]*(1 if a[i]>b[i] else s),r)
                    for i,r in enumerate(lengths) if a[i]!=b[i]]
            result.append([sum(f*r[(f<0)^t] for f,r in part) for t in (0,1)])
        l,r = result
        assert l[0]*l[1]>0 and r[0]*r[1]>0
        n = [z+i*j for i in l for j in r]
        h = [(x+i*i)*(y+j*j) for i in l for j in r]
        assert min(n)>0 and min(h)>0
        return min(n)**2/max(h),max(n)**2/min(h)
    return bounds(1),bounds(-1)


def exact_orders(z,p):
    orders = []
    for table,name in zip(z["tables"],("head","full"),strict=True):
        scores = [e.dot(row,p) for row in table]
        assert len(set(scores))==64
        order = sorted(range(64),key=lambda i:-scores[i])
        keys = []
        for row,n in zip(z["d"][name],z["n"][name],strict=True):
            v = e.dot([F(y) for y in row],p)
            keys.append(v*abs(v)/F(n))
        assert all(keys[i]>keys[j] for i,j in zip(order,order[1:]))
        orders.append(order)
    return orders


def main():
    data = (BASE/"rays.json").read_bytes()
    assert sha256(data).hexdigest()==e.PIN
    z = json.loads(data)[4]
    assert z["subject"]=="public_relations"
    p = (8,8,9,9)
    assert e.radial(p)==F(1,17)<F(1,16)
    orders = exact_orders(z,p)
    selected = [set(order[:16]) for order in orders]
    pair = [sum(1<<i for i in s) for s in selected]
    assert all(pair!=mask for path in z["paths"] for _,_,mask in path)
    assert len(selected[0]&selected[1])==13
    c = [[F(int(i in s))-F(1,4) for i in range(64)] for s in selected]
    v = json.loads((BASE/"regions/paid-04.json").read_bytes())
    for name in ("exact","union"):
        tests = v[name]
        assert pair==tests["witness"]["masks"]
        assert F(tests["radius"])<F(1,17)<F(1,16)<F(tests["ray"]["radius"])
    print("strict orders preserved, weights",p,"over 34, hits",13)
    print("masks",*pair)
    for (lo,hi),lower,upper in zip(cosine_interval(*e.instance(z,0),c),
                                  (921788,602765),(921789,602766),strict=True):
        assert F(lower,10**6)**2<lo<=hi<F(upper,10**6)**2
        print("cosine between",lower,upper,"millionths")
    gram = (BASE.parent/"selection/qwen/final-04.json.gz").read_bytes()
    record = json.loads((BASE/"regions/critical-04.json").read_bytes())
    assert sha256(gram).hexdigest()==record["sha256"]
    rows = json.loads(gzip.decompress(gram))["grams"]
    assert len(rows)==52
    # Same binary64 forward sum of components, then exact signed comparison.
    def forward(col):
        v = 0.0
        for x in col:
            v += x
        return F(v)
    a = map(forward,zip(*rows,strict=True))
    matrix = [[None]*68 for _ in range(68)]
    for i in range(68):
        for j in range(i,68):
            matrix[i][j] = matrix[j][i] = next(a)
    assert next(a,None) is None
    u,v = [[e.dot(x,r[:64]) for r in matrix[:64]] for x in c]
    x,y,t = e.dot(c[0],u),e.dot(c[1],v),e.dot(c[0],v)
    assert min(x,y,t)>0
    assert F(932148,10**6)**2<t*t/(x*y)<F(932149,10**6)**2
    print("measured cosine",round(sqrt(float(t*t/(x*y))),9))


if __name__=="__main__":
    assert __debug__
    main()
