"""Locate the first bad directional choice for every four-query mixture, if one exists."""
from fractions import Fraction as Q
from heapq import heappush, heappop
from functools import lru_cache, reduce
from operator import and_
from itertools import count
from time import perf_counter
from pathlib import Path
import gzip
import argparse
import json

from polytope import center, simplex, dot, split, crossing, cut
from regions import evaluator, member, weights, ROOT, paid, poll, PIN, read, sha256


def radius(p):
    return 1-Q(4*min(p),sum(p))


def face(v, strict, r):
    loc = [(a,f) for a,f in v if radius(a)==r]
    assert loc
    contains = not (strict & reduce(and_,(s for _,s in loc)))
    return center(loc),contains


def first(tables, k, good, tick, limit):
    n = len(tables[0])
    sequence = count()
    q = []
    evaluations = 0
    for j in range(4):
        v = simplex(Q(1))
        # This tetrahedron is the sector where j is a least coordinate.
        v[j] = ((1,1,1,1),v[j][1])
        heappush(q,(Q(0),next(sequence),v,0,frozenset()))

    @lru_cache(maxsize=18000)
    def values(p):
        return tuple(tuple(dot(p,row) for row in table) for table in tables)

    @lru_cache(maxsize=18000)
    def clean(pair):
        nonlocal evaluations
        evaluations += 1
        return good(pair)

    nodes = leaves = excluded = ties = 0
    witness = None
    status = "complete"
    bound = None
    while q:
        if bound is not None and q[0][0]>bound:
            break
        if nodes>=limit or (nodes%128==0 and tick()):
            status = "cap"
            break
        r,_,v,strict,fixed = heappop(q)
        nodes += 1
        p = center(v)
        orders = [sorted(range(n),key=z.__getitem__,reverse=True) for z in values(p)]
        pair = tuple(sum(1<<j for j in a[:k]) for a in orders)
        test = split(v,[values(a) for a,t in v],orders,k,fixed)
        if test is None:
            leaves += 1
            if not clean(pair):
                z,hit = face(v,strict,r)
                assert radius(z)==r and (hit or radius(p)>r)
                bound = r
                witness = dict(limit=z,inside=z if hit else p,masks=pair,hit=hit)
                if hit:
                    break
                ties += 1
            continue
        m,i,j = test
        h = [dot(a,tables[m][i])-dot(a,tables[m][j]) for a,_ in v]
        edges = crossing(v,h)
        bit = 1 << (len(fixed)+4)
        for sign in (True,False):
            child = cut(v,h,edges,sign,bit,strict)
            if child is not None:
                a,t = child
                low = min(radius(x) for x,_ in a)
                assert low>=r
                heappush(q,(low,next(sequence),a,t,fixed|{test}))
            else:
                excluded += 1

    return dict(status=status,radius=str(bound) if bound is not None else None,
                witness=witness,nodes=nodes,leaves=leaves,seen=evaluations,
                open_bad=ties,empty=excluded,left=len(q))


def ray(data,measure):
    # At a shared coordinate (t,False) precedes its right limit (t,True).
    bad = [(Q(t),after,j,pair) for j,moves in enumerate(data["paths"])
           for t,after,pair in moves if not measure(tuple(pair))[0]]
    if bad:
        r,after,j,pair = min(bad)
        return dict(radius=str(r),hit=not after,ray=j,masks=pair)
    return None


def one(data,path,allowance,limit=100000):
    t0 = perf_counter()
    z,g,digest = read(path)
    assert z["subject"]==data["subject"] and z["idx"]==data["idx"]
    m = paid.positive(g.sum(0))[0]
    measure = evaluator(m[:64,:64].tolist())

    def tick():
        poll()
        return perf_counter()-t0 > allowance

    tables = data["tables"]
    inc = ray(data,measure)
    obj = first(tables,16,lambda pair:measure(pair)[0],tick,limit)
    w = obj["witness"]
    if w:
        a,b = w["limit"],w["inside"]
        assert Q(obj["radius"]) == radius(a)
        for x in (b,tuple(i+j for i,j in zip(a,b))):
            assert member(tables,x)==w["masks"]
        ok,value = measure(w["masks"])
        assert not ok
        w.update(cos=value,limit_good=measure(member(tables,a))[0],interior_radius=str(radius(b)))
        if obj["status"]=="complete":
            assert w["hit"] != w["limit_good"]
    if inc and obj["status"]=="complete":
        assert w and (Q(obj["radius"]),not w["hit"]) <= (Q(inc["radius"]),not inc["hit"])
    obj.update(idx=z["idx"],subject=z["subject"],sha256=digest,ray=inc,seconds=perf_counter()-t0)
    return obj


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("source",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("begin",type=int,nargs="?",default=0)
    ap.add_argument("end",type=int,nargs="?",default=26)
    ap.add_argument("--seconds",type=int,default=20)
    ap.add_argument("--nodes",type=int,default=100000)
    a = ap.parse_args()
    d = (ROOT/"rays.json").read_bytes()
    assert sha256(d).hexdigest()==PIN
    records = json.loads(d)
    a.out.mkdir(exist_ok=True)
    for j in range(a.begin,a.end):
        path = a.out/f"critical-{j:02}.json"
        if path.exists():
            continue
        poll()
        data = one(records[j],a.source/f"final-{j:02}.json.gz",a.seconds,a.nodes)
        wire = (json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
        tmp = path.with_suffix(".part")
        tmp.write_bytes(wire)
        tmp.rename(path)
        print(j,round(data["seconds"],3),data["status"],data["nodes"],data["radius"],
              data["witness"] and data["witness"]["hit"],sha256(wire).hexdigest(),flush=True)


if __name__ == "__main__":
    assert __debug__
    main()
