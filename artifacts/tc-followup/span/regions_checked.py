"""Center-to-simplex coverage of *centered direction* for the two archived order keys."""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from math import sqrt
import json
import gzip
from pathlib import Path
from time import perf_counter

from polytope import primitive, dot, walk
from measure_rays import paid, read, ids, poll, PIN

R = (Q(1,16), Q(1,4), Q(1))
ROOT = Path(__file__).resolve().parent


def weights(j,t):
    z,y = t.denominator,t.numerator
    return primitive([z-y+4*y*(i==j) for i in range(4)])


def member(tables,p):
    return tuple(sum(1<<j for j in sorted(range(64),key=lambda j:-dot(table[j],p))[:16])
                 for table in tables)


def evaluator(m):
    row = [sum(x) for x in m]
    total = sum(row)

    @lru_cache(maxsize=12000)
    def project(s):
        t = ids(s)
        assert len(t)==16
        corr = sum(row[j] for j in t)
        u = [4*sum(r[j] for j in t)-a for r,a in zip(m,row)]
        norm = 4*sum(u[i] for i in t)-4*corr+total
        assert norm > 0
        return u,4*corr-total,norm

    @lru_cache(maxsize=24000)
    def measure(pair):
        a,b = pair
        u,v,x = project(a)
        y = project(b)[2]
        z = 4*sum(u[j] for j in ids(b))-v
        assert z*z<=x*y
        return (z>=0 and 25*z*z>=16*x*y),z/sqrt(x*y)

    return measure


class Stopped(Exception):
    pass


def one(data,path,allowance,limit=250000):
    start = perf_counter()
    z,g,digest = read(path)
    assert z["subject"] == data["subject"] and z["idx"] == data["idx"]
    m,scale = paid.positive(g.sum(0))
    tables = data["tables"]
    assert [len(t) for t in tables]==[64,64]
    measure = evaluator(m[:64,:64].tolist())
    results = {}
    failure = None

    def tick():
        poll()
        if perf_counter()-start >= allowance:
            raise Stopped

    for r in R:
        seen = set()
        low = 2.
        when = None

        def visit(pair,p):
            nonlocal low,when,failure
            if pair not in seen:
                seen.add(pair)
                good,value = measure(pair)
                if not good or value<low:
                    low,when = value,(pair,p)
                if not good:
                    assert member(tables,p)==pair
                    failure = (pair,p)
                    return False
            return True

        ray = True
        ray_low = 2.
        for j,moves in enumerate(data["paths"]):
            for t,after,pair in moves:
                if (Q(t),after) <= (r,False):
                    good,v = measure(tuple(pair))
                    ray &= good
                    ray_low = min(v,ray_low)
        try:
            poll()
            if failure is not None:
                assert not visit(*failure)
                how = dict(status="witness",where="inner")
            else:
                tick()
                how = {}
                # A grid is for fast rejection only.
                for j in (1,2,4):
                    for i in range(j+1):
                        for l in range(j-i+1):
                            for k in range(j-i-l+1):
                                p = primitive([(r.denominator-r.numerator)*j+4*r.numerator*a
                                               for a in (i,l,k,j-i-l-k)])
                                if not visit(member(tables,p),p):
                                    break
                            if failure: break
                        if failure: break
                    if failure: break
                if failure:
                    how = dict(status="witness",where="grid")
                else:
                    how = walk(tables,r,16,visit,tick,limit)
                    how["where"] = "cut"
        except Stopped:
            how = dict(status="cap",where="clock")
        if failure:
            assert how["status"]=="witness"
            pair,p = failure
            assert min(p)*4*r.denominator >= sum(p)*(r.denominator-r.numerator)
            assert member(tables,p)==pair and not measure(pair)[0]
        if how["status"]=="complete":
            assert ray and low<=ray_low+1e-14
        items = sorted(seen)
        results[str(r)] = dict(**how,pairs=len(items),low=low if when else None,arg=when,
                              ray=ray,ray_low=ray_low,digest=sha256(str(items).encode()).hexdigest(),
                              elapsed=perf_counter()-start)
    return dict(idx=z["idx"],subject=z["subject"],sha256=digest,regions=results,
                elapsed=perf_counter()-start,scale=scale)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("source",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("begin",type=int,nargs="?",default=0)
    ap.add_argument("end",type=int,nargs="?",default=26)
    ap.add_argument("--seconds",type=int,default=31)
    ap.add_argument("--nodes",type=int,default=250000)
    a = ap.parse_args()
    raw = (ROOT/"rays.json").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    records = json.loads(raw)
    a.out.mkdir(exist_ok=True)
    for j in range(a.begin,a.end):
        poll()
        path = a.out/f"region-{j:02}.json.gz"
        if path.exists():
            continue
        data = one(records[j],a.source/f"final-{j:02}.json.gz",a.seconds,a.nodes)
        wire = gzip.compress((json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode(),
                             compresslevel=4,mtime=0)
        part = path.with_suffix(".part")
        part.write_bytes(wire)
        part.rename(path)
        print(j,round(data["elapsed"],3),[(z["status"],z.get("nodes",0),z["pairs"],z["ray"])
              for z in data["regions"].values()],sha256(wire).hexdigest(),flush=True)


if __name__ == "__main__":
    assert __debug__
    main()
