"""First unanswered mixture, using no new Gram and no center anchors."""
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as Q
from time import perf_counter
import json
import sys
import argparse

from critical import first, ray, radius
from regions import member, ROOT, poll, PIN
from measure_rays import ids, sym, EPS
import diagnostic as span
import checked_screen


def one(record, seconds=30, limit=100000):
    start = perf_counter()
    d, n = record["d"]["full"], record["n"]["full"]
    h = sym(record["H"]["full"])
    keys = record["tables"]
    plain = span.prepare(d, n, h, EPS)
    priced = checked_screen.Gram(d, n, h, EPS)
    assert plain.feasible
    result = dict(idx=record["idx"], subject=record["subject"], nominal=priced.ok)
    result["setup"] = perf_counter()-start
    used = dict(span=0., support=0.)

    @lru_cache(maxsize=20000)
    def test(pair):
        a, b = map(ids, pair)
        t = perf_counter()
        flag = plain.check(a,b)["span_residual"]
        used["span"] += perf_counter()-t
        if not priced.ok:
            return dict(span=flag, union=flag, status="unsupported")
        t = perf_counter()
        decision = priced.decide(a,b)
        used["support"] += perf_counter()-t
        answer = decision["exact"]["answer"]
        union = flag or decision["box"] == "guaranteed"
        assert not (union and answer == "adverse")
        return dict(span=flag, union=union, exact=answer == "guaranteed",
                    status=answer, box=decision["box"])

    def tick():
        poll()
        return perf_counter()-start > seconds

    for name in (("span", "union", "exact") if priced.ok else ("span", "union")):
        def ok(pair):
            return test(pair)[name]

        def along(pair):
            poll()
            return (ok(pair),)
        inc = ray(record,along)
        obj = first(keys,16,ok,tick,limit)
        w = obj["witness"]
        if w:
            a, b = w["limit"], w["inside"]
            assert Q(obj["radius"]) == radius(a)
            for pt in (b,tuple(i+j for i,j in zip(a,b))):
                assert member(keys,pt)==w["masks"]
            assert not ok(w["masks"])
            w.update(check=test(w["masks"]),limit_good=ok(member(keys,a)),
                     interior_radius=str(radius(b)))
            if obj["status"]=="complete":
                assert w["hit"] != w["limit_good"]
        if inc and obj["status"]=="complete":
            assert w and (Q(obj["radius"]),not w["hit"]) <= (Q(inc["radius"]),not inc["hit"])
        obj["ray"] = inc
        result[name] = obj
    result.update(seconds=perf_counter()-start, extra_calls=test.cache_info().misses, used=used)
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("begin",type=int,nargs="?",default=0)
    p.add_argument("end",type=int,nargs="?",default=26)
    a = p.parse_args()
    a.out.mkdir(exist_ok=True)
    wire = (ROOT/"rays.json").read_bytes()
    assert sha256(wire).hexdigest()==PIN
    data = json.loads(wire)
    for j in range(a.begin,a.end):
        poll()
        dest = a.out/f"paid-{j:02}.json"
        if dest.exists():
            continue
        x = one(data[j])
        assert x["idx"]==j
        payload = (json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
        tmp = dest.with_suffix(".part")
        tmp.write_bytes(payload)
        tmp.rename(dest)
        print(j,round(x["seconds"],3),x["extra_calls"],x["union"]["status"],
              x["union"]["radius"],sha256(payload).hexdigest(),flush=True)


if __name__=="__main__":
    assert __debug__
    main()
