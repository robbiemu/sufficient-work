"""Reproduce fixed-set screens with the checked API and charge two uncertain blocks."""
from time import perf_counter
START = perf_counter()
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import argparse
import gzip
import json
import sys

import paid
import policy as p
from evaluate import poll
import checked_screen as safe
import uncertain

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Assertions required")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def timed(clock,key,fn,*args):
    t = perf_counter()
    out = fn(*args)
    clock[key] += perf_counter()-t
    return out


def panel(folder,k,loss,prior,clock):
    path = folder/f"{k}-{loss}.json.gz"
    meta,g = timed(clock,"read",p.read,path)
    assert meta["key"]==k and meta["loss"]==loss and meta["ids"]==list(range(68))
    full = g.sum(0)
    whole = timed(clock,"positive",paid.positive,full)
    bank = timed(clock,"full_setup",safe.Gram,*paid.args(full),paid.E)
    assert bank.ok
    review = {str(e):timed(clock,"old_setup",paid.dg.prepare,*paid.args(full),e) for e in (Q(0),paid.E)}
    out = {}
    for proxy,idx in [("head",[0]),("attention",[0,11,13])]:
        poll()
        part = g[idx].sum(0)
        other = g[[i for i in range(len(g)) if i not in idx]].sum(0)
        rest = timed(clock,"remainder_setup",safe.Gram,*paid.args(other),paid.E)
        assert rest.ok
        front = timed(clock,"positive",paid.positive,part)
        back = timed(clock,"positive",paid.positive,other)
        top = front[0]*back[1]+back[0]*front[1],front[1]*back[1]
        # The following two centers fix F and P exactly. Reconstruct the
        # remainder for scoring with only their observed entries.
        def sub():
            f,m = top
            v,n = front
            def diff(i,j):
                return Q(f[i,j],m)-Q(v[i,j],n)
            y = safe.Gram([[diff(i,j) for j in range(64,68)] for i in range(64)],
                          [diff(i,i) for i in range(64)],
                          [[diff(i,j) for j in range(64,68)] for i in range(64,68)],paid.E)
            assert y.n==rest.n and y.d==rest.d and y.g==rest.g
            return y,tuple(Q(v[i,i],n) for i in range(68))
        diff,diag = timed(clock,"joint_setup",sub)
        for q in p.QUERIES:
            label = f"{k}-{loss}-{proxy}-{q}"
            old = prior[label]
            a,b = p.order(p.score(part,q)),p.order(p.score(full,q))
            assert paid.order_exact(whole[0],q)==b==paid.order_exact(top[0],q)
            assert paid.order_exact(front[0],q)==a
            first,second = a[:16],b[:16]
            assert first==old["head"] and second==old["full"]
            assert old["good"]==paid.classify(top,first,second)==paid.classify(whole,first,second)
            assert all(timed(clock,"old_test",f.check,first,second)==old["review"][e] for e,f in review.items())
            assert timed(clock,"full_test",bank.decide,first,second)==old["core"]
            vis = timed(clock,"contract",paid.moments,*front,paid.screen.weights(first,second))
            assert all(type(v) is Q and type(v.numerator) is int for v in vis)
            split = timed(clock,"remainder_test",rest.decide,first,second,vis)
            assert split==old["split"]
            r = timed(clock,"joint_test",uncertain.combined,diff,diag[:64],diag[64:],
                      first,second,vis)
            assert r["state"]=="checked"
            if r["entry"] or r["aggregate"]:
                assert old["good"] and split["box"]=="guaranteed"
            out[label] = dict(r,good=old["good"],baseline=split["box"],visible=list(map(str,vis)))
    return out,digest(path)


def summary(rows):
    labels = {}
    for suffix in ("attention-single","attention-average","head-single","head-average"):
        for i in (0,2):
            a = [r for key,r in rows.items() if key.endswith("-"+suffix) and int(key.split("-")[0][-1])>=i]
            assert len(a)==(64 if not i else 48)
            stats = dict(n=len(a),good=sum(x["good"] for x in a),split=sum(x["baseline"]=="guaranteed" for x in a))
            for name in ("entry","aggregate"):
                stats[name] = dict(pass_count=sum(x[name] for x in a),
                    wrong=sum(x[name] and not x["good"] for x in a),
                    missed=sum(x["good"] and not x[name] for x in a),
                    lost=sum(x["baseline"]=="guaranteed" and not x[name] for x in a))
            labels[("held-" if i else "all-")+suffix] = stats
    return labels


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder",type=Path)
    ap.add_argument("old",type=Path)
    ap.add_argument("out",type=Path)
    args = ap.parse_args()
    clock = Counter()
    prior = json.loads(args.old.read_bytes())["rows"]
    assert digest(args.old)=="8a05dadd21b0d81563c0317d7445dbe78fb344cec3634aa162101074c44dd375"
    stages = [Path(v.__file__) for v in (p,paid,paid.screen,paid.dg,safe,uncertain,sys.modules["evaluate"])]
    stages.append(Path(__file__))
    code = {p.name:digest(p) for p in stages}
    inputs,rows = {},{}
    for k,loss in p.tasks():
        poll()
        results,pin = panel(args.folder,k,loss,prior,clock)
        inputs[f"{k}-{loss}"] = pin
        rows.update(results)
    assert len(rows)==256 and rows.keys()==prior.keys()
    census = summary(rows)
    data = dict(code=code,clock=dict(clock),inputs=inputs,rows=rows,summary=census,
                reference=digest(args.old),seconds=perf_counter()-START)
    if args.out.exists():
        old = json.loads(gzip.decompress(args.out.read_bytes()))
        assert all(old[k]==data[k] for k in data if k not in ("clock","seconds"))
    else:
        with args.out.open("xb") as h:
            h.write(gzip.compress((json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode(),
                                  compresslevel=5,mtime=0))
    for k,v in census.items():
        print(k,v["good"],v["split"],v["entry"]["pass_count"],v["aggregate"]["pass_count"])
    print("replayed",len(rows),digest(args.out),"seconds",data["seconds"])


if __name__=="__main__":
    main()
