"""Reproduce pointwise guarantees and counterexamples without evaluation Grams.

Take only archived paths, norms, query dots and symmetrized query Grams.
Arbitrary positive semidefinite completion, scores and sets held fixed.
"""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from time import perf_counter
import argparse
import gzip
import json
import sys

import extremal
from extremal import ROOT,PIN,EPS
import diagnostic as span
sys.path.insert(0,str(ROOT.parent/"probes"))
import checked_screen as safe
import screen as ar

try:
    from night_guard import poll
except ImportError:
    def poll():
        pass


def ids(mask):
    return [i for i in range(64) if mask>>i&1]


def adverse_corner(m,first,second):
    # Follow the negative gradient of the nominal support. This is a proposal only.
    c,d = ar.weights(first,second)
    _,lam = m.exact(c,d)
    a,b = 1-ar.RHO*lam,1-ar.RHO/lam
    s = [a*x+b*y for x,y in zip(c,d)]
    z = [x-y for x,y in zip(c,d)]
    u,t = ar.combine(s,m.w),ar.combine(z,m.w)
    total = sum(h for h,j in zip(m.hi,z) if j)
    mu = [total/m.hi[i] if j else 0 for i,j in enumerate(z)]

    def delta(h,x):
        return ((h>0)-(h<0))*EPS*span.root_bound(x,upper=False)

    diag = [r[i] for i,r in enumerate(m.g)]
    dots = [[x-delta(s[i]*u[j]+ar.K*(mu[i]*m.w[i][j]-z[i]*t[j]),m.n[i]*diag[j])
             for j,x in enumerate(r)] for i,r in enumerate(m.d)]
    gram = [[x-delta(-u[j]*u[k]+ar.K*(t[j]*t[k]-sum(
                     v*w[j]*w[k] for v,w in zip(mu,m.w))),diag[j]*diag[k])
             for k,x in enumerate(r)] for j,r in enumerate(m.g)]
    return safe.Gram(dots,[u*(1+EPS) for u in m.n],gram)


def witness(m,w,masks,shift):
    # Recheck the replacement and strict failure without using its suggested angle.
    assert w.ok and w.g==tuple(zip(*w.g))
    for i,(x,y) in enumerate(zip(m.n,w.n,strict=True)):
        assert abs(x-y)<=EPS*x
        for j in range(4):
            assert (m.d[i][j]-w.d[i][j])**2<=EPS**2*x*m.g[j][j]
    for i in range(4):
        for j in range(4):
            assert (m.g[i][j]-w.g[i][j])**2<=EPS**2*m.g[i][i]*m.g[j][j]
    g = extremal.inverse([list(r) for r in w.g])
    lengths = [extremal.enclosure(u-extremal.dot(d,[extremal.dot(x,d) for x in g]))
               for d,u in zip(w.d,w.n,strict=True)]
    return extremal.angle((g,w.d,lengths),masks,shift)


def solve(rec):
    d = rec["d"]["full"]
    n = rec["n"]["full"]
    h = rec["H"]["full"]
    g = [[(Q(x)+Q(h[j][i]))/2 for j,x in enumerate(row)] for i,row in enumerate(h)]
    m = safe.Gram(d,n,g,EPS)
    s = span.prepare(d,n,g,EPS)
    assert s.feasible
    output = {}
    for pair in sorted({tuple(masks) for path in rec["paths"] for _,_,masks in path}):
        poll()
        a,b = map(ids,pair)
        v = m.decide(a,b) if m.ok else None
        span_ok = s.check(a,b)["span_residual"]
        legal = v and v["box"]=="guaranteed"
        item = dict(masks=pair,span=span_ok,trial=v["trial"] if legal else None,
                    nominal=v["exact"]["answer"] if m.ok else "unsupported")
        if span_ok or legal:
            assert item["nominal"]!="adverse"
            item.update(status="pass")
        else:
            kind = "original"
            if not m.ok:
                kind = "lift"
                w = safe.Gram([[x*(1-EPS) for x in r] for r in m.d],[x*(1+EPS) for x in m.n],
                              [[y*(1+EPS*(i==j)) for j,y in enumerate(r)] for i,r in enumerate(m.g)])
            elif v["exact"]["answer"]=="adverse":
                w = m
            else:
                kind = "corner"
                w = adverse_corner(m,a,b)
            answer = v["exact"] if w is m else w.decide(a,b)
            if answer.get("answer")=="adverse":
                t = Q(answer["common"])
                value = witness(m,w,pair,t)
                item.update(status="adverse",kind=kind,shift=str(t),display=value)
            else:
                item.update(status="unknown")
        output["-".join(map(str,pair))] = item
    return output


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out",type=Path)
    ap.add_argument("begin",type=int,nargs="?",default=0)
    ap.add_argument("end",type=int,nargs="?",default=26)
    a = ap.parse_args()
    a.out.mkdir(exist_ok=True)
    raw = (ROOT/"rays.json").read_bytes()
    assert sha256(raw).hexdigest()==PIN
    for rec in json.loads(raw)[a.begin:a.end]:
        poll()
        j = rec["idx"]
        dest = a.out/f"box-{j:02}.json.gz"
        if dest.exists():
            continue
        start = perf_counter()
        records = solve(rec)
        z = dict(idx=j,subject=rec["subject"],seconds=perf_counter()-start,rows=records)
        wire = gzip.compress((json.dumps(z,sort_keys=True,separators=(",",":"),
                         allow_nan=False)+"\n").encode(),compresslevel=5,mtime=0)
        tmp = dest.with_suffix(".part")
        tmp.write_bytes(wire)
        tmp.rename(dest)
        print(j,round(z["seconds"],3),dict(Counter(
              r.get("kind",r["status"]) for r in records.values())),sha256(wire).hexdigest(),flush=True)


if __name__=="__main__":
    assert __debug__
    main()
