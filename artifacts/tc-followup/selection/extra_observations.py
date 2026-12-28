"""Audit both archived cosines and reprice every saved trial using fractions."""
from time import perf_counter
START = perf_counter()
from collections import Counter
from fractions import Fraction as Q
from math import isqrt
import argparse
from pathlib import Path
import gzip
import json

import check_observations as obs
from check_observations import paid,p,poll,safe,digest
import price_boxes

if not __debug__:
    raise RuntimeError("Assertions required")


def angle(t,w):
    x,y,z = paid.moments(*t,w)
    assert min(x,y)>0 and z*z<=x*y
    scale = 1<<100
    a = z*z*scale**2/(x*y)
    k = isqrt(a.numerator//a.denominator)
    assert k*k<=a<(k+1)**2
    l,h = Q(k,scale),Q(k+int(a!=k*k),scale)
    return (l,h) if z>=0 else (-h,-l)


def diff(a,b):
    return max(a[1]-b[0],b[1]-a[0])


def verify(root,prior,arch):
    out = {}
    counts = Counter()
    for k,loss in p.tasks():
        poll()
        tag = k+"-"+loss
        path = root/(tag+".json.gz")
        assert digest(path)==arch["inputs"][tag]
        _,g = p.read(path)
        whole = paid.packed_integer(g.sum(0))
        for proxy,idx in [("head",[0]),("attention",[0,11,13])]:
            poll()
            part = g[idx].sum(0)
            left = g[[i for i in range(len(g)) if i not in idx]].sum(0)
            hidden = safe.Gram(*paid.args(left),paid.E)
            assert hidden.ok
            front = paid.packed_integer(part)
            back = paid.packed_integer(left)
            top = front[0]*back[1]+back[0]*front[1],front[1]*back[1]
            v,n = front
            pd = tuple(Q(v[i,i],n) for i in range(68))
            for q in p.QUERIES:
                key = tag+"-"+proxy+"-"+q
                old,r = prior[key],arch["rows"][key]
                a,b = old["head"],old["full"]
                w = paid.screen.weights(a,b)
                vis = paid.moments(*front,w)
                assert list(map(str,vis))==r["visible"]
                angles = angle(whole,w),angle(top,w)
                report = (Q(old["actual"]["cos"]),)*2
                discrepancy = [diff(t,report) for t in angles]+[diff(*angles)]
                assert max(discrepancy)<=Q(1,10**10)
                assert r["good"]==old["good"]==paid.classify(top,a,b)==paid.classify(whole,a,b)
                answers = Counter()
                for z in r["bounds"]:
                    v2 = price_boxes.prices(hidden,pd[:64],pd[64:],a,b,vis,trial=Q(z["lam"]))
                    assert v2["state"]=="checked" and v2["trial"]==Q(z["lam"])
                    for term in ("entry","aggregate"):
                        val = Q(z["center"])-Q(z["common"])-Q(z[term])
                        assert v2[term]==val
                        answers[term] += int(val>0)
                        counts["margins"] += 1
                        if val>0:
                            assert min(t[0] for t in angles)>Q(4,5)
                    counts["trials"] += 1
                assert all(r[t]==bool(answers[t]) for t in ("entry","aggregate"))
                counts["cases"] += 1
                out[key] = [str(x) for x in discrepancy]
    assert out.keys()==arch["rows"].keys()==prior.keys() and len(out)==256
    return dict(summary=dict(counts),bounds=out,maxima=[
        str(max(Q(z[i]) for z in out.values())) for i in range(3)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder",type=Path)
    ap.add_argument("prior",type=Path)
    ap.add_argument("joint",type=Path)
    ap.add_argument("out",type=Path)
    a = ap.parse_args()
    assert digest(a.joint)=="5c8343074c821b74bd46d0e8fcbd01c26b9c84c797cc3cb709b1a68cdbf41746"
    arch = json.loads(gzip.decompress(a.joint.read_bytes()))
    assert digest(a.prior)==arch["reference"]
    z = verify(a.folder,json.loads(a.prior.read_bytes())["rows"],arch)
    z.update(prior=digest(a.prior),joint=digest(a.joint),
             driver=digest(Path(__file__)),prices=digest(Path(price_boxes.__file__)))
    raw = (json.dumps(z,sort_keys=True,separators=(",",":"))+"\n").encode()
    if a.out.exists():
        assert a.out.read_bytes()==raw
    else:
        with a.out.open("xb") as f:
            f.write(raw)
    print(z["summary"],"upper bounds",list(map(lambda v:float(Q(v)),z["maxima"])))
    print("checked",digest(a.out),"time",perf_counter()-START)


if __name__=="__main__":
    main()
