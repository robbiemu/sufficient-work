"""Strict read-only replay for saved bracket receipts.

A missing layer, map, trial or field must fail. Never ask the producer to
create a missing trial during a replay.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import math
from pathlib import Path
from time import perf_counter
import brackets as job

transport=job.transport
HERE=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Verification requires assertions")


def real(x):
    return type(x) in (int,float) and math.isfinite(x)


def trial_schema(z,case):
    assert isinstance(z,dict)
    assert z["index"]==[case["width"],case["bits"],case.get("word")]
    if not case["available"]:
        assert set(z)=={"index","cert"}
        return
    assert set(z)=={"index","cert","numeric","trial","estimate_seconds","exact_seconds"}
    for key in ("estimate_seconds","exact_seconds"):
        assert real(z[key]) and z[key]>=0
    assert type(z["cert"]) is dict
    n,w=z["numeric"],z["trial"]
    assert type(n) is type(w) is dict
    assert set(w)=={"price","X","Q"}
    assert set(n)=={"equal","equal_rank","rank","price","evaluations","ratios","relative","losses"}
    assert type(n["price"]) is type(w["price"]) is int and n["price"]==w["price"]
    assert 0<=w["price"]<=job.cert.UNIT
    assert type(n["evaluations"]) is int and n["evaluations"]>=2
    assert real(n["relative"]) and n["relative"]>=0
    for k in ("equal_rank","rank"):
        assert type(n[k]) is int and 0<=n[k]<=64
    for k in ("equal","ratios","losses"):
        assert type(n[k]) is list and len(n[k])==2 and all(real(x) and x>=0 for x in n[k])
    for k in ("Q","X"):
        assert type(w[k]) is list and len(w[k])==2 and type(w[k][0]) is int
        assert type(w[k][1]) is list and len(w[k][1])==64*n["rank"]
        assert all(type(y) is int for y in w[k][1])


def schema(prev,cases):
    assert type(prev) is list and len(prev)==len(cases)==6
    for z,case in zip(prev,cases,strict=True):
        trial_schema(z,case)


def read(root,i):
    code=transport.files()
    code["brackets.py"]=sha256((HERE/"brackets.py").read_bytes()).hexdigest()
    prod,a=transport.load(root/"clipping"/f"layer-{i:02}.json.gz")
    gram,b=transport.load(root/"lattice-gram"/f"gram-{i:02}.json.gz")
    out,c=transport.load(root/transport.DEST/f"interval-{i:02}.json.gz")
    assert gram["pin"]==a and gram["layer"]==i==prod["number"]
    assert gram["code"]["product_gram.py"]==code["product_gram.py"]
    assert out["inputs"]==dict(code=code,clip=a,gram=b,layer=i)
    assert out["seconds"]>0 and out["peak"]>0
    assert type(out["trials"]) is dict
    assert len(prod["rows"])==7 and prod["rows"].keys()==gram["data"].keys()==out["trials"].keys()
    for k,r in prod["rows"].items():
        assert r["pos"]==gram["data"][k]["pos"]
        schema(out["trials"][k],job.es.check(r["lattice"]))
    return prod,gram,out,c


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("begin",type=int,nargs="?",default=0)
    ap.add_argument("end",type=int,nargs="?",default=24)
    ap.add_argument("--exact-only",action="store_true")
    args=ap.parse_args()
    assert 0<=args.begin<args.end<=24
    try:
        from night_guard import poll
    except ImportError:
        def poll():
            return None
    poll()
    t=perf_counter()
    print("verifier",sha256(Path(__file__).read_bytes()).hexdigest(),flush=True)
    total=Counter()
    width=0
    positions=set()
    for i in transport.ORDER[args.begin:args.end]:
        poll()
        start=perf_counter()
        a,b,z,pin=read(args.root,i)
        for k,r in sorted(a["rows"].items(),key=lambda row:row[1]["pos"]):
            assert r["pos"] not in positions
            positions.add(r["pos"])
            trials=job.cases(r["lattice"],b["data"][k],z["trials"][k],poll,args.exact_only)
            for item in trials:
                v=item["cert"]
                if v["lower"] is not None:
                    width=max(width,F(v["upper"])-F(v["lower"]))
                total[v["resolved"]]+=1
                total["loose"]+=int(not v["tight"])
        print("verified",i,pin,"seconds",perf_counter()-start,flush=True)
    assert len(positions)==7*(args.end-args.begin)
    if len(positions)==168:
        assert positions==set(range(168))
    print("total",dict(total),"max gap",float(width),"seconds",perf_counter()-t,flush=True)


if __name__=="__main__":
    main()
