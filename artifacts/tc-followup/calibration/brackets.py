"""Measured fixed-header driver. Replays the exact checks and numerical proposals independently."""
from time import perf_counter
START = perf_counter()

import argparse
from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import frexp,ldexp,isclose
from pathlib import Path
import resource

import bracket_run as transport
import interval as cert
import exact_screen as es

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled")


def bind(meta,gram):
    assert meta["exponent"]==gram["powers"]
    assert cert.traces(cert.full(gram["numerators"],object))==meta["frobenius_sq"]
    factor=F(2)**gram["powers"]
    old=meta["small_gram"]
    unit=max(abs(v) for v in old)
    assert unit>0 and max(abs(v-float(x*factor)) for v,x in zip(old,gram["numerators"],strict=True))<1e-10*unit
    return es.check(meta)


def numerical(meta,case):
    # Common power-of-two scaling keeps mesh limits away from the range of the data.
    e=frexp(max(abs(v) for v in meta["small_gram"]))[1]//2
    step=F(case["sigma2"])*F(2)**(-2*e)
    scaled=dict(small_gram=[ldexp(v,-2*e) for v in meta["small_gram"]])
    num,w=cert.estimate(scaled,dict(case,sigma2=str(step)))
    for k in ("losses","equal"):
        num[k]=[ldexp(v,2*e) for v in num[k]]
    # The trial for C/2^e at s/2^e becomes (Q/2^e, 2^e X) at C,s.
    w["Q"][0]+=e
    w["X"][0]-=e
    return num,w


def verify(gram,case,w):
    # Caller establishes (14) first. This routine prices arbitrary trial coordinates.
    raw=cert.verify(gram,case,w)
    energy=min(cert.traces(cert.full(gram["numerators"],object)))*F(2)**gram["powers"]
    constant=case["width"]*F(case["sigma2"])/energy
    low=constant if raw["lower"] is None else max(constant,F(raw["lower"]))
    high=F(raw["upper"])
    assert low<=high
    verdict="yes" if 4*high<=1 else "no" if 4*low>1 else "unknown"
    assert not (verdict=="no" and case["guaranteed"])
    return dict(eta=raw["eta"],lower=str(low),upper=str(high),resolved=verdict,
                tight=high-low<=F(1,100000))


def check_estimate(saved,num,w):
    assert saved.keys()==num.keys()
    assert saved["price"]==w["price"] and 0<=saved["price"]<=cert.UNIT
    assert saved["rank"]*64==len(w["Q"][1])
    # The saved discrete bisection path is checked on the measurement build.
    for k in ("price","rank","equal_rank","evaluations"):
        assert type(saved[k])==int and saved[k]==num[k],k
    for k in ("losses","equal","ratios","relative"):
        a,b=saved[k],num[k]
        pairs=[(a,b)] if k=="relative" else zip(a,b,strict=True)
        assert all(isclose(x,y,rel_tol=1e-10,abs_tol=1e-15) for x,y in pairs),k


def cases(meta,gram,saved=None,poll=lambda:None,exact_only=False):
    policies=bind(meta,gram)
    out=[]
    if saved is not None:
        assert len(saved)==len(policies)
    for j,case in enumerate(policies):
        poll()
        key=[case["width"],case["bits"],case.get("word")]
        prev=saved[j] if saved is not None else None
        if not case["available"]:
            nop=dict(index=key,cert=dict(eta=None,lower=None,upper=None,
                                       resolved="unavailable",tight=False))
            if prev is not None:
                assert prev==nop
            out.append(nop)
            continue
        start=perf_counter()
        if prev is None:
            num,w=numerical(meta,case)
        else:
            assert prev["index"]==key
            num,w=prev["numeric"],prev["trial"]
            if not exact_only:
                other,_=numerical(meta,case)
                check_estimate(num,other,w)
        t=perf_counter()
        ok=verify(gram,case,w)
        end=perf_counter()
        if prev is not None:
            assert ok==prev["cert"]
        if not exact_only and "samples" in meta and case["width"]==64:
            sample,=[v for v in meta["samples"] if v["bits"]==case["bits"]]
            assert isclose(sample["expected"],sum(num["equal"])/2,rel_tol=1e-8)
        out.append(dict(index=key,cert=ok,numeric=num,trial=w,
                        estimate_seconds=t-start,exact_seconds=end-t))
    return out


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("begin",type=int,nargs="?",default=0)
    ap.add_argument("end",type=int,nargs="?",default=24)
    mode=ap.add_mutually_exclusive_group()
    mode.add_argument("--make",action="store_true")
    mode.add_argument("--exact-only",action="store_true")
    args=ap.parse_args()
    assert 0<=args.begin<args.end<=24
    try:
        from night_guard import poll
    except ImportError:
        if args.make:
            raise
        def poll():
            return None
    poll()
    code=transport.files()
    code["brackets.py"]=sha256(Path(__file__).read_bytes()).hexdigest()
    total=Counter()
    width=0
    folder=args.root/transport.DEST
    if args.make:
        folder.mkdir(exist_ok=True)
    for i in transport.ORDER[args.begin:args.end]:
        poll()
        t=perf_counter()
        source,a=transport.load(args.root/"clipping"/f"layer-{i:02}.json.gz")
        exact,b=transport.load(args.root/"lattice-gram"/f"gram-{i:02}.json.gz")
        assert exact["pin"]==a and exact["layer"]==i==source["number"]
        assert exact["code"]["product_gram.py"]==code["product_gram.py"]
        ref=dict(code=code,clip=a,gram=b,layer=i)
        path=folder/f"interval-{i:02}.json.gz"
        if not args.make or path.exists():
            z,_=transport.load(path)
            assert z["inputs"]==ref
            if args.make:
                continue
            assert z["trials"].keys()==source["rows"].keys()
        checks=Counter()
        results={}
        for k,r in sorted(source["rows"].items(),key=lambda s:s[1]["pos"]):
            assert exact["data"][k]["pos"]==r["pos"]
            previous=None if args.make else z["trials"][k]
            tests=cases(r["lattice"],exact["data"][k],previous,poll,args.exact_only)
            results[k]=tests
            for entry in tests:
                v=entry["cert"]
                if v["lower"] is not None:
                    width=max(width,F(v["upper"])-F(v["lower"]))
                checks[v["resolved"]]+=1
                checks["loose"]+=int(not v["tight"])
        assert len(results)==7
        time=perf_counter()-t
        if args.make:
            obj=dict(inputs=ref,trials=results,seconds=time,peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            raw=(json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
            data=gzip.compress(raw,mtime=0,compresslevel=4)
            part=path.with_suffix(".part")
            with part.open("wb") as f:
                f.write(data)
            part.rename(path)
            print("receipt",path.name,sha256(data).hexdigest(),flush=True)
        total.update(checks)
        print("layer",i,dict(checks),"seconds",time,"max gap",float(width),flush=True)
    print("total",dict(total),"seconds",perf_counter()-START,"max gap",float(width),flush=True)


if __name__=="__main__":
    main()
