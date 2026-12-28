"""Guarded generation and separate replay of every fixed-header certificate."""
from time import perf_counter
START = perf_counter()
import argparse
import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import resource
from collections import Counter

import exact_screen as es
import interval as cert

HERE = Path(__file__).resolve().parent
ORDER = [0,12,*(i for i in range(24) if i not in (0,12))]
CODE = ["bracket_run.py","exact_screen.py","interval.py","product_gram.py"]
DEST = "brackets"


def load(p):
    b = p.read_bytes()
    return json.loads(gzip.decompress(b)),sha256(b).hexdigest()


def files():
    return {k:sha256((HERE/k).read_bytes()).hexdigest() for k in CODE}


def case_set(meta,gram,calculate,saved,poll):
    scale = F(2)**gram["powers"]
    assert meta["exponent"]==gram["powers"]
    assert cert.traces(cert.full(gram["numerators"],object))==meta["frobenius_sq"]
    assert scale>0 and len(meta["tests"])==6
    if not calculate:
        assert len(saved)==6
    trials = []
    for j,case in enumerate(es.check(meta)):
        poll()
        key = [case[k] for k in ("width","bits","word")]
        start = perf_counter()
        if calculate:
            num,trial = cert.estimate(meta,case)
            t1 = perf_counter()
            ok = cert.verify(gram,case,trial)
            t2 = perf_counter()
        else:
            prev = saved[j]
            assert prev["index"]==key
            trial,num = prev["trial"],prev["numeric"]
            ok = cert.verify(gram,case,trial,prev["cert"]["eta"])
            assert ok==prev["cert"]
            t1 = start
            t2 = perf_counter()
        if "samples" in meta and case["width"]==64:
            assert meta["samples"][j]["bits"]==case["bits"]
            e = meta["samples"][j]["expected"]
            assert abs(e-sum(num["equal"])/2)<1e-8*e
        trials.append(dict(index=key,numeric=num,trial=trial,cert=ok,
                           estimate_seconds=t1-start,exact_seconds=t2-t1))
    return trials


def loop(args,poll):
    total=Counter()
    max_gap=0
    code=files()
    for j in ORDER[args.begin:args.end]:
        poll()
        start = perf_counter()
        layer,pin = load(args.root/"clipping"/f"layer-{j:02}.json.gz")
        g,pg = load(args.root/"lattice-gram"/f"gram-{j:02}.json.gz")
        assert g["pin"]==pin and g["layer"]==j==layer["number"]
        assert g["code"]["product_gram.py"]==code["product_gram.py"]
        ref=dict(code=code,clip=pin,gram=pg,layer=j)
        path = args.root/DEST/f"interval-{j:02}.json.gz"
        if args.make and path.exists():
            z,_ = load(path)
            assert z["inputs"]==ref
            continue
        if not args.make:
            z,_ = load(path)
            assert z["inputs"]==ref
        out = {}
        results=Counter()
        keys = sorted(layer["rows"],key=lambda k:layer["rows"][k]["pos"])
        assert len(keys)==7
        for key in keys:
            data = g["data"][key]
            assert data["pos"]==layer["rows"][key]["pos"]
            target = layer["rows"][key]["lattice"]
            tests = case_set(target,data,args.make,None if args.make else z["trials"][key],poll)
            for test in tests:
                c = test["cert"]
                if c["lower"] is not None:
                    max_gap=max(max_gap,F(c["upper"])-F(c["lower"]))
                results[c["resolved"]]+=1
                results["loose"]+=int(not c["tight"])
            out[key]=tests
        elapsed=perf_counter()-start
        if args.make:
            z = dict(inputs=ref,trials=out,seconds=elapsed,peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            buf = (json.dumps(z,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
            p = path.with_suffix(".part")
            with p.open("wb") as f:
                f.write(gzip.compress(buf,mtime=0,compresslevel=4))
            p.rename(path)
        total.update(results)
        print("layer",j,dict(results),"max width",float(max_gap),"seconds",elapsed,flush=True)
    print("total",dict(total),"max width",float(max_gap),"seconds",perf_counter()-START,flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("begin",type=int,nargs="?",default=0)
    ap.add_argument("end",type=int,nargs="?",default=24)
    ap.add_argument("--make",action="store_true")
    args = ap.parse_args()
    if args.make:
        from night_guard import poll
        poll(force=True)
        (args.root/DEST).mkdir(exist_ok=True)
    else:
        try:
            from night_guard import poll
        except ImportError:
            def poll():
                return None
    assert 0<=args.begin<args.end<=24
    loop(args,poll)


if __name__=="__main__":
    assert __debug__
    main()
