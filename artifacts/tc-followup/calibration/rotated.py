"""Generate or strictly replay spectral brackets for the sign-rotated format."""
from time import perf_counter
START=perf_counter()
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import argparse
import gzip
import json
import resource

import brackets as job
import rotation
import validated as valid

HERE=Path(__file__).resolve().parent
DEST="rotated"
FILES=["brackets.py","rotation.py","rotated.py","validated.py"]
T=job.transport
if not __debug__:
    raise RuntimeError("Assertions required")


def load(root,i):
    a,p=T.load(root/"clipping"/f"layer-{i:02}.json.gz")
    b,q=T.load(root/"lattice-gram"/f"gram-{i:02}.json.gz")
    code=T.files()
    code.update({k:sha256((HERE/k).read_bytes()).hexdigest() for k in FILES})
    assert b["pin"]==p and a["number"]==i==b["layer"]
    assert code["product_gram.py"]==b["code"]["product_gram.py"]
    assert a["rows"].keys()==b["data"].keys() and len(a["rows"])==7
    return a,b,dict(code=code,clip=p,gram=q,layer=i)


def price(meta,gram,case,mode,saved):
    assert set(["width","bits","sign_bits"]).issubset(case)
    assert case==rotation.screen(meta)
    ix=[64,4,case.get("word")]
    if not case["available"]:
        miss=dict(index=ix,cert=dict(eta=None,lower=None,upper=None,resolved="unavailable",tight=False))
        if mode!="make":
            assert miss==saved
        return miss
    start=perf_counter()
    if mode=="make":
        num,w=job.numerical(meta,case)
    else:
        valid.trial_schema(saved,case)
        num,w=saved["numeric"],saved["trial"]
        if mode=="replay":
            other,_=job.numerical(meta,case)
            job.check_estimate(num,other,w)
    t=perf_counter()
    z=job.verify(gram,case,w)
    end=perf_counter()
    if mode!="make":
        assert saved["cert"]==z
    return dict(index=ix,numeric=num,trial=w,cert=z,estimate_seconds=t-start,exact_seconds=end-t)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("mode",choices=("make","replay","exact"))
    ap.add_argument("start",type=int,nargs="?",default=0)
    ap.add_argument("end",type=int,nargs="?",default=24)
    x=ap.parse_args()
    assert 0<=x.start<x.end<=24
    try:
        from night_guard import poll
    except ImportError:
        if x.mode=="make":
            raise
        def poll():
            return None
    poll()
    folder=x.root/DEST
    if x.mode=="make":
        folder.mkdir(exist_ok=True)
    status=Counter()
    largest=0
    positions=set()
    for j in T.ORDER[x.start:x.end]:
        poll()
        start=perf_counter()
        a,b,info=load(x.root,j)
        path=folder/f"bound-{j:02}.json.gz"
        mode=x.mode
        if mode!="make" or path.exists():
            if mode=="make":
                mode="replay"
            prev,digest=T.load(path)
            assert prev["inputs"]==info
            assert prev["results"].keys()==a["rows"].keys() and prev["seconds"]>0 and prev["peak"]>0
        results={}
        for k,row in sorted(a["rows"].items(),key=lambda kv:kv[1]["pos"]):
            poll()
            g=b["data"][k]
            assert g["pos"]==row["pos"] and row["pos"] not in positions
            positions.add(row["pos"])
            meta=row["lattice"]
            job.bind(meta,g)
            case=rotation.screen(meta)
            trial=None
            if mode!="make":
                r=prev["results"][k]
                assert r["format"]==case and type(r["trial"]) is dict
                trial=r["trial"]
            out=price(meta,g,case,mode,trial)
            results[k]=dict(format=case,trial=out)
            z=out["cert"]
            status[z["resolved"]]+=1
            if z["lower"] is not None:
                largest=max(largest,F(z["upper"])-F(z["lower"]))
        if mode=="make":
            data=dict(inputs=info,results=results,seconds=perf_counter()-start,
                      peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            buf=gzip.compress((json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode(),
                              compresslevel=4,mtime=0)
            tmp=path.with_suffix(".part")
            with tmp.open("wb") as f:
                f.write(buf)
            tmp.rename(path)
            digest=sha256(buf).hexdigest()
        print(mode,j,digest,"seconds",perf_counter()-start,flush=True)
    if x.end-x.start==24:
        assert positions==set(range(168))
    print("checked",dict(status),"max gap",float(largest),"seconds",perf_counter()-START,flush=True)


if __name__=="__main__":
    main()
