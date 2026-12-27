"""Fixed-header one-state price generation and strict read-only replay."""
from time import perf_counter
START = perf_counter()
from collections import Counter
import argparse
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource

import finite_prices as prior
import native
from rotated import load,T,job

HERE = Path(__file__).resolve().parent
FILES = [*prior.FILES,"native.py","native_prices.py"]
KEYS = ("flat","cubic")
if not __debug__:
    raise RuntimeError("Assertions required")


def read(root,j,mode):
    a,b,info = load(root,j)
    info["code"].update({k:sha256((HERE/k).read_bytes()).hexdigest() for k in FILES})
    path = root/"native-prices"/f"native-{j:02}.json.gz"
    if mode=="make" and path.exists():
        mode = "replay"
    old = digest = None
    if mode!="make":
        old,digest = T.load(path)
        assert old["inputs"]==info
        assert old["results"].keys()==a["rows"].keys() and old["seconds"]>0 and old["peak"]>0
        assert all(set(v)==set(KEYS) for v in old["results"].values())
    return a,b,info,path,mode,old,digest


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("mode",choices=("make","replay","exact"))
    ap.add_argument("start",type=int,nargs="?",default=0)
    ap.add_argument("end",type=int,nargs="?",default=24)
    args = ap.parse_args()
    assert 0<=args.start<args.end<=24
    try:
        from night_guard import poll
    except ImportError:
        if args.mode=="make":
            raise
        def poll():
            return None
    poll()
    if args.mode=="make":
        (args.root/"native-prices").mkdir(exist_ok=True)
    status = {k:Counter() for k in KEYS}
    gap = 0
    positions = set()
    for j in T.ORDER[args.start:args.end]:
        poll()
        start = perf_counter()
        a,b,info,path,mode,old,digest = read(args.root,j,args.mode)
        results = {}
        for k,row in sorted(a["rows"].items(),key=lambda v:v[1]["pos"]):
            poll()
            gram = b["data"][k]
            assert gram["pos"]==row["pos"] and row["pos"] not in positions
            positions.add(row["pos"])
            meta = row["lattice"]
            job.bind(meta,gram)
            d = job.cert.full(gram["numerators"],object).diagonal()
            assert max(d)==meta["largest_column_sq"]
            trials = {}
            for label in KEYS:
                case = native.screen(meta,label)
                saved = None if old is None else old["results"][k][label]
                out = prior.charge(meta,gram,case,mode,saved)
                trials[label] = out
                cert = out["trial"]["cert"]
                status[label][cert["resolved"]] += 1
                gap = max(gap,F(cert["upper"])-F(cert["lower"]))
            results[k] = trials
        if mode=="make":
            data = dict(inputs=info,results=results,seconds=perf_counter()-start,
                        peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            raw = gzip.compress((json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode(),
                                compresslevel=4,mtime=0)
            tmp = path.with_suffix(".part")
            with tmp.open("wb") as f:
                f.write(raw)
            tmp.rename(path)
            digest = sha256(raw).hexdigest()
        print(mode,j,digest,"seconds",perf_counter()-start,flush=True)
    if args.end-args.start==24:
        assert positions==set(range(168))
    print("checked",status,"max gap",float(gap),"time",perf_counter()-START,flush=True)


if __name__=="__main__":
    main()
