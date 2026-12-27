"""Paid state laws at fixed headers, with an optional subspace certificate for N=1."""
from time import perf_counter
START = perf_counter()
import argparse
from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import resource
import numpy as np

import finite_shifts as shifts
import rotated
from rotated import job,valid,T

if not __debug__:
    raise RuntimeError("Assertions required")
HERE = Path(__file__).resolve().parent
FILES = ["finite_shifts.py","finite_prices.py"]
DEST = "finite-prices"
KEYS = ("4","1","2","space")


def upper_root(x):
    assert type(x) is F and x>=0
    b = 1<<96
    i = isqrt(x.numerator*b*b//x.denominator)
    c = F(i,b)
    if c*c!=x:
        c += F(1,b)
    assert c*c>=x and (i==0 or (c-F(1,b))**2<x)
    return c


def require(meta,env):
    m = meta["m"]
    a,W,V,s02,_,c2,_ = shifts.condition(m,1)
    scale = F(2)**meta["exponent"]
    energy = [e*scale for e in meta["frobenius_sq"]]
    c = scale*meta["largest_column_sq"]
    P = 64*W**2/(F(m,12)*a*shifts.profile(m)[2])
    U = F(env["bound"])
    z = max(min(j*max(energy),U**2)/(j+P)**2 for j in range(1,65))
    need = max(z,c*c2)

    def passes(h):
        return s02*shifts.header(h)**2>=need

    lo,hi = -1,65536
    while lo+1<hi:
        k = (lo+hi)//2
        if passes(k):
            hi = k
        else:
            lo = k
    base = shifts.screen(meta,1)
    assert hi<=base["word"]
    assert passes(hi) and (hi==0 or not passes(hi-1))
    s2 = s02*shifts.header(hi)**2
    return dict(base,binding="weight" if z>c*c2 else "activation",
                word=hi,step=str(shifts.header(hi)),sigma2=str(s2),
                guaranteed=min(energy)>0 and 4096*s2<=min(energy),
                constant_exceeds=256*s2>min(energy))


def envelope(gram,proposal):
    """Quadratic forms on exact coordinates, with no spectral assumptions on the trial."""
    G = job.cert.full(gram["numerators"],object)
    assert all(type(v)==int for v in G.flat)
    g = F(2)**gram["powers"]
    i,flat = proposal["Q"]
    j,data = proposal["X"]
    r = len(flat)//64
    assert all(type(v)==int for v in [i,j,*flat,*data])
    assert i+j>=0 and len(flat)==len(data)==64*r and r<=64
    q = np.array(flat,dtype=object).reshape(64,r)
    y = np.array(data,dtype=object).reshape(r,64)
    R = np.eye(64,dtype=object)*(1<<(i+j))
    if r:
        R -= q@y
    A = g*F(2)**(-2*i)*sum((q*(G@q)).flat) if r else F(0)
    B = [F(2)**(-2*j)*sum((v*v).flat) for v in (y[:,:32],y[:,32:])]
    H = [g*F(2)**(-2*(i+j))*n for n in job.cert.traces(R.T@(G@R))]
    assert min(A,*B,*H)>=0
    U = upper_root(A*max(B))+8*upper_root(max(H))
    return dict(left=str(A),right=list(map(str,B)),residual=list(map(str,H)),bound=str(U))


def data(root,i):
    src,gram,info = rotated.load(root,i)
    seed,pin = T.load(root/"rotated"/f"bound-{i:02}.json.gz")
    assert seed["inputs"]==info and seed["results"].keys()==src["rows"].keys()
    out = dict(info,seed=pin)
    out["code"].update({k:sha256((HERE/k).read_bytes()).hexdigest() for k in FILES})
    return src,gram,seed,out


def charge(meta,gram,case,mode,previous):
    assert case["available"]
    t = perf_counter()
    if mode=="make":
        num,w = job.numerical(meta,case)
    else:
        assert previous["format"]==case
        saved = previous["trial"]
        valid.trial_schema(saved,case)
        num,w = saved["numeric"],saved["trial"]
        if mode=="replay":
            other,_ = job.numerical(meta,case)
            job.check_estimate(num,other,w)
    u = perf_counter()
    cert = job.verify(gram,case,w)
    if mode!="make":
        assert cert==saved["cert"]
        return previous
    trial = dict(index=[64,4,case["word"]],cert=cert,numeric=num,trial=w,
                 estimate_seconds=u-t,exact_seconds=perf_counter()-u)
    valid.trial_schema(trial,case)
    return dict(format=case,trial=trial)


def check_layer(root,j,mode,poll,positions):
    start = perf_counter()
    src,gram,seed,info = data(root,j)
    path = root/DEST/f"finite-{j:02}.json.gz"
    if mode=="make" and path.exists():
        mode = "replay"
    if mode!="make":
        old,digest = T.load(path)
        assert old["inputs"]==info and old["results"].keys()==src["rows"].keys()
        assert old["seconds"]>0 and old["peak"]>0
    results = {}
    for k,row in sorted(src["rows"].items(),key=lambda item:item[1]["pos"]):
        poll()
        meta = row["lattice"]
        g = gram["data"][k]
        assert g["pos"]==row["pos"] and row["pos"] not in positions
        positions.add(row["pos"])
        job.bind(meta,g)
        stored = old["results"][k] if mode!="make" else None
        if stored is not None:
            assert set(stored["cases"])==set(KEYS)
        cases = {}
        for key in KEYS[:3]:
            case = shifts.screen(meta,int(key))
            cases[key] = charge(meta,g,case,mode,None if stored is None else stored["cases"][key])
        t = perf_counter()
        prior = seed["results"][k]
        assert prior["format"]==rotated.rotation.screen(meta)
        valid.trial_schema(prior["trial"],prior["format"])
        env = envelope(g,prior["trial"]["trial"])
        alt = require(meta,env)
        same = cases["1"]["format"]==alt
        t1 = perf_counter()
        if stored is not None:
            assert stored["envelope"]==env and stored["same"] is same and stored["setup"]>=0
        if same:
            cases["space"] = {"use":"1"}
            if stored is not None:
                assert stored["cases"]["space"]==cases["space"]
        else:
            cases["space"] = charge(meta,g,alt,mode,None if stored is None else stored["cases"]["space"])
        results[k] = dict(cases=cases,envelope=env,same=same,setup=t1-t)
    if mode=="make":
        z = dict(inputs=info,results=results,seconds=perf_counter()-start,
                 peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        raw = gzip.compress((json.dumps(z,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode(),
                            compresslevel=4,mtime=0)
        temp = path.with_suffix(".part")
        with temp.open("wb") as h:
            h.write(raw)
        temp.rename(path)
        digest = sha256(raw).hexdigest()
    print(mode,j,digest,"seconds",perf_counter()-start,flush=True)
    return results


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
        (args.root/DEST).mkdir(exist_ok=True)
    status = {k:Counter() for k in KEYS}
    gap = 0
    changed = 0
    positions = set()
    for j in T.ORDER[args.start:args.end]:
        poll()
        layer = check_layer(args.root,j,args.mode,poll,positions)
        for v in layer.values():
            changed += int(not v["same"])
            for k in KEYS:
                x = v["cases"][k if k!="space" or not v["same"] else "1"]["trial"]["cert"]
                status[k][x["resolved"]] += 1
                gap = max(gap,F(x["upper"])-F(x["lower"]))
    if args.end-args.start==24:
        assert positions==set(range(168))
    print("checked",status,"max gap",float(gap),"changed",changed,"time",perf_counter()-START,flush=True)


if __name__=="__main__":
    main()
