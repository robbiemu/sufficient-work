"""Aggregate strict replay inputs and rational verdicts, without spectral recomputation.

For validation of each saved interval use validated.py separately. This census
reads seven maps at a time and never reruns the search or original products.
"""
import argparse
from collections import Counter,defaultdict
from fractions import Fraction as F
import json
from math import isclose
from pathlib import Path
from statistics import median
from validated import read,transport


def range3(v):
    return list(map(float,[min(v),median(v),max(v)])) if v else []


def results(g):
    valid=[x for x in g if x["available"]]
    f=[x for x in valid if x["verdict"]=="yes"]
    n=[x for x in valid if x["verdict"]=="no"]
    nearest=[]
    for trial in (f,n):
        if trial:
            r=min(trial,key=lambda x:abs(x["relative"]-.25))
            nearest.append([r["i"],r["verdict"],r["low"],r["high"]])
    return dict(n=len(g),available=len(valid),small=sum(x["small"] for x in g),
                admitted_quarter=sum(x.get("screen",False) for x in valid),
                impossible_constant=sum(x.get("constant",False) for x in valid),
                count=dict(Counter(x["verdict"] for x in g)),
                binding=dict(Counter(x["binding"] for x in g)),
                payload=sum(x["bits"] for x in g),raw=sum(x["raw"] for x in g),
                small_yes=sum(x["small"] for x in f),
                width_max=max((x["gap"] for x in valid),default=None),
                relative=range3([x["relative"] for x in valid]),
                price=range3([x["price"] for x in valid]),
                endpoints=sum(x["price"] in (0,1) for x in valid),
                rank=range3([x["rank"] for x in valid]),
                equal_price_loss=range3([x["equal_price_loss"] for x in valid]),
                equal_both=sum(x["equal_relative"]<=.25 for x in valid),
                equal_relative=range3([x["equal_relative"] for x in valid]),near=nearest)


def census(root):
    clock=Counter()
    cases={}
    inputs={}
    samples=[]
    grams=[]
    init=[]
    choices=defaultdict(list)
    for j in transport.ORDER:
        data,b,v,pin=read(root,j)
        inputs[str(j)]=dict(pin=pin,**v["inputs"])
        clock["gram_elapsed"]+=b["seconds"]
        clock["gram_read"]+=b["read"]
        clock["make"]+=v["seconds"]
        init.append(b["setup"])
        for k,r in data["rows"].items():
            exact=b["data"][k]
            for field in ("product","gram"):
                clock[field]+=exact[field]
            grams.append(exact["delta"])
            clock["screen_and_samples"]+=r["lattice_seconds"]
            meta=r["lattice"]
            assert ("samples" in meta)==(j in (0,12))
            m,d=r["shape"]
            i=r["pos"]
            assert m==meta["m"] and i not in cases
            cases[i]={}
            scale=F(2)**meta["exponent"]
            energies=[float(t*scale) for t in meta["frobenius_sq"]]
            assert min(energies)>0
            if j in (0,12):
                assert len(meta["samples"])==3
                samples.extend(meta["samples"])
            for a,c in zip(meta["tests"],v["trials"][k],strict=True):
                bits,width=a["bits"],a["width"]
                key=f"{width}/{bits}"
                assert key not in cases[i]
                assert a["payload"]==16+width*(bits*m+512) and a["raw"]==m*1024
                r0=dict(i=i,layer=j,name=k,shape=[m,d],bits=a["payload"],small=a["small"],
                        raw=a["raw"],binding=a["binding"],available=a["available"],
                        word=a.get("word"),verdict=c["cert"]["resolved"])
                cases[i][key]=r0
                if not a["available"]:
                    assert r0["verdict"]=="unavailable"
                    continue
                clock["estimate"]+=c["estimate_seconds"]
                clock["exact"]+=c["exact_seconds"]
                z=c["cert"]
                low,high=F(z["lower"]),F(z["upper"])
                assert 0<=low<=high and z["tight"]==(high-low<=F(1,100000))
                assert r0["verdict"]==("yes" if 4*high<=1 else "no" if 4*low>1 else "unknown")
                assert not a["guaranteed"] or 4*low<=1
                assert not a["constant_exceeds"] or 4*low>1
                num=c["numeric"]
                eq=max(y/t for y,t in zip(num["equal"],energies,strict=True))
                p=num["price"]/(1<<42)
                u=(p*num["losses"][0]+(1-p)*num["losses"][1])/(p*energies[0]+(1-p)*energies[1])
                assert isclose(u,num["relative"],rel_tol=1e-10,abs_tol=1e-14)
                assert float(low)-1e-10<=u<=float(high)+1e-10
                r0.update(screen=a["guaranteed"],constant=a["constant_exceeds"],tight=z["tight"],
                          low=float(low),high=float(high),gap=float(high-low),
                          relative=num["relative"],equal_relative=eq,price=p,rank=num["rank"],
                          equal_price_loss=sum(num["equal"])/2)
                if z["resolved"]=="yes":
                    choices[i].append((a["payload"],key))
    assert sorted(cases)==list(range(168)) and len(samples)==42
    selected={i:min(z) for i,z in choices.items() if z}
    for subset in ("all","development","comparison"):
        start,end={"all":(0,168),"development":(0,14),"comparison":(14,168)}[subset]
        if subset=="all":
            summaries={}
        summaries[subset]={k:results([cases[i][k] for i in range(start,end)]) for k in cases[0]}
    size=sum(v for v,k in selected.values())
    raw=sum(cases[i][k]["raw"] for i,(v,k) in selected.items())
    detail=dict(n=len(samples),valid=sum(x["valid"] for x in samples),
                attempts=dict(Counter(len(x["attempts"]) for x in samples)),
                largest_identity_error=max(x["error"] for x in samples),
                active=range3([x["positive"] for x in samples]))
    return dict(groups=summaries,detail=detail,inputs=inputs,clocks=dict(clock),
                gram_setups=sorted(set(init)),max_discrepancy=max(grams),
                selection=dict(n=len(selected),counts=dict(Counter(k for v,k in selected.values())),
                    payload=size,raw=raw,small=sum(v<cases[i][k]["raw"] for i,(v,k) in selected.items())),
                cases=cases)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("out",type=Path)
    a=ap.parse_args()
    z=census(a.root)
    data=(json.dumps(z,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
    if a.out.exists():
        assert a.out.read_bytes()==data
    else:
        with a.out.open("xb") as h:
            h.write(data)
    for k,r in z["groups"]["all"].items():
        print(k,r["admitted_quarter"],r["count"],r["equal_both"],r["small_yes"],
              r["relative"],r["width_max"],r["near"])
    for k in ("clocks","detail","selection","gram_setups","max_discrepancy"):
        print(k,z[k])


if __name__=="__main__":
    main()
