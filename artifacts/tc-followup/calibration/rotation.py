"""Exact header selection for a paid common output rotation, width 64 only."""
from collections import Counter
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
from statistics import median
import gzip
import json

from exact_screen import header

ROOT=Path(__file__).resolve().parent
R=64
if not __debug__:
    raise RuntimeError("Assertions required")


def profile(m):
    if type(m) is not int or m<1:
        raise ValueError("positive row count required")
    u=min(F(1), F(347*(4*R*m-1).bit_length(),125*m))
    v=min(F(1), F(347*(4*R*64-1).bit_length(),250*R))
    p=F(m,12)
    first=F(1,8)/(1+F(225,4)/(p*u))
    refined=first<=F(1,16)
    if not refined:
        first=p*u/450
    second=v*F(8,3*255*255)
    return first,second,u,v,refined


def choose(m,col2,energy):
    if (len(energy)!=2 or any(type(x) not in (int,F) or x<0 for x in (*energy,col2))
            or not col2<=max(energy)<=32*col2):
        raise ValueError("inconsistent squared energy")
    a,b,u,v,mode=profile(m)
    x,y=a*a*max(energy),b*col2
    need=max(x,y)
    size=16+m+64*(4*m+512)
    record=dict(width=64,bits=4,payload=size,raw=1024*m,small=size<1024*m,
                sign_bits=m,coef2=str(a*a),u=str(u),v=str(v),refined=mode,
                binding="weight" if x>y else "activation")

    def scale(word):
        return F(2*m,9)*header(word)**2

    lo,hi=-1,65536
    while lo+1<hi:
        mid=(lo+hi)//2
        if scale(mid)>=need:
            hi=mid
        else:
            lo=mid
    if hi==65536:
        return dict(record,available=False)
    s2=scale(hi)
    assert s2>=need and (lo<0 or scale(lo)<need)
    t=min(energy)
    return dict(record,available=True,word=hi,step=str(header(hi)),sigma2=str(s2),
                guaranteed=t>0 and 4096*s2<=t,constant_exceeds=256*s2>t)


def screen(meta):
    scale=F(2)**meta["exponent"]
    return choose(meta["m"],scale*meta["largest_column_sq"],
                  [scale*x for x in meta["frobenius_sq"]])


def test():
    for m in (1,64,128,896,4864):
        assert choose(m,32,[1024,1024])["available"]
        assert not choose(m,0,[0,0])["guaranteed"]
        assert not choose(m,1,[0,1])["guaranteed"]
        assert not choose(m,1<<500,[1<<500]*2)["available"]
    v=choose(4864,1,[32,32])
    assert v["guaranteed"] and v["small"]
    assert not choose(4864,1,[1,32])["guaranteed"]
    assert not choose(32,1,[1,1])["small"]
    for args in [(0,1,[1,1]),(64,2,[1,1]),(128,1,[0,33])]:
        try:
            choose(*args)
        except ValueError:
            continue
        raise AssertionError(args)


def main():
    test()
    stats={}
    for path in sorted((ROOT/"clipping").glob("layer-*.json.gz")):
        a=json.loads(gzip.decompress(path.read_bytes()))
        for k,r in a["rows"].items():
            z=r["lattice"]
            entry=screen(z)
            entry.update(layer=a["number"],name=k,
                         energy_ratio=sqrt(max(z["frobenius_sq"])/min(z["frobenius_sq"])))
            if entry["available"]:
                e=F(min(z["frobenius_sq"]))*F(2)**z["exponent"]
                x=F(entry["sigma2"])/e
                entry["sufficient_upper"]=16*sqrt(x) if 64*x<=1 else 1+64*float(x)
                entry["relative_step"]=sqrt(F(entry["sigma2"])/F(z["tests"][0]["sigma2"]))
            assert r["pos"] not in stats
            stats[r["pos"]]=entry
    assert sorted(stats)==list(range(168))
    print("width=64, W4A8 plus output signs")
    for title,scope in [("development",range(14)),("comparison",range(14,168)),("all",range(168))]:
        a=[stats[j] for j in scope]
        print(title,len(a),*[sum(x.get(k,False) for x in a) for k in
              ("available","small","guaranteed","constant_exceeds")],dict(Counter(x["binding"] for x in a)))
    for k in ("energy_ratio","sufficient_upper","relative_step"):
        values=[(x[k],i) for i,x in stats.items() if k in x]
        print(k,"min, median, max, worst ID",min(values)[0],median(v for v,i in values),*max(values))
    print("bits incl signs + header, sign bits and raw",
          *[sum(x[k] for x in stats.values()) for k in ("payload","sign_bits","raw")])
    for i,v in sorted(stats.items()):
        if not v.get("guaranteed",False):
            print("insufficient",i,v["name"],v.get("sufficient_upper"))
    for m in (128,896,4864):
        a,b,u,v,_=profile(m)
        print(m,"coefficients",str(a),str(b),"ceilings",str(u),str(v))


if __name__=="__main__":
    main()
