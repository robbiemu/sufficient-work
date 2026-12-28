"""Paid signs on concrete real Hadamards. Exact one-state screen."""
from functools import lru_cache
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from statistics import median
import finite_shifts as fs

ROOT = Path(__file__).resolve().parent
TABLE = {128:(128,None),896:(32,13),4864:(64,37)}
if not __debug__:
    raise RuntimeError("Require assertions")


def paley(q):
    """Explicit integer matrix. The product check is part of the specification."""
    if q not in (13,37):
        raise ValueError("unsupported order")
    squares = {j*j%q for j in range(1,q)}
    def entry(i,j):
        if i==j:
            return 0
        if min(i,j)==0 or (i-j)%q in squares:
            return 1
        return -1
    Z = [[entry(i,j) for j in range(q+1)] for i in range(q+1)]
    v = [[z+int(i==j) for j,z in enumerate(row)] for i,row in enumerate(Z)]
    w = [[z-int(i==j) for j,z in enumerate(row)] for i,row in enumerate(Z)]
    h = [a+b for a,b in zip(v,w)]+[b+[-x for x in a] for a,b in zip(v,w)]
    L = 2*(q+1)
    assert len(h)==L and all(len(row)==L and all(x in (-1,1) for x in row) for row in h)
    for i,row in enumerate(h):
        assert all(sum(x*y for x,y in zip(row,col))==L*int(i==j) for j,col in enumerate(h))
    return h


def tail(x):
    """Upper bound on the two-sided tail by cubic comparison, normalized variance one."""
    if type(x) is not F or x<3:
        raise ValueError("rational x>=3 required")
    c = x-3/x
    z = c*c/2
    term = acc = F(1)
    for j in range(1,65):
        term *= z/j
        acc += term
    # sqrt(2*pi) > 5/2 and exp(c^2/2) >= acc.
    return F(24,5)/(acc*c**4*(x-c)**3)


@lru_cache(None)
def level(m):
    if m not in TABLE:
        raise ValueError("no preinstalled transform")
    first = min(F(1),F(347*(4*64*m-1).bit_length(),250*m))
    low,high = 299,601
    while low+1<high:
        z = (low+high)//2
        if 64*m*tail(F(z,100))<=F(9,10):
            high = z
        else:
            low = z
    x = F(high,100)
    assert high<=600 and 64*m*tail(x)<=F(9,10)
    assert low<300 or 64*m*tail(F(low,100))>F(9,10)
    return first,min(first,x*x/m),x


def screen(meta,method):
    m = meta["m"]
    if method not in ("flat","cubic"):
        raise ValueError("bad screen")
    u = level(m)[int(method=="cubic")]
    p = F(m,4)
    a = p*u
    alpha = a/(8*(49+a)) if a<=49 else a/(8*49)
    scale = F(2)**meta["exponent"]
    w = alpha**2*scale*max(meta["frobenius_sq"])
    v = fs.profile(m)[3]
    y = 8*v*scale*meta["largest_column_sq"]/254**2
    need = max(w,y)

    def sigma2(word):
        return F(2*m)*fs.header(word)**2

    i,j = -1,65536
    while i+1<j:
        z = (i+j)//2
        if sigma2(z)>=need:
            j = z
        else:
            i = z
    count = 16+m+64*(4*m+512)
    out = dict(width=64,bits=4,payload=count,raw=1024*m,small=count<1024*m,
               sign_bits=m,method=method,states=1,shift_bits=0,W="7",V="127",a="3",
               binding="weight" if w>y else "activation",u=str(u),alpha=str(alpha))
    if j==65536:
        return dict(out,available=False)
    s2 = sigma2(j)
    assert s2>=need and (i<0 or sigma2(i)<need)
    t = min(meta["frobenius_sq"])*scale
    return dict(out,available=True,word=j,step=str(fs.header(j)),sigma2=str(s2),
                guaranteed=t>0 and 4096*s2<=t,constant_exceeds=256*s2>t)


def main():
    for m,(r,q) in TABLE.items():
        h = [[1]] if q is None else paley(q)
        assert m==r*len(h) and r&(r-1)==0
        u,s,x = level(m)
        print("height",m,"shape",r,len(h),"levels",u,s,"x",x,
              "failure upper",float(64*m*tail(x)))
        for method in ("flat","cubic"):
            zero = dict(m=m,exponent=0,frobenius_sq=[0,0],largest_column_sq=0)
            assert screen(zero,method)["constant_exceeds"]
            out = dict(zero,exponent=400,frobenius_sq=[1,1],largest_column_sq=1)
            assert not screen(out,method)["available"]
    for method in ("flat","cubic"):
        rows = {}
        for f in sorted((ROOT/"clipping").glob("layer-*.json.gz")):
            data = json.loads(gzip.decompress(f.read_bytes()))
            for r in data["rows"].values():
                v = r["lattice"]
                n = r["pos"]
                a = screen(v,method)
                assert n not in rows
                e = F(2)**v["exponent"]*min(v["frobenius_sq"])
                if a["available"] and e>0:
                    a["limit"] = float(16*(F(a["sigma2"])/e)**.5)
                rows[n] = a
        assert sorted(rows)==list(range(168))
        for tag,i,j in (("all",0,168),("development",0,14),("comparison",14,168)):
            l = [rows[k] for k in range(i,j)]
            rates = [c["limit"] for c in l if "limit" in c]
            print(method,tag,len(l),*[sum(x.get(k,False) for x in l) for k in
                  ("available","small","guaranteed","constant_exceeds","payload","raw")],
                  min(rates),median(rates),max(rates))
        print("insufficient",sorted(n for n,x in rows.items() if not x.get("guaranteed",False)))


if __name__=="__main__":
    main()
