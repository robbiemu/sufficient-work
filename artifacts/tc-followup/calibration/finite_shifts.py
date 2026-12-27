"""Exact norm and field checks for (24) to (27). No NumPy needed."""
from collections import Counter
from fractions import Fraction as F
import gzip
import json
import math
from pathlib import Path
from statistics import median
from exact_screen import header
from rotation import profile

ROOT = Path(__file__).resolve().parent
FEES = {4:16,1:0,2:14,8:18,64:24}
if not __debug__:
    raise RuntimeError("Assertions required")


def box(L,N):
    return F(L-1,2)-F(1,2*N)


def condition(m,N):
    if type(m) is not int or m<=0 or type(N) is not int or N not in FEES:
        raise ValueError("invalid dimensions or number of states")
    _,_,u,v,_ = profile(m)
    a = 1+F(2,N*N)
    W,V = box(16,N),box(256,N)
    p = F(m,12)*a
    q0 = F(8,3)*a
    alpha = 1/(8*(1+W**2/(p*u)))
    refined = alpha<=F(1,16)
    if not refined:
        alpha = p*u/(8*W**2)
    return a,W,V,p*q0,alpha**2,v*q0/(4*V**2),refined


def choose(m,col2,energies,N):
    if (len(energies)!=2 or any(type(v) not in (int,F) or v<0 for v in (*energies,col2))
            or not col2<=max(energies)<=32*col2):
        raise ValueError("inconsistent energy")
    a,W,V,s02,w2,c2,mode = condition(m,N)
    need_w = w2*max(energies)
    need_x = c2*col2
    need = max(need_w,need_x)
    bits = 16+m+64*(4*m+512)+FEES[N]
    out = dict(states=N,shift_bits=FEES[N],width=64,bits=4,payload=bits,sign_bits=m,
               raw=m*1024,small=bits<1024*m,a=str(a),W=str(W),V=str(V),refined=mode,
               binding="weight" if need_w>need_x else "activation")

    def value(h):
        return s02*header(h)**2

    lo,hi = -1,65536
    while lo+1<hi:
        mid = (lo+hi)//2
        if value(mid)>=need:
            hi = mid
        else:
            lo = mid
    if hi==65536:
        return dict(out,available=False)
    z = value(hi)
    assert z>=need and (hi==0 or value(hi-1)<need)
    e = min(energies)
    return dict(out,available=True,word=hi,step=str(header(hi)),sigma2=str(z),
                guaranteed=e>0 and 4096*z<=e,constant_exceeds=256*z>e)


def screen(meta,N=4):
    scale = F(2)**meta["exponent"]
    return choose(meta["m"],scale*meta["largest_column_sq"],
                  [scale*v for v in meta["frobenius_sq"]],N)


def concrete(x,L,N):
    """Enumerate a small scalar reconstruction law with exact probabilities."""
    if type(x) not in (int,F) or type(N) is not int or N<1 or type(L) is not int or L<4 or L%2:
        raise ValueError("expected rational center, even alphabet and positive state count")
    if abs(x)>box(L,N):
        raise ValueError("center outside certified range")
    M = F(L-1,2)
    y = N*(x+M)
    j = math.floor(y+F(1,2))
    f = y-j
    ans = Counter()
    for i in (-1,0,1):
        p = (f+F(i,2))**2/2 if i else F(3,4)-f**2
        if p==0:
            continue
        K = j+i
        assert p>0 and 0<=K<=N*(L-1)
        for h in range(N):
            c = (K+N-1-h)//N
            val = -M+c+F(2*h+1-N,2*N)
            assert 0<=c<L and abs(val+M-F(K,N))<F(1,2)
            ans[val] += p/N
    assert sum(ans.values())==1 and sum(v*p for v,p in ans.items())==x
    assert sum((v-x)**2*p for v,p in ans.items())==F(N*N+2,12*N*N)
    return ans


def tests():
    for N in (*FEES,3,5):
        for L in (4,16,256):
            H = box(L,N)
            for x in (H,-H,0,F(1,7),H-F(1,1000),-H+F(1,1000)):
                concrete(x,L,N)
            try:
                concrete(H+F(1,1000),L,N)
            except ValueError:
                pass
            else:
                raise AssertionError()
    for N in FEES:
        assert choose(128,0,[0,0],N)["constant_exceeds"]
        assert not choose(128,1<<300,[1<<300]*2,N)["available"]
        assert choose(896,1,[32,32],N)["small"]
        assert not choose(16,1,[32,32],N)["small"]
    print("126 exact scalar laws, 21 outside cases and 20 header checks passed")


def census():
    totals = {N:{} for N in FEES}
    for path in sorted((ROOT/"clipping").glob("layer-*.json.gz")):
        source = json.loads(gzip.decompress(path.read_bytes()))
        for row in source["rows"].values():
            m = row["lattice"]
            for N,group in totals.items():
                z = screen(m,N)
                i = row["pos"]
                assert i not in group
                if z["available"]:
                    E = min(m["frobenius_sq"])*F(2)**m["exponent"]
                    assert E>0
                    u = F(z["sigma2"])/E
                    z["bound"] = 16*math.sqrt(u) if 64*u<=1 else 1+64*float(u)
                group[i] = z
    for g in totals.values():
        assert sorted(g)==list(range(168))
    return totals


def main():
    tests()
    for N,g in census().items():
        print("N",N,"bits per map for shifts",FEES[N])
        for tag,a,b in (("development",0,14),("comparison",14,168),("all",0,168)):
            l = [g[j] for j in range(a,b)]
            flags = [sum(x.get(k,False) for x in l) for k in
                     ("available","small","guaranteed","constant_exceeds")]
            ok = [x["bound"] for x in l if x["available"]]
            sizes = [sum(x[k] for x in l) for k in ("payload","raw")]
            print(tag,len(l),*flags,*sizes,*([min(ok),median(ok),max(ok)] if ok else []))
        print("bindings",dict(Counter(x["binding"] for x in g.values())))
        bad = sorted(i for i,x in g.items() if not x.get("guaranteed",False))
        print("failed positions",bad if len(bad)<168 else "all")
        for m in (128,896,4864):
            print("thresholds",m,*map(str,condition(m,N)))


if __name__=="__main__":
    main()
