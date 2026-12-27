"""Rational precheck for (14) and the sufficient quarter flag. No floating operations."""
from fractions import Fraction as F


def header(word):
    if type(word)!=int or not 0<=word<65536:
        raise ValueError("word must be a 16-bit index")
    return F(256+word%256,256)*F(2)**(word//256-128)


def screen(m,b,r,row2,col2,totals):
    if any(type(n)!=int or n<=0 for n in (m,b,r)) or r&(r-1):
        raise ValueError("positive dimensions and bit depth, power of two width required")
    if (len(totals)!=2 or any(type(z) not in (int,F) or z<0 for z in (row2,col2,*totals))
            or max(row2,col2)>max(totals)):
        raise ValueError("need nonnegative rational squared norms")
    n = 4*r*(m+64)
    level = 0
    while (1 << level) < n:
        level += 1
    g = min(F(1), F(347*level,250*r))
    w = F(m*m,9*((1 << b)-1)**4)*g*g*row2
    a = F(8,3*255*255)*g*col2
    volume = 16+r*(b*m+512)
    raw = 1024*m
    out = dict(bits=b,width=r,payload=volume,raw=raw,small=volume<raw,gamma2=str(g),
               binding="weight" if w>a else "activation")
    def passes(h):
        return F(2*m,9)*header(h)**2>=max(w,a)
    lo,hi = -1,65536
    while hi>lo+1:
        mid = (lo+hi)//2
        if passes(mid):
            hi = mid
        else:
            lo = mid
    if hi==65536:
        return dict(out,available=False)
    assert passes(hi) and (hi==0 or not passes(hi-1))
    s2 = F(2*m,9)*header(hi)**2
    mn,mx = sorted(map(F,totals))
    residual = mn-4*r*s2
    enough = bool(r>=64 and mn>0 and residual>=0 and residual**2 >=4096*s2*mx)
    return dict(out,available=True,word=hi,step=str(header(hi)),sigma2=str(s2),
                guaranteed=enough,constant_exceeds=residual<0)


def check(meta):
    scale = F(2)**meta["exponent"]
    result = [screen(meta["m"],b,r,meta["largest_row_sq"]*scale,
                     meta["largest_column_sq"]*scale,[t*scale for t in meta["frobenius_sq"]])
              for r in (64,256) for b in (4,6,8)]
    assert meta["tests"]==result
    return result


def test():
    z = F(65025,1<<19)+F(1,1<<90)
    a = screen(1<<39,8,64,z*z,z*z,[z*z,z*z])
    assert a["step"]=="257/256"
    b = screen(64,8,1,65536,65536,[131072]*2)
    assert b["step"]=="223/512" and not b["guaranteed"]
    c = screen(64,8,64,0,0,[0,0])
    assert c["word"]==0 and not c["guaranteed"] and c["constant_exceeds"]
    assert not screen(64,8,64,1<<410,1<<410,[1<<410]*2)["available"]
    for r in (0,3,31):
        try:
            screen(64,4,r,0,0,[0,0])
        except ValueError:
            continue
        raise AssertionError(r)


if __name__=="__main__":
    assert __debug__
    import gzip
    import json
    from pathlib import Path
    test()
    maps = []
    for f in sorted((Path(__file__).parent/"clipping").glob("layer-*.json.gz")):
        for row in json.loads(gzip.decompress(f.read_bytes()))["rows"].values():
            maps.append((row["pos"], check(row["lattice"])))
    assert sorted(i for i,_ in maps)==list(range(168))
    for g in range(6):
        vals = [z[g] for i,z in sorted(maps)]
        print(vals[0]["width"], vals[0]["bits"],
              *(sum(r.get(k,False) for r in vals) for k in
                ("available","small","guaranteed","constant_exceeds")))
    print("original flags agree on all 1,008 cases, four outside-domain cases and three widths tested")
