"""Minimum fixed libraries on two frozen cost summaries, with exact certificates."""
from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import argparse
import gzip
import json

HERE = Path(__file__).resolve().parent
DATA = HERE.parent/"frontier"
SIZE = {"separate":195_271_680, "fused":191_133_696}
UNIT = 1 << 160
ALLOWANCES = ("0","0.01","0.1","1","10")


def rows(name):
    meta = json.loads((DATA/"receipts"/(name+".json")).read_bytes())["result"]
    raw = gzip.decompress((DATA/"tables"/(name+".txt.gz")).read_bytes())
    assert sha256(raw).hexdigest() == meta["curve_sha256"] and F(meta["unit"]) == F(1,UNIT)
    ps = [(int(b),int(a),int(t,16)) for b,a,t in (r.split() for r in raw.splitlines())]
    assert len(ps) == meta["points"] and all(x<u and y>v for (x,y,_),(u,v,_) in zip(ps,ps[1:]))
    assert len(hull(ps)) == meta["hull_points"]
    return ps


def hull(ps):
    ids = []
    for i,(x,y,_) in enumerate(ps):
        while len(ids)>1:
            a,b,_ = ps[ids[-2]]
            c,d,_ = ps[ids[-1]]
            if (c-a)*(y-d) > (d-b)*(x-c):
                break
            ids.pop()
        ids.append(i)
    return ids


def hard(ps, error):
    ids = []
    for i,(_,y,_) in enumerate(ps):
        if not ids or ps[ids[-1]][1]-y > error:
            ids.append(i)
    return ids


def interval(ps, hs, i, err):
    """All nonnegative prices at which row i is within err of optimal."""
    b,a,_ = ps[i]
    c = a-err
    # On either side the secant slopes to (b,c) attain their extremum
    # where the sequence of secant slopes changes direction.
    def lower(j):
        x,y,_ = ps[hs[j]]
        return c-y,x-b
    def upper(j):
        x,y,_ = ps[hs[j]]
        return y-c,b-x
    def extreme(fn,l,r,maximize):
        while l<r:
            m = (l+r)//2
            x,y = fn(m)
            u,v = fn(m+1)
            if (x*v < u*y) == maximize:
                l = m+1
            else:
                r = m
        return fn(l)
    p = bisect_right(hs,i)
    q = bisect_left(hs,i)
    z = extreme(lower,p,len(hs)-1,True) if p<len(hs) else (0,1)
    z = max(z[0],0),z[1]
    if not q:
        return F(*z),None
    t = extreme(upper,0,q-1,False)
    if z[0]*t[1] <= t[0]*z[1]:
        return F(*z),F(*t)
    return None


def cover(ps,err,vertices=False):
    hs = hull(ps)
    choices = hs if vertices else range(len(ps))
    parts = []
    for i in choices:
        ab = interval(ps,hs,i,err)
        if ab is not None:
            parts.append((ab[0],i,ab[1]))
    parts.sort()
    ids, probes = [], []
    j, t = 0, F(0)
    while True:
        right,idx = t,None
        while j<len(parts) and parts[j][0]<=t:
            _,i,z = parts[j]
            j += 1
            if z is None or (right is not None and z>right):
                right,idx = z,i
        assert idx is not None
        # An interval covering this witness has to start no later than t.
        after = (parts[j][0]+t)/2 if j<len(parts) else t+1
        probes.append(after if ids else F(0))
        ids.append(idx)
        if right is None:
            break
        assert j<len(parts) and parts[j][0]>t and right>t
        t = right
    assert len(probes)==len(ids) and all(p<q for p,q in zip(probes,probes[1:]))
    for lo,i,hi in parts:
        m = bisect_left(probes,lo)
        assert m+1>=len(probes) or (hi is not None and hi<probes[m+1])
    return sorted(ids), probes


def verify(ps,ids,err,is_hard):
    assert ids[0]==0 and ids==sorted(set(ids))
    picked = [ps[i] for i in ids]
    if is_hard:
        for j,(x,y,_) in enumerate(ps):
            i = ids[bisect_right(ids,j)-1]
            assert ps[i][1]-y<=err
        assert all(ps[i][1]-ps[j][1]>err for i,j in zip(ids,ids[1:]))
    else:
        assert hull(picked)==list(range(len(ids)))
        for x,y,_ in ps:
            j = bisect_right(picked,(x,ps[0][1]+1))-1
            a,b,_ = picked[j]
            assert j>=0 and a<=x
            if j+1==len(ids):
                assert b<=y+err
            else:
                u,v,_ = picked[j+1]
                assert (b-y-err)*(u-a)<=(b-v)*(x-a)


def scaled(ps,allow):
    err = F(allow)*UNIT
    return [(x,y*err.denominator,t) for x,y,t in ps],err.numerator


def check_small():
    cases = 0
    for ys in combinations(range(10),5):
        ps = [(x,y,i) for i,(x,y) in enumerate(zip((0,1,3,4,7),reversed(ys)))]
        for e in range(4):
            for is_hard in (True,False):
                ids = hard(ps,e) if is_hard else cover(ps,e)[0]
                verify(ps,ids,e,is_hard)
                for k in range(1,len(ids)):
                    for other in combinations(range(1,5),k-1):
                        sub = [0,*other]
                        # Enumerate any two available points, including a constant.
                        def works(x,y):
                            for i in sub:
                                a,b,_ = ps[i]
                                if a<=x and b<=y+e:
                                    return True
                                if is_hard or a>=x:
                                    continue
                                for j in sub:
                                    c,d,_ = ps[j]
                                    if c>x and (b-y-e)*(c-a)<=(b-d)*(x-a):
                                        return True
                            return False
                        assert not all(works(x,y) for x,y,_ in ps)
                cases += 1
    print("small exact menu tests",cases)
    ps = [(0,8,0),(1,3,1),(2,2,2),(3,0,3)]
    assert hull(ps)==[0,1,3] and interval(ps,hull(ps),2,0) is None
    assert cover(ps,2)[0]==[0,2] and cover(ps,2,True)[0]==[0,1,3]
    print("strictly unsupported word saves one entry")


def run(name,allow,kind):
    ps = rows(name)
    data,err = scaled(ps,allow)
    ids = hard(data,err) if kind=="hard" else cover(data,err,kind=="vertices")[0]
    verify(data,ids,err,kind=="hard")
    return ps,ids


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--list",nargs=3,metavar=("STACK","LOSS","RULE"))
    args = ap.parse_args()
    if args.list:
        name,allow,kind = args.list
        assert name in SIZE and kind in ("hard","mean","vertices") and F(allow)>=0
        ps,ids = run(name,allow,kind)
        for i in ids:
            x,y,t = ps[i]
            print(i,x,y,format(t,"x"))
        return
    check_small()
    print("policy allowance rule  entries address_bits storage_bytes nonvertex_entries")
    for name,size in SIZE.items():
        ps = rows(name)
        h = set(hull(ps))
        for allow in ALLOWANCES:
            data,err = scaled(ps,allow)
            for kind in ("hard","mean","vertices"):
                ids = hard(data,err) if kind=="hard" else cover(data,err,kind=="vertices")[0]
                verify(data,ids,err,kind=="hard")
                k = len(ids)
                print(name,allow,kind,k,(k-1).bit_length(),size*k,len(set(ids)-h))


if __name__=="__main__":
    assert __debug__
    main()
