"""A paired full completion at each refusal with the same switched rows."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
import argparse
import json
from switch import r, dot, RHO, HERE

SCREEN = "3fa9b9c23551d0f5c199fcdf6a2a1408c4f4248033dd8476441d8b9bfbd9ddb4"


def sign(x):
    return int(x>0)-int(x<0)


def propose(x,y,R):
    # The suggested center is h times the hidden difference. Trial generation only.
    x,y,R = map(float,(x,y,R))
    left,right = .5,2.
    for _ in range(36):
        t = (left+right)/2
        h = .4*(t-1/t)/(2-.8*(t+1/t))
        if t*t*(x+R*(h+.5)**2)<y+R*(h-.5)**2:
            left = t
        else:
            right = t
    return F(round(t*2**22),2**22), F(round(h*2**22),2**22)


def shift(m,c,d,t):
    s = [(1-RHO*t)*x+(1-RHO/t)*y for x,y in zip(c,d)]
    u = list(map(sign,r.ar.combine(s,m.fits)))
    h = [row[i] for i,row in enumerate(m.g)]
    def rad(x,y):
        return r.EPS*r.root_bound(x*y,upper=False)
    g = [[x+u[i]*u[j]*rad(h[i],h[j]) for j,x in enumerate(row)]
         for i,row in enumerate(m.g)]
    rows = [[x-sign(s[i])*u[j]*rad(m.n[i],h[j]) for j,x in enumerate(row)]
            for i,row in enumerate(m.d)]
    w = r.safe.Gram(rows,[x*(1+r.EPS) for x in m.n],g)
    assert w.ok
    for i in range(64):
        assert abs(m.n[i]-w.n[i])<=r.EPS*m.n[i]
        assert all(r.inside(x,y,m.n[i],h[j]) for j,(x,y) in enumerate(zip(m.d[i],w.d[i])))
    for i in range(4):
        assert all(r.inside(x,y,h[i],h[j]) for j,(x,y) in enumerate(zip(m.g[i],w.g[i])))
    return w


def ranges(w,rows):
    # An inner interval of achievable lengths, plus an upper bound for any length.
    edges = [(abs(x)*w.lo[i],abs(x)*w.hi[i]) for i,x in rows]
    top = sum(x for x,y in edges)
    return max(0,max(x+y for x,y in edges)-top),top,sum(y for x,y in edges)


def check(m,row):
    a,b = row["a"],row["b"]
    c,d = r.ar.weights(r.ids(a),r.ids(b))
    # Prefer the exact extra reading even if the allowed width is positive.
    nominal = F(row["switch"])
    exact = not row["admissions"][0][1]["answer"]
    used = nominal if exact else nominal*(1+r.EPS)
    assert m.ok
    w = m
    for turn in range(2):
        u,v = [r.ar.combine(f,w.d) for f in (c,d)]
        p,q = [r.ar.combine(f,w.fits) for f in (c,d)]
        x,y,z = dot(u,p),dot(v,q),dot(u,q)
        R = used-(x+y-2*z)
        assert min(x,y,R)>0
        upper = r.root_bound(R,upper=True)
        def good(h):
            X,Y = x+R*(h+F(1,2))**2,y+R*(h-F(1,2))**2
            Z = z+R*(h*h-F(1,4))
            assert X+Y-2*Z==used and Z*Z<=X*Y
            return F(max(0,Z)**2,X*Y)
        t,bad = propose(x,y,R)
        if good(bad)<RHO**2:
            break
        assert turn==0
        perturb = t
        w = shift(m,c,d,t)
    else:
        raise AssertionError("need another proposal")
    fixed = [(i,c[i]) for i in range(64) if c[i]==d[i]]
    changed = [(i,1) for i in range(64) if c[i]!=d[i]]
    floor,cap,_ = ranges(w,fixed)
    l,h,total = ranges(w,changed)
    assert floor==0 and l*l<=R<=h*h
    # Any fixed switched rows realizing the difference. The common rows can absorb
    # any movement of their midpoint up to this distance in either direction.
    slack = (cap-total/4)/upper
    assert slack>abs(bad)
    ans = max((-slack,slack),key=good)
    detail = dict(mode="any")
    if good(ans)<=RHO**2:
        # Choose particular collinear sums of switched residuals. Keep both sums
        # (and all their individual summands) identical in the two completions.
        l1,v,_ = ranges(w,[(i,k) for i,k in changed if c[i]>d[i]])
        l2,two,_ = ranges(w,[(i,k) for i,k in changed if c[i]<d[i]])
        assert l1==l2==0
        pa,pb = max(-v/upper,1-two/upper),min(v/upper,1+two/upper)
        assert pa<=pb
        def extreme(k,s):
            center = (2*k-1)/4
            assert k*k*R<=v*v and (k-1)**2*R<=two*two
            assert (bad-center)**2*R<=cap*cap
            return center+s*cap/upper
        alpha,ans = max([(pa,extreme(pa,-1)),(pb,extreme(pb,1))],
                         key=lambda x:good(x[1]))
        detail = dict(mode="line",alpha=str(alpha))
    assert good(ans)>RHO**2 and good(bad)<RHO**2
    return dict(a=a,b=b,extra="exact" if exact else "radius",center=str(bad),
                other=str(ans),corner=str(perturb) if turn else None,
                bad_upper_millionths=1+isqrt(int(good(bad)*10**12)),
                good_lower_millionths=isqrt(int(good(ans)*10**12)),**detail)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--save",action="store_true")
    args = ap.parse_args()
    raw = (HERE/"switch.json").read_bytes()
    assert sha256(raw).hexdigest()==SCREEN
    allrows = []
    for (z,g),v in zip(r.cases(),json.loads(raw)["panels"],strict=True):
        i = z["idx"]
        assert v["idx"]==i
        m = r.originals(z)
        rows = []
        for item in v["rows"]:
            if item["status"]!="variable":
                continue
            if item["admissions"][1][1]["answer"]:
                assert item["admissions"][0][1]["answer"]
                continue
            proof = check(m,item)
            proof["idx"] = i
            if proof["corner"]:
                print("corner",i,item["a"],item["b"],proof["extra"],
                      proof["bad_upper_millionths"],proof["good_lower_millionths"])
            rows.append(proof)
        allrows.extend(rows)
    print(len(allrows),dict(Counter((x["extra"],x["mode"]) for x in allrows)))
    for field,fn in (("bad_upper_millionths",max),("good_lower_millionths",min)):
        print(field,fn(v[field] for v in allrows))
    wire = (json.dumps(dict(switch=SCREEN,rows=allrows),sort_keys=True,
                       separators=(",",":"))+"\n").encode()
    print(len(wire),sha256(wire).hexdigest())
    dest = HERE/"switch-witness.json"
    if args.save:
        with dest.open("xb") as f:
            f.write(wire)
    else:
        assert dest.read_bytes()==wire


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
