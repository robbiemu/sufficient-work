"""Projection gates, sharp four-row example and expected cost at 5% risk.

The reference is used only after planning the gates and choosing the weights.
Every formula is exact until the final outward decimal display.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json

import fixed_access as fx

cp = fx.cp
GOAL = F(807,1000)
RISK = F(1,20)
NU = F(1,50)


def dot(u,v):
    return sum(a*b for a,b in zip(u,v,strict=True))


def parity():
    # Deterministic hidden contrast v=x+y, w=x-y of squared norm one.
    d = F(1,100)
    W = 1-20*d*d
    H = 1-6*d*d
    t,h,r = F(21,50),F(17,50),F(47,5)
    vis = 5*(46*d)**2
    assert vis>1 and 4*(24*NU)**2<vis
    assert H>W/4>0
    # Four variable common winners. I=V_i has dot t with w and
    # Gram with off diagonal -h. The remaining diagonal fills a fixed direction.
    g = 3*h+4*t*t/W
    fill = H-4*g/9
    offset = r-vis-16*(h+t*t/W)
    assert 0<fill<1 and 0<offset<1
    # 11 further winners and 47 losers can fill a planar disk.
    assert 2*3<=11*3+47 and 1+1+6<(11*3+47)/2
    print("parity visible sum square",vis,"hidden shift",offset,"filler square",fill)
    labels = Counter()
    for signs in product((-1,1),repeat=4):
        s = sum(signs)
        R = vis+offset+sum(a*b*(g if i==j else -h)
                           for i,a in enumerate(signs) for j,b in enumerate(signs))
        assert R==r-h*s*s
        T = t*s
        X,Y,Z = (R+1+2*T)/4,(R+1-2*T)/4,(R-1)/4
        assert min(X,Y)>=F(2,5) and Z>0
        good = abs(s)!=2
        if good:
            assert Z*Z>GOAL**2*X*Y
        else:
            assert Z*Z<F(793,1000)**2*X*Y
        for i in range(4):
            labels[i,signs[:i]+signs[i+1:]] += 1 if good else -1
    assert len(labels)==32 and not any(labels.values())
    print("parity paths",len(labels),"lower squared length",F(2,5),
          "uniform gain",RISK*(25*GOAL**2-16)*NU**4/41)


def phi(x,y,z):
    return 25*z*z-16*x*y


def sample(i,j,k,l,c,d,r,entry):
    # A rational Bernoulli probability. Sample i,k with weights |c_i| r_i
    # and j,l with |d_j| r_j. Only sampled IDs need to be available here.
    a = c[i]*d[j]*c[k]*d[l]
    b = 25*entry(i,j)*entry(k,l)-16*entry(i,k)*entry(j,l)
    v = F(b if a>0 else -b,41*r[i]*r[j]*r[k]*r[l])
    assert a and -1<=v<=1
    return RISK*(1+v)


def weights(c,r):
    return [abs(a)*b for a,b in zip(c,r,strict=True)]


def plan(paid,c,d,D,r):
    # D and projected squares in common integer units, projection still divided by det.
    p,q,z = cp.triple(paid.p,c,d)
    diff = D*paid.det-(p+q+2*z)
    assert p>0 and q>0 and D>0
    gate = 1 if diff<=0 else 2 if 25*diff**2<=256*p*q else 0
    a,b = weights(c,r),weights(d,r)
    C,F0 = sum(a),sum(b)
    den = 41*C*C*F0*F0
    gain = RISK*(25*GOAL**2-16)*p*q/(paid.det**2*den)
    strong = min(F(p,C*C),F(q,F0*F0))>=NU**2*paid.det
    return gate,gain,strong


def performance(c,d,r,G):
    # Offline only. Price one full fallback on every refusal, reusing all probes.
    u = [dot(row,c) for row in G]
    v = [dot(row,d) for row in G]
    X,Y,Z = dot(c,u),dot(d,v),dot(c,v)
    assert X>0 and Y>0
    a,b = weights(c,r),weights(d,r)
    C,F0 = sum(a),sum(b)
    den = 41*C*C*F0*F0
    release = RISK*(1+F(phi(X,Y,Z),den))
    assert 0<=release<=2*RISK
    saves = 0
    for j,(t,s) in enumerate(zip(c,d,strict=True)):
        if t!=s:
            continue
        e = G[j][j]
        x,y = X-2*t*u[j]+t*t*e,Y-2*s*v[j]+s*s*e
        z = Z-t*v[j]-s*u[j]+s*t*e
        term = 41*(C-a[j])**2*(F0-b[j])**2+phi(x,y,z)
        assert 0<=RISK*term<=release*den
        saves += term
    return release,RISK*saves/den,Z>=0 and phi(X,Y,Z)>=0,Z>=0 and Z*Z>=GOAL**2*X*Y


def tiny():
    # Exhaust every ordered draw including repeats and idles on paid IDs.
    G = [[4,2,-3,1],[2,5,1,0],[-3,1,6,-1],[1,0,-1,3]]
    # Positive definite by leading principal minors.
    assert all(cp.actual.moments.determinant([row[:i] for row in G[:i]])>0 for i in range(1,5))
    r = [cp.ceilroot(G[i][i]) for i in range(4)]
    c,d = [3,-1,-1,-1],[-1,3,-1,-1]
    a,b = weights(c,r),weights(d,r)
    mass = prob = saves = 0
    for ids in product(range(4),repeat=4):
        i,j,k,l = ids
        w = F(a[i]*b[j]*a[k]*b[l],sum(a)**2*sum(b)**2)
        h = sample(i,j,k,l,c,d,r,lambda t,s:G[t][s])
        mass += w
        prob += w*h
        saves += w*h*(4-len(set(ids)|{0,1}))
    assert mass==1 and (prob,saves)==performance(c,d,r,G)[:2]
    print("four-row expectation",prob,saves)


def decimal(x,n=16):
    low = x*10**n//1
    return f"{low//10**n}.{low%10**n:0{n}d}"


def interval_sum(values):
    step = 10**18
    lows = [x*step//1 for x in values]
    below = F(sum(lows),step)
    return decimal(below,18)+".."+decimal(below+F(len(lows),step),18)


def main():
    parity()
    tiny()
    wire = (fx.HERE/"common.json").read_bytes()
    raw = (fx.HERE/"switch.json").read_bytes()
    assert sha256(wire).hexdigest()==fx.BASE and sha256(raw).hexdigest()==cp.SOURCE
    rows = []
    for s,g in zip(json.loads(wire)["panels"],json.loads(raw)["panels"],strict=True):
        assert s["idx"]==g["idx"]
        if not s["rows"]:
            continue
        data = fx.panel(s["idx"],g["sha256"])
        def read(i,j):
            return fx.input_integer(data[min(i,j),max(i,j)])
        diag = [read(i,i) for i in range(64)]
        paid = cp.Paid(diag,[[read(i,j) for j in range(64,68)] for i in range(68)])
        r = list(map(cp.ceilroot,diag))
        assert all((a-1)**2<q<=a*a for a,q in zip(r,diag))
        switches = {(u["a"],u["b"]):F(u["switch"]) for u in g["rows"] if "switch" in u}
        queries = []
        for v in s["rows"]:
            if v["chain"][0]!="both":
                continue
            a,b = v["a"],v["b"]
            c,d = [[4*((mask>>i)&1)-1 for i in range(64)] for mask in (a,b)]
            change = [i for i in range(64) if c[i]!=d[i]]
            D = sum((c[i]-d[i])*(c[j]-d[j])*read(i,j) for i in change for j in change)
            assert D==16*fx.UNIT*switches[a,b]
            queries.append((v,c,d,len(change),plan(paid,c,d,D,r)))
        G = [[read(i,j) for j in range(64)] for i in range(64)]
        for v,c,d,count,(gate,gain,strong) in queries:
            release,savings,truth,quality = performance(c,d,r,G)
            assert truth==v["truth"]
            if not gate:
                release,savings = F(),F()
            assert (truth or release<=RISK) and (not quality or not gate or release>=RISK+gain)
            rows.append((gate,truth,quality,gain,release,savings,count,strong))
    assert len(rows)==645
    for k in (1,2,0,None):
        t = [u for u in rows if k is None or u[0]==k]
        print("gate",k,"pairs",len(t),"true",sum(u[1] for u in t),"at least .807",
              sum(u[2] for u in t),"strong",sum(u[7] for u in t),"switched",sum(u[6] for u in t))
    eligible = [u for u in rows if u[0]]
    gains = sorted(u[3] for u in eligible)
    print("gain lower min median max (down, upper middle)",
          *(decimal(gains[j],20) for j in (0,len(gains)//2,-1)))
    for positive in (True,False):
        releases = [u[4] for u in eligible if u[1]==positive]
        print("expected approvals, true",positive,interval_sum(releases),"of",len(releases),
              "peak down",decimal(max(releases)))
    print("returns with fallback",interval_sum([64-u[5] for u in rows]),"of",64*len(rows))
    print("blind on eligible",decimal(64*len(rows)-RISK*sum(64-u[6] for u in eligible)),
          "blind on all",decimal(64*len(rows)-RISK*sum(64-u[6] for u in rows)))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
