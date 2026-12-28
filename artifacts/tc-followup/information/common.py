"""Sequential acquisition policy and a separate offline lower bound on required common rows."""
import argparse
from collections import Counter
from hashlib import sha256
from math import isqrt
import json

import annulus
import switch as sw
from switch import r, actual, HERE

SOURCE = "3fa9b9c23551d0f5c199fcdf6a2a1408c4f4248033dd8476441d8b9bfbd9ddb4"


def ceilroot(k):
    a = isqrt(k)
    return a+(a*a!=k)


def triple(matrix,left,right):
    p,q = [r.span.matvec(matrix,w) for w in (left,right)]
    return r.dot(left,p),r.dot(right,q),r.dot(left,q)


class Paid:
    """Only query and diagonal entries are passed to setup."""
    def __init__(self,diag,columns):
        h = columns[64:]
        det = actual.moments.determinant(h)
        assert det>0
        adj = actual.moments.adjugate(h)
        d = columns[:64]
        assert len(d)==64
        fit = [r.span.matvec(adj,w) for w in d]
        proj = [[r.dot(f,w) for w in d] for f in fit]
        assert list(map(tuple,proj))==list(zip(*proj))
        self.p = proj
        self.det = det
        self.variance = [det*x-row[i] for i,(x,row) in enumerate(zip(diag,proj,strict=True))]
        assert min(self.variance)>=0


def intervals(variance,order):
    if not order:
        return (0,0),(0,0)
    z = [variance[i] for i in order]
    if len(z)==1:
        return (z[0],z[0]),(z[0],z[0])
    lo,hi = [isqrt(v) for v in z],[ceilroot(v) for v in z]
    a,b = sum(lo),sum(hi)
    mx = max(x+y for x,y in zip(lo,hi,strict=True))
    inner = max(0,mx-a)**2,a*a
    outer = max(0,mx-b)**2,b*b
    assert inner[0]<=inner[1]
    return inner,outer


class Profile:
    def __init__(self,paid,a,b):
        assert a!=b and a.bit_count()==b.bit_count()==16
        self.c,self.f = [[4*((m>>i)&1)-1 for i in range(64)] for m in (a,b)]
        self.changed = r.ids(a^b)
        self.V = [x*x*v for x,v in zip(self.c,paid.variance,strict=True)]
        self.common = sorted([i for i in range(64) if not ((a^b)>>i&1) and self.V[i]],
                             key=lambda i:(-self.V[i],i))
        self.fixed = triple(paid.p,self.c,self.f)
        assert min(self.fixed[:2])>0
        self.paid = paid
        self.read = []
        self.triple = (0,0,0)

    def probe(self,i,access):
        # access supplies Gram entries only with already returned vectors.
        assert i not in self.read
        paid = self.paid
        row = access(i,tuple(self.read))
        residual = [paid.det*x-paid.p[i][j] for x,j in zip(row,self.read,strict=True)]
        u,v = [sum(x*w[j] for x,j in zip(residual,self.read,strict=True))
               for w in (self.c,self.f)]
        c,f = self.c[i],self.f[i]
        t = paid.variance[i]
        x,y,z = self.triple
        self.triple = x+2*c*u+c*c*t,y+2*f*v+f*f*t,z+c*v+f*u+c*f*t
        self.read.append(i)

    def known(self):
        return tuple(x+y for x,y in zip(self.fixed,self.triple))+self.triple


def policy(paid,a,b,access,stats):
    # Every request entering this policy has already charged the changed rows.
    t = Profile(paid,a,b)
    for i in t.changed:
        t.probe(i,access)
    start = t.known()
    decisions = []
    for j in range(len(t.common)+1):
        if j:
            t.probe(t.common[j-1],access)
        inner,outer = intervals(t.V,t.common[j:])
        ans = annulus.classify(t.known(),inner,outer,stats)
        decisions.append(ans)
        if ans in ("yes","no"):
            break
    assert len(t.read)==len(t.changed)+len(decisions)-1
    return dict(start=start,chain=decisions,total=len(t.read),
                order=t.common,probes=t.read,variance=t.V,coeff=t.c)


def lower_bound(t,paid,mat,improve):
    # An auditor may inspect the full reference to bound any already observed sum.
    if t["chain"][0]!="both":
        return 0
    order = t["order"]
    V = t["variance"]
    a = sum(isqrt(V[i]) for i in order)
    largest = ceilroot(V[order[0]])
    if improve:
        def degrees(i):
            vals = sorted((t["coeff"][i]*t["coeff"][j]*(paid.det*mat[i][j]-paid.p[i][j])
                           for j in order if i!=j),reverse=True)
            result = [V[i]]
            for x in vals:
                result.append(result[-1]+x)
            return result
        d = [degrees(i) for i in order]
    def possible(q):
        if q==0:
            return True
        S = sum(ceilroot(V[i]) for i in order[:q])
        if a-S<2*largest:
            return False
        shift = S
        if improve:
            peak = sum(sorted((row[q-1] for row in d),reverse=True)[:q])
            shift = min(S,ceilroot(peak))
        radius = a-S-shift
        if radius<=0:
            return False
        ball = (0,radius*radius)
        return annulus.classify(t["start"],ball,ball)=="both"
    # No monotonicity of the upper estimate on the shift is needed.
    low,high = 0,len(order)
    while high-low>1:
        m = (low+high)//2
        if possible(m):
            low = m
        else:
            high = m
    assert possible(low)
    return low+1


def one(z,g,source,stats):
    assert source["idx"]==z["idx"]
    rows = []
    items = [q for q in source["rows"] if q["status"]=="variable"
             and not q["admissions"][0][1]["answer"]]
    if not items:
        return rows
    mat,scale,sha = sw.read_numerical(z,g)
    assert sha==source["sha256"]
    paid = Paid([mat[i][i] for i in range(64)],[row[64:] for row in mat])
    for q in items:
        calls = []
        def read(i,prev):
            assert tuple(calls)==prev and i not in calls
            calls.append(i)
            return [mat[i][j] for j in prev]
        a,b = q["a"],q["b"]
        t = policy(paid,a,b,read,stats)
        x,y,z0 = t["start"][:3]
        assert x+y-2*z0==16*scale*paid.det*sw.F(q["switch"])
        name = t["chain"][-1]
        assert t["probes"]==calls
        if name!="unknown":
            assert name in ("yes","no") and (name=="yes")==q["truth"]
        low = lower_bound(t,paid,mat,False)
        extra = max(low,lower_bound(t,paid,mat,True))
        assert low<=extra<=len(t["chain"])-1
        rows.append(dict(a=a,b=b,truth=q["truth"],order=t["order"],switch=(a^b).bit_count(),
                         chain=t["chain"],required=low,measured_bound=extra,
                         charged=t["total"] if name!="unknown" else 64))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--save",action="store_true")
    ap.add_argument("--panel",type=int)
    arg = ap.parse_args()
    raw = (HERE/"switch.json").read_bytes()
    assert sha256(raw).hexdigest()==SOURCE
    sources = json.loads(raw)["panels"]
    results = []
    stats = Counter()
    base = 0
    for (z,g),v in zip(r.cases(),sources,strict=True):
        i = z["idx"]
        if arg.panel is not None and i!=arg.panel:
            continue
        rows = one(z,g,v,stats)
        base += sum(q["count"] for q in v["rows"] if q["status"]=="variable"
                    and q["admissions"][0][1]["answer"])
        results.append(dict(idx=i,subject=z["subject"],rows=rows))
        print(i,len(rows),dict(Counter(t["chain"][0] for t in rows)),
              sum(t["charged"] for t in rows),sum("unknown" in t["chain"] for t in rows),flush=True)
    print("checks",dict(stats))
    for truth in (False,True,None):
        cases = [t for s in results for t in s["rows"] if truth is None or t["truth"]==truth]
        print(truth,"requests",len(cases),"prefix",dict(Counter(t["chain"][0] for t in cases)),
              "unknown",sum("unknown" in t["chain"] for t in cases))
        print("switched, lower common, stronger lower, upper common",
              *(sum(t[k] for t in cases) for k in ("switch","required","measured_bound")),
              sum(t["charged"]-t["switch"] for t in cases))
    print("preceding charges",base,"total",base+sum(t["charged"] for t in cases))
    if arg.panel is not None:
        return
    data = dict(switch=SOURCE,panels=results)
    wire = (json.dumps(data,sort_keys=True,separators=(",",":"))+"\n").encode()
    print(len(wire),sha256(wire).hexdigest())
    dest = HERE/"common.json"
    if arg.save:
        with dest.open("xb") as f:
            f.write(wire)
    else:
        assert dest.read_bytes()==wire


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("requires assertions")
    main()
