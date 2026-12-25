"""Rational certificates for fixed scalar predictions under different error exponents.

Events are as in scale_graph.py. A proposed limiting prediction is a word-pair
value. A scale in gamma is keyed by its rooted component's weight index. This
checker accepts integer or Fraction inputs only. It does not optimize scales.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm

from scale_graph import analyze, loss


def rational(x):
    assert type(x) in (int, F)
    return F(x)


def layout(vertices, arcs):
    """Compute critical directed edges, adjusted heights and slack exactly."""
    out = defaultdict(list)
    n = len(vertices)
    incoming = dict.fromkeys(vertices, 0)
    for i, (u,v,q) in enumerate(arcs):
        assert u in incoming and q >= 0
        incoming[v] += 1
        out[u].append((v, rational(q), i))
    ready = deque(k for k,v in incoming.items() if not v)
    order = []
    pref = dict.fromkeys(vertices, F(0))
    while ready:
        u = ready.popleft()
        order.append(u)
        for v,w,_ in out[u]:
            pref[v] = max(pref[v], pref[u]+w)
            incoming[v] -= 1
            if incoming[v] == 0:
                ready.append(v)
    if len(order) != n:
        return {"failure":"cycle"}
    if max(pref.values(), default=0) > 2:
        return {"failure":"long"}
    suff = dict.fromkeys(vertices, F(0))
    for u in reversed(order):
        for v,w,_ in out[u]:
            suff[u] = max(suff[u], suff[v]+w)
    slack = [2-(pref[u]+q+suff[v]) for u,v,q in arcs]
    critical = {i for i,s in enumerate(slack) if s==0}
    if any(arcs[i][2]==0 for i in critical):
        return {"failure":"strict"}
    delta = min((s for s in slack if s>0), default=F(1))/(2*max(1,n))
    h = dict.fromkeys(vertices,F(0))
    for u in order:
        for v,w,i in out[u]:
            h[v] = max(h[v],h[u]+w+(delta if i not in critical else 0))
    assert all(0 <= h[u] <= 2 for u in vertices)
    for i,(u,v,q) in enumerate(arcs):
        assert h[v]-h[u]>=q and ((h[v]-h[u]==q) == (i in critical))
        if i in critical:
            assert h[u]==pref[u] and h[v]==pref[v]
    return dict(height=h, critical=critical)


def certificate(events, rates, predicted=None, gamma=None):
    rates = tuple(map(rational,rates))
    predicted = {} if predicted is None else predicted
    gamma = {} if gamma is None else gamma
    assert all(q>=0 for q in rates)
    costs = [F(0)]*len(rates)
    pairs = defaultdict(F)
    labeled = []
    for mass, ids, z in events:
        assert len(rates)==len(z)
        m = []
        for k,t in enumerate(z):
            key = (ids[0],k+1,ids[k+1])
            t = rational(t)
            p = rational(predicted.get(key,t))
            if rates[k] and p!=t:
                return {"failure":"forced label"}
            m.append(p)
            costs[k] += rational(mass)*(p-t)**2
            pairs[key] += mass
        labeled.append((mass,ids,m))
    info = analyze(labeled)
    if "failure" in info:
        return info
    root, f = info["root"], info["factors"]
    alpha, beta = info["alpha"], info["beta"]
    arcs, terms = [], []
    for (i,t,j),prob in pairs.items():
        u,v = (0,i),(t,j)
        if u in root and v in root and root[u] != root[v]:
            arcs.append((root[u],root[v],rates[t-1]/2))
            terms.append((t-1,prob*(f[u]*f[v])**2))
    fit = layout(list(alpha),arcs)
    if "failure" in fit:
        return fit
    h = fit["height"]
    sc = {v:rational(gamma.get(v[1],beta[v] if h[v]==0 else 1/alpha[v] if h[v]==2 else 1))
          for v in alpha}
    assert set(gamma) <= {v[1] for v in sc}
    for v,g in sc.items():
        if g<=0 or (h[v]==0 and g<beta[v]) or (h[v]==2 and g*alpha[v]>1):
            return {"failure":"endpoint"}
    for i in fit["critical"]:
        u,v,_ = arcs[i]
        k,c = terms[i]
        costs[k] += c*(sc[u]/sc[v])**2
    return dict(info=info, height=h, scale=sc, cost=tuple(costs), rates=rates)


def witness(cert, base):
    """Pick A as an integer power of the base so all word powers are rational."""
    info,h = cert["info"],cert["height"]
    power = lcm(*(d.denominator for d in (*h.values(),*cert["rates"])))
    cap = rational(base)**power
    values = {}
    for v in info["vertices"]:
        a = info["factors"].get(v,F(0))
        if a:
            u = info["root"][v]
            shift = (h[u]-1)*power
            assert shift.denominator == 1
            s = cert["scale"][u]*F(base)**int(shift)
            a = a/s if v[0] else a*s
        assert abs(a)<=cap
        values[v] = a
    return values,cap


def five():
    p = F(1,5)
    events = [(p,(i,i,i),(1,1)) for i in range(3)]
    events += [(p,(0,1,3),(0,0)),(p,(1,3,2),(0,0))]
    for a in (F(1,2),1,2,3,F(7,2)):
        for g in (F(1,2),F(1),F(2)):
            c = certificate(events,(a,4-a),gamma={1:g})
            assert c["cost"] == (p/g**2,p*g**2)
            for base in (4,8):
                words,cap = witness(c,base)
                d = loss(events,words)
                for t,r in enumerate(c["rates"]):
                    assert d[t]**r.denominator*cap**r.numerator == c["cost"][t]**r.denominator
    assert certificate(events,(0,4))["failure"]=="strict"
    assert certificate(events,(2,3))["failure"]=="long"
    for k in (F(1), F(3,2), F(2), F(4)):
        choice = {(0,1,1):k/(1+k*k), (1,1,1):k*k/(1+k*k)}
        c = certificate(events,(0,4),predicted=choice,gamma={0:1})
        assert c["cost"] == (p/(1+k*k),p*k*k)
        for base in (8,16):
            words,cap = witness(c,base)
            d,e = loss(events,words)
            assert (d,e*cap**4)==c["cost"]
    print("five states: 30 positive-rate witnesses and 8 one-sided witnesses")


def paths():
    """Independently enumerate every directed path on four ordered vertices."""
    seen = Counter()
    edges = list(combinations(range(4),2))
    for labels in product((None,F(0),F(1,2),F(1),F(2)), repeat=len(edges)):
        arcs = [(u,v,q) for (u,v),q in zip(edges,labels,strict=True) if q is not None]
        chains = [(i,F(0),[]) for i in range(4)]
        for i,(u,v,q) in enumerate(arcs):
            chains.extend([(v,s+q,ids+[i]) for j,s,ids in chains if j==u])
        top = max(s for _,s,_ in chains)
        active = {i for _,s,ids in chains if s==2 for i in ids}
        verdict = ("long" if top>2 else "strict" if any(arcs[i][2]==0 for i in active) else "ok")
        r = layout(range(4),arcs)
        assert r.get("failure","ok")==verdict
        if verdict=="ok":
            assert active==r["critical"]
        seen[verdict] += 1
    assert layout(range(2),[(1,0,0),(0,1,0)])["failure"]=="cycle"
    assert layout(range(1),[(0,0,1)])["failure"]=="cycle"
    print("weighted DAGs", sum(seen.values()), sorted(seen.items()), "two cyclic failures")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    five()
    paths()
