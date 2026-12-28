"""Label controls, query means and directions. Pure Python replay rules."""
from math import fsum, isfinite, sqrt
from night_metrics import compare_order, order

MODES = ("head","full")
REQUESTS = ("one","four")
GROUPS = ("pool","one_head","one_full","one_label","four_head","four_full","four_label","matched")


def score(dots, norms, query):
    assert len(norms)==len(dots)==64 and len(query["four"])==4
    matrix = query["four"]
    q1 = query["one"][0][0]
    q4 = fsum(x for r in matrix for x in r)/16
    assert q1>0 and q4>0 and isfinite(q1+q4)
    out = {k:[] for k in REQUESTS}
    for d,n in zip(dots,norms,strict=True):
        assert len(d)==5 and isfinite(n) and n>0
        out["one"].append(d[0]/sqrt(n*q1))
        out["four"].append((fsum(d[1:])/4)/sqrt(n*q4))
    for values in out.values():
        assert all(isfinite(x) and abs(x)<1.000000001 for x in values)
    return out


def lists(panel, dots, gram, query_labels):
    labels = panel["labels"][1:]
    assert len(labels)==64 and len(query_labels)==4 and panel["labels"][0]==query_labels[0]
    values,ranks,delta = {},{},{}
    for k in MODES:
        tab = panel[k]["rows"]
        values[k] = score(dots[k],[v[0] for v in tab],gram[k])
        for which in REQUESTS:
            ranks[which+"_"+k] = order(values[k][which])
        assert gram[k]["one"][0][0]==panel[k]["query"]["norm2"]
        delta[k] = max(abs(x-y[2]) for x,y in zip(values[k]["one"],tab,strict=True))
        if ranks["one_"+k] != panel[k]["order"] or delta[k]>1e-10:
            raise ArithmeticError("canonical control differs")
    sets = {"pool":list(range(64))}
    for group,n in zip(REQUESTS,(1,4),strict=True):
        ranks[group+"_label"] = sorted(range(64),key=lambda i:(-query_labels[:n].count(labels[i]),i))
    sets.update({k:sorted(v[:16]) for k,v in ranks.items()})
    sets["matched"] = [i for i,x in enumerate(labels) if x==query_labels[0]]
    assert set(sets)==set(GROUPS)
    return dict(order=ranks,sets=sets,scores=values,max_abs=delta)


def cosine(g,i,j,center):
    def cross(a,b):
        if not center:
            return g[a][b]
        return fsum((g[a][b],g[0][0],-g[0][b],-g[a][0]))
    x,y,z = cross(i,i),cross(j,j),cross(i,j)
    if min(x,y)<=0 or not isfinite(x+y+z):
        return None
    c = z/sqrt(x*y)
    if abs(c)>1.000000001:
        raise ArithmeticError("invalid cosine")
    return c


def compare(ranks,g):
    answer = {}
    for a in REQUESTS:
        for b in ("head","label"):
            i,j = GROUPS.index(a+"_"+b),GROUPS.index(a+"_full")
            rank = compare_order(ranks[a+"_"+b],ranks[a+"_full"])
            centered = cosine(g,i,j,True)
            ok = dict(top=rank["overlap"]>=12,order=rank["inversions"]<=504,
                      direction=centered is not None and centered>=.8)
            ok["joint"] = ok["top"] and ok["direction"]
            answer[a+"_"+b] = dict(rank=rank,centered=centered,raw=cosine(g,i,j,False),passed=ok)
    return answer
