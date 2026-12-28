"""Match a disjoint pack of real changes against a sufficient set certificate."""
from math import isqrt
from pathlib import Path
from itertools import product
import json
import sys

X = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(X/'gate'))
from replay import sweep, rule
from summary import cost

IDS = tuple(range(64))


def ceiling(a, d):
    return rule.ceil_ratio(a, d)


def peak(a, d, vv, mode, r):
    """Lower bound on the attainable supremum, upper bound on the same."""
    if mode == 'free' or mode == 'cap' and a > 0 and a*a >= vv*d:
        l = isqrt((d*vv+max(a, 0)**2)//d)
    else:
        l = -ceiling(-a-isqrt(vv*r), d+r)
    h = rule.maximum(a, d, vv, mode, r)
    assert l <= h
    return l, h


def bounds(part, full, n, mode):
    vv = sweep.query(full, n)-sweep.query(part, n)
    assert vv > 0
    # Give strict inner evidence a full tick of separation. No tie needed.
    out = [[] for _ in range(6)]
    for i, ((a,d),(m,z)) in enumerate(zip(sweep.scores(part,n),sweep.scores(full,n))):
        r = (z-d if mode=='fixed' else d if mode=='cap' else None)
        assert z>d and (mode!='cap' or z<=2*d)
        hi, ho = peak(a,d,vv,mode,r)
        li, lo = peak(-a,d,vv,mode,r)
        for row,v in zip(out,(-lo, -li, -ceiling(-m,z), ceiling(m,z), hi, ho)):
            row.append(v)
    return out


def cover(lo, al, ah, hi, F, weights):
    best = (sum(weights)+1, None)
    for i in F:
        for t in lo[i], al[i]:
            chosen = [j for j in IDS if (lo[j]<t if j in F else hi[j]>=t)]
            if any((al[j]<t if j in F else ah[j]>=t) for j in chosen):
                continue
            value = sum(weights[j] for j in chosen)
            if value < best[0]:
                best = value, chosen
    assert best[1] is not None
    return best[1]


def packing(li, al, ah, hi, F, weights):
    # Each tuple is an actual adverse support and its integer charge.
    W = list(weights)
    I = sorted(F, key=lambda j:li[j])
    O = sorted(set(IDS)-set(F), key=lambda j:hi[j])
    f = min(I, key=lambda j:ah[j])
    o = max(O, key=lambda j:al[j])
    cert = []
    for i in I:
        if li[i] < al[o]:
            cert.append((i,None,W[i]))
            W[i] = 0
    for j in O:
        if hi[j] > ah[f]:
            cert.append((None,j,W[j]))
            W[j] = 0
    for i in I:
        for j in O:
            if W[i] and W[j] and li[i] < hi[j]:
                w = min(W[i], W[j])
                cert.append((i,j,w))
                W[i] -= w
                W[j] -= w
    return cert


def paired(lo, al, ah, hi):
    """Read only the purchased price intervals. Replay with distinct endpoints."""
    L, U = list(lo), list(hi)
    path = []
    while True:
        order = sorted(IDS, key=lambda i:(L[i], -i), reverse=True)
        i, j = order[15], max(order[16:], key=lambda i:(U[i],-i))
        if L[i] > U[j]:
            return path, sorted(order[:16])
        unseen = [k for k in (i,j) if k not in path]
        assert unseen
        for k in unseen:
            L[k], U[k] = al[k], ah[k]
            path.append(k)


def price(raw, F, trial):
    lo, li, al, ah, ui, hi = raw
    for weights in [[1]*64, [1+i%7 for i in IDS]]:
        Q = cover(lo, al, ah, hi, F, weights)
        pack = packing(li, al, ah, ui, F, weights)
        upper = sum(weights[j] for j in Q)
        lower = sum(w for _, _, w in pack)
        assert upper == lower
        assert all(sum(w for i, j, w in pack if k in (i,j)) <= weights[k] for k in IDS)
        if weights[1] == 1:
            assert upper == trial['hindsight']['decode']
            path, true = paired(lo, al, ah, hi)
            assert true == sorted(F) and upper <= len(path) <= 2*upper
            result = dict(certificate=Q, pack=[(i,j) for i,j,w in pack],
                          paid=len(path), optimal=upper, path=path)
    return result | dict(weighted=upper)


def run():
    a = sweep.load(X/'gate/attempts.json')
    prior = {(r['task'],r['tag'],r['name']):r for r in a}
    report = sweep.load(sweep.REPORT)
    for task in sweep.TASKS:
        panel = sweep.Panel(task, report)
        for tag,n in sweep.TAGS.items():
            F = set(sweep.order(panel.full,n)[:16])
            for name,depth,part,old in sweep.masks(panel,tag):
                p = prior[task,tag,name]
                for m,t in p['trials'].items():
                    if 'violations' in t:
                        continue
                    record = price(bounds(part,panel.full,n,m),F,t)
                    yield dict(task=task,tag=tag,name=name,mode=m,
                        direction=cost(t,'tight'), direct=cost(t,'soft'), **record)


def summarize(rows):
    assert len(rows)==504
    print('32 requests per cohort. Invalid cap rows pay 64 in every route.')
    print('Query proxy info eligible | optimum paired upper-order direction | cheaper equal dearer gain largest id')
    for tag, name, mode in product(('single','average'),('head','all','suffix'),('free','cap','fixed')):
        z = [r for r in rows if (r['tag'],r['name'],r['mode'])==(tag,name,mode)]
        if not z:
            continue
        costs = [sum(r[key] for r in z)+(32-len(z))*64
                 for key in ('optimal','paid','direct','direction')]
        diff = [(r['optimal']-r['direction'],r['task']) for r in z]
        best = max(diff)
        print(tag,name,mode,len(z),'|',*costs,'|',
             sum(j>0 for j,t in diff),sum(j==0 for j,t in diff),sum(j<0 for j,t in diff),
             sum(max(0,j) for j,t in diff),best[0],best[1] if best[0]>0 else '-')


if __name__=='__main__':
    assert __debug__
    if len(sys.argv)>1:
        summarize(sweep.load(Path(__file__).with_name('witnesses.json')))
    else:
        print(json.dumps(list(run()),sort_keys=True,separators=(',',':')))
