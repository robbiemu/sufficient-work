"""Apply the fixed linear projections and metric changes to supplied selection tasks."""
from collections import Counter
from hashlib import sha256
from statistics import median
from pathlib import Path
import argparse
import gzip
import json

import numpy as np
import policy as p
import transfer_policy as tp
from evaluate import emit,poll

TASKS = ("bool","math","extract","same")
LABELS = ("head","last2","all","control","omit","scale","scale2","choice","full")


def energy(g):
    m = g[..., :64,:64]
    a = m.diagonal(axis1=-2,axis2=-1).mean(-1)
    return np.stack((a,a-m.mean((-1,-2))),axis=-1)


def request(g,parts,q,indices):
    d = len(parts)
    K,B,Q = parts.sum(0)
    k,b,u = parts[-2:].sum(0)
    full = g.sum(0)
    head = g[0]
    n = 1 if q=="single" else 4

    def length(m):
        return float(m[64:64+n,64:64+n].mean())

    unit = length(full)
    assert unit>0
    suffix = head
    path = [length(head)/unit]
    for key in parts[::-1,0]:
        suffix = suffix+key
        path.append(length(suffix)/unit)
    steps = next((i for i,w in enumerate(path[:-1]) if w>=.9),d)
    assert min(path)>=0 and max(path)<=1+1e-10
    if steps==d:
        choice = full
    else:
        choice = head
        for j in range(1,steps+1):
            choice = choice+parts[-j,0]
    metrics = dict(head=head,last2=head+k,all=head+K,control=head+B,omit=full-K,
                   scale=head,scale2=head,choice=choice,full=full)
    assert tuple(metrics)==LABELS
    z = {}
    ref = p.order(p.score(full,q))
    for name,x in metrics.items():
        target = full
        if name=="scale":
            target = full+(1/256-1)*K+255*Q
        if name=="scale2":
            target = full+(1/256-1)*k+255*u
        pilot = name not in ("scale","scale2","full") and (name!="choice" or steps<d)
        a,f = p.score(x,q),p.score(target,q)
        v,w = p.order(a),p.order(f)
        actual = p.compare(v,w,target)
        assert None not in (actual["cos"],actual["raw"])
        sample = p.inversions(p.order(a,indices),p.order(f,indices))
        good = p.good("kendall",actual)
        approve = pilot and sample<=48
        actual.update(first=v[:16],reference=w[:16],pilot=pilot,approved=approve,
                      unfit=not good,wrong=approve and not good,sub=sample,
                      ties=64-len(set(a)),target_ties=64-len(set(f)),
                      query_fraction=length(x)/length(target),full_rows=32 if approve else 64,
                      intact=p.compare(w,ref,full) if name in ("scale","scale2") else None)
        z[name] = actual
    return dict(test=z,energy_path=path,depth=steps)


def one(root,name,key,draw,stats):
    poll()
    p.GROUPS = tp.labels(tp.MODELS[name])
    fresh = key in TASKS
    stem = name+"-"+key
    a = root/"depth"/(stem+".json.gz")
    b = root/"fresh"/(stem+"-reference-reference.json.gz") if fresh else root/"transfer"/a.name
    ref,g = p.read(b)
    assert ref["key"]==key and ref["model"]==name and ref["ids"]==list(range(68))
    blob = a.read_bytes()
    u = json.loads(gzip.decompress(blob))
    assert u["reference"]==sha256(b.read_bytes()).hexdigest()
    assert u["code"]["line-statistics"]==stats and u["tag"]==name and u["task"]==key
    assert u["fresh"]==fresh and u["names"]==["key","control","query"]
    h = tp.MODELS[name]
    parts = np.empty((h,3,68,68))
    v,w = np.triu_indices(68)
    parts[...,v,w] = parts[...,w,v] = u["grams"]
    assert np.isfinite(parts).all()
    for z,(k,bias,q) in enumerate(parts):
        layer = g[3+2*z]
        assert min(np.linalg.eigvalsh(layer-k-q)[0],np.linalg.eigvalsh(layer-bias)[0])>=-1e-10*np.trace(layer)
    total = energy(g.sum(0))
    fractions = energy(parts)/total
    readout = energy(g[0])/total
    both = readout+fractions[:,0].sum(0)
    values = {}
    for q in p.QUERIES:
        indices = draw[key][q] if fresh else draw[key+"-"+q]["kendall"]
        assert sorted(indices)==list(range(64))
        values[q] = request(g,parts,q,indices[:32])
    return dict(source=sha256(blob).hexdigest(),reference=u["reference"],error=u["error"],
        head=readout.tolist(),layers=fractions.tolist(),joint=both.tolist(),
        full=total.tolist(),queries=values)


def summary(rows,q):
    out = {}
    for method in LABELS:
        allrows = [v["queries"][q]["test"][method] for v in rows]
        if method=="choice":
            tested = [x for x in allrows if x["pilot"]]
        else:
            tested = allrows
        n = len(tested)
        item = dict(total=len(rows),n=n,forced=len(rows)-n,
                    full_rows=sum(v["full_rows"] for v in allrows),
                    approved=sum(v["approved"] for v in allrows),
                    wrong=sum(v["wrong"] for v in allrows))
        for rule in ("kendall","recall","exact","direction"):
            item[rule] = sum(p.good(rule,x) for x in tested)
            item["miss_"+rule] = sum(not p.good(rule,x) and x["approved"] for x in tested)
        item["medians"] = {k:median(v[k] for v in tested) if n else None
                           for k in ("tau","cos","raw","overlap","query_fraction")}
        out[method] = item
    for k in ("head","joint"):
        out[k+"_energy"] = [median(v[k][j] for v in rows) for j in (0,1)]
    out["depths"] = dict(Counter(str(v["queries"][q]["depth"]) for v in rows))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("base",type=Path)
    ap.add_argument("plans",type=Path)
    ap.add_argument("output",type=Path)
    a = ap.parse_args()
    out = {}
    for name in ("70","160"):
        stats = (a.base/"depth"/(name+".json")).read_bytes()
        out[name] = {}
        for corpus,tasks in [("fresh",TASKS),("transfer",tp.keys()[4:])]:
            draw = json.loads((a.plans/(corpus+"-draws.json")).read_bytes())
            rows = {k:one(a.base,name,k,draw,sha256(stats).hexdigest()) for k in tasks}
            out[name][corpus] = dict(rows=rows,summary={q:summary(list(rows.values()),q)
                                                      for q in p.QUERIES})
    emit(a.output,out)


if __name__=="__main__":
    assert __debug__
    main()
