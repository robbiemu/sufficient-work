"""Replay line projections and paired gauge metrics from checked numerical Grams."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from statistics import median

import numpy as np
import policy as p
import transfer_policy as tp
from evaluate import poll,emit

LINES = ("offset","svd","control")
BRANCHES = ("head","keys",*LINES,"omit","full")
SCALES = tuple("scale_"+k for k in LINES)


def energy(m):
    x = m[:64,:64]
    a = float(x.diagonal().mean())
    return np.array([a,a-x.mean()],dtype=float)


def results(g,parts,q,draw):
    full = g.sum(0)
    keys = parts.sum(0)
    by = dict(head=g[0],keys=g[0]+keys[0])
    for j,name in enumerate(LINES):
        by[name] = g[0]+keys[j+1]
    by["omit"] = full-keys[1]
    by["full"] = full
    assert tuple(by)==BRANCHES
    outputs = {}
    ids = draw["kendall"][:32]
    assert len(set(ids))==len(ids)==32
    for name in (*BRANCHES,*SCALES):
        if name in SCALES:
            j = SCALES.index(name)
            x = g[0]
            target = full+(1/256-1)*keys[j+1]+255*keys[j+4]
        else:
            x = by[name]
            target = full
        a = p.score(x,q)
        b = p.score(target,q)
        current,ref = p.order(a),p.order(b)
        sub = p.inversions(p.order(a,ids),p.order(b,ids))
        z = p.compare(current,ref,target)
        assert z["cos"] is not None and z["raw"] is not None
        ok = p.good("kendall",z)
        pilot = name in BRANCHES and name!="full"
        release = pilot and sub<=48
        z.update(sample=sub,approved=release,wrong=release and not ok,pilot=pilot,
                 paid=32 if release else 64,first=current[:16],second=ref[:16],
                 proxy_ties=64-len(set(a)),target_ties=64-len(set(b)))
        outputs[name] = z
    return outputs


def one(file,root,draw,group):
    poll()
    blob = file.read_bytes()
    z = json.loads(gzip.decompress(blob))
    assert tuple(z["lines"])==LINES
    assert group==z["name"]
    step = group.startswith("step")
    tag = z["key"]+("-"+z["loss"] if step else "")
    assert file.name==f"{group}-{tag}.json.gz"
    path = root/z["source"]/file.name
    assert sha256(path.read_bytes()).hexdigest()==z["reference"]
    if z["key_reference"]:
        older = root/"keys"/((tag+".json.gz") if step else file.name)
        assert sha256(older.read_bytes()).hexdigest()==z["key_reference"]
    p.GROUPS = tp.labels(z["depth"])
    old,g = p.read(path)
    assert old["key"]==z["key"] and old["ids"]==list(range(68))
    if step:
        assert old["checkpoint"]["pin"]==z["pin"] and old["loss"]==z["loss"]
    v = np.empty((2,7,68,68))
    ix = np.triu_indices(68)
    v[...,*ix] = v[...,ix[1],ix[0]] = z["grams"]
    assert np.isfinite(v).all()
    full = energy(g.sum(0))
    head = energy(g[0])
    top = energy(g[-4]+g[-2])
    detail = []
    for j,block in enumerate(v):
        phi = g[-4+2*j]
        assert min(np.linalg.eigvalsh(b)[0] for b in [
            phi-block[0]-block[i+4] for i in range(3)]+[
            block[0]-block[1+i] for i in range(3)])>=-1e-10*np.trace(phi)
        a = z["stats"][j]
        total = np.asarray([r["energies"] for r in a]).sum(0)
        assert total.shape==(2,7)
        assert np.allclose(total,np.stack([energy(b) for b in block]).T,
                           rtol=1e-10,atol=1e-12)
        detail.extend(a)
    e = np.asarray([energy(b) for b in v.sum(0)])
    assert min(e[0])>0
    frac = np.asarray([a["observed"] for a in detail])
    qkeep = frac @ np.asarray([a["signal"] for a in detail])/frac.sum()
    params = {label:float(sum(r[label] for r in detail)) for label in ("offset_sq","map_sq")}
    ratios = [a["sum_ratio"] for a in detail if a["sum_ratio"] is not None]
    stats = dict(absolute=e[0].tolist(),fraction=(e[0]/full).tolist(),
                 readout=(head/full).tolist(), attention=(top/full).tolist(),
                 within=(e[0]/top).tolist(), scale=params,cancellation=max(ratios,default=None),
                 min_gap=min(r["gap"] for r in detail),
                 offset_eigen=median(r["offset_alignment"] for r in detail),
                 offset_fraction=params["offset_sq"]/sum(params.values()),
                 projected={label:dict(of_key=(e[i+1]/e[0]).tolist(),of_query=float(qkeep[i]),
                            of_full=(e[i+1]/full).tolist(),query_gradient=(e[i+4]/full).tolist())
                            for i,label in enumerate(LINES)})
    queries = {q:results(g,v,q,draw[tag+"-"+q]) for q in p.QUERIES}
    return dict(id=tag,loss=z["loss"],reference=z["reference"],sha256=sha256(blob).hexdigest(),
                energy=stats,queries=queries)


def summary(records,q):
    assert len(records)==4
    def med(f):
        return median(f(t["energy"]) for t in records)
    out = {k:[med(lambda r:r[k][i]) for i in (0,1)]
           for k in ("absolute","fraction","readout","attention","within")}
    for name in LINES:
        out[name] = [med(lambda r:r["projected"][name]["of_key"][i]) for i in (0,1)]
        out[name].append(med(lambda r:r["projected"][name]["of_query"]))
    out["offset_fraction"] = med(lambda r:r["offset_fraction"])
    out["gap"] = min(t["energy"]["min_gap"] for t in records)
    out["sum_ratio"] = max(t["energy"]["cancellation"] for t in records)
    scores = {}
    for name in (*BRANCHES,*SCALES):
        u = [t["queries"][q][name] for t in records]
        v = {k:sum(p.good(k,t) for t in u) for k in ("kendall","recall","exact","direction")}
        v.update({k:sum(t[k] for t in u) for k in ("approved","wrong","paid")})
        v["miss_direction"] = sum(t["approved"] and not p.good("direction",t) for t in u)
        v["medians"] = [median(t[k] for t in u) for k in ("tau","cos","raw","overlap")]
        scores[name] = v
    return dict(energy=out,scores=scores)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("plans",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("groups",nargs="*")
    a = ap.parse_args()
    names = [*json.loads((a.plans/"pythia.json").read_bytes()),
             *json.loads((a.plans/"late.json").read_bytes()),*tp.MODELS]
    rows = {}
    for name in a.groups or names:
        assert name in names
        step = name.startswith("step")
        draws = "draws.json" if step else "transfer-draws.json"
        draw = json.loads((a.plans/draws).read_bytes())
        files = sorted((a.root/"lines").glob(name+"-*.json.gz"))
        assert len(files)==(8 if step else 4)
        records = [one(f,a.root,draw,name) for f in files]
        tasks = {k+"-"+l for k,l in p.tasks(3)[16:]} if step else set(tp.keys(1))
        assert {r["id"] for r in records}==tasks
        combined = {}
        for loss in p.LOSSES if step else ["response"]:
            for q in p.QUERIES:
                combined[loss+"-"+q] = summary([r for r in records if r["loss"]==loss],q)
        rows[name] = dict(data=records,summary=combined)
    emit(a.out,rows)


if __name__=="__main__":
    assert __debug__
    main()
