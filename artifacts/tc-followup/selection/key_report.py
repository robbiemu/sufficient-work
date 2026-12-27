"""Decision replay of the hypotheses fixed in plans/keys.md. No learned weights needed."""
from collections import Counter
from math import fsum
from hashlib import sha256
import argparse
import gzip
import json
from pathlib import Path

import numpy as np
import policy as p
import transfer_policy as tp
from evaluate import poll,emit

TYPES = ("all","first","rest","rotary","bias")
LABELS = ("head","attention","keys","earlier","last","keys_only","one","two","first_one","full")


def check(tables,z,g):
    depth = z["depth"]
    n,h = 68,tables.shape[1]
    assert tables.shape==(2,h,len(TYPES),n,n) and np.isfinite(tables).all()
    assert len(g)==3+2*depth
    assert z["rotary"]==16 and tuple(z["types"])==TYPES
    assert h==(8 if depth==6 else 12)
    assert min(z["initial_groups"])==0
    info = []
    for j,(sample,data) in enumerate(zip(tables,z["stats"],strict=True)):
        a = np.array(data["inputs_sq"])
        b = np.array(data["cotangents_sq"])
        assert len(a)==n and b.shape==(n,h,a.shape[1])
        assert data["distinct_initial"]==len(set(z["initial_groups"]))
        diag = sample.diagonal(axis1=-2,axis2=-1).transpose(1,2,0)[:,:64]
        exact = (1+a[:64,0,None])*b[:64,:,0]
        assert np.min(diag)>=0 and np.allclose(exact,diag[1],rtol=1e-11,atol=1e-12)
        focus = np.array([x for x in sample[:,0]]).sum(0)
        layer = g[3+2*(depth-2+j)]
        rem = layer-focus
        assert np.linalg.eigvalsh(rem)[0] >= -1e-10*np.trace(layer)
        row = diag.sum(1)
        mass = row[0]
        first = b[:64,:,0].sum(0)
        avg = b[:64].sum((0,2))
        assert np.min(mass)>0 and np.min(avg)>0
        first_factor = float(np.mean(a[:64,0]))
        others = float(np.mean(a[:64,1:]))
        ratio = np.sqrt(a[:64,0]/np.mean(a[:64,1:],axis=1))
        detail = []
        for u in range(h):
            detail.append(dict(head=u,amount=float(mass[u]),first_length_sq=float(first[u]/64),
                per_token_length_sq=float((avg[u]-first[u])/(64*(a.shape[1]-1))),
                first_cotangent=float(first[u]/avg[u]),first=float(row[1,u]/mass[u]),
                rest=float(row[2,u]/mass[u]),cross=float((row[0,u]-row[1,u]-row[2,u])/mass[u]),
                bias=float(row[4,u]/mass[u]),rotary=float(row[3,u]/mass[u])))
        totals = row.sum(1)
        info.append(dict(layer=depth-2+j,first_tokens=data["distinct_initial"],
                   first_input_sq=first_factor,later_input_sq=others,
                   median_input_ratio=float(np.median(ratio)),amount=float(totals[0]),
                   total_attention=float(np.trace(layer[:64,:64])),
                   first_cotangent=float(first.sum()/avg.sum()),
                   first=float(totals[1]/totals[0]),rest=float(totals[2]/totals[0]),
                   cross=float(1-(totals[1]+totals[2])/totals[0]),
                   rotary=float(totals[3]/totals[0]),bias=float(totals[4]/totals[0]),heads=detail))
    return info


def contrast(tables,g,q,permutation):
    h = tables.shape[1]
    head = g[0]
    full = g.sum(0)
    key = tables[:,:,0]
    front = tables[:,:,1]
    n = 1 if q=="single" else 4

    def length(x):
        return x[...,64:64+n,64:64+n].mean((-1,-2))

    def select(x):
        v = length(x)
        return sorted(np.ndindex(2,h),key=lambda u:(-v[u],*u))

    i,j = select(key)[:2]
    f = select(front)[0]
    v = length(key)
    scale = length(full)
    whole = key.sum((0,1))
    candidates = dict(head=head,attention=head+g[-4]+g[-2],
               keys=head+whole,earlier=head+key[0].sum(0),last=head+key[1].sum(0),keys_only=whole,
               one=head+key[i],two=head+key[i]+key[j],first_one=head+front[f],full=full)
    assert tuple(candidates)==LABELS
    target = p.score(full,q)
    ref = p.order(target)
    idx = permutation[:32]
    assert len(set(idx))==32
    predictions = {}
    for method,x in candidates.items():
        if length(x)<=0 or np.min(x.diagonal()[:64])<=0:
            predictions[method] = dict(undefined=True,approved=False)
            continue
        z = p.score(x,q)
        order = p.order(z)
        a = p.compare(order,ref,full)
        m = p.inversions(p.order(target,idx),p.order(z,idx))
        predictions[method] = dict(undefined=False,approved=bool(m<=48 and method!="full"),
               sample=m,selected=order[:16],result=a,query_fraction=float(length(x)/scale),
               ties=64-len(set(z)),gap=float(z[order[15]]-z[order[16]]))
    return dict(largest=i,next=j,front=f,query_key_share=float(v.sum()/scale),
                query_one_share=float(v[i]/scale),query_two_share=float((v[i]+v[j])/scale),
                first_rank_front_share=float(length(front[f])/scale),
                first_key_fraction=float(v[i]/v.sum()),methods=predictions)


def file(root,name,tag,draws):
    path = root/"keys"/(name+".json.gz")
    raw = path.read_bytes()
    z = json.loads(gzip.decompress(raw))
    assert z["model"]==tag
    if tag=="base":
        source,stem = ("selection" if (root/"selection").is_dir() else "grams"),name
    else:
        source,stem = "transfer",z["key"]
    src = root/source/(name+".json.gz")
    assert sha256(src.read_bytes()).hexdigest()==z["reference"]
    p.GROUPS = tp.labels(z["depth"])
    base,g = p.read(src)
    assert z["key"]==base["key"]
    inds = np.triu_indices(68)
    x = np.asarray(z["grams"])
    t = np.empty((*x.shape[:-1],68,68))
    t[...,*inds] = t[...,inds[1],inds[0]] = x
    stats = check(t,z,g)
    queries = {q:contrast(t,g,q,draws[stem+"-"+q]["kendall"]) for q in p.QUERIES}
    return dict(queries=queries,inputs=stats,key=z["key"],loss=z["loss"],reference=z["reference"],
                digest=sha256(raw).hexdigest(),tests=z["tests"],model=tag,depth=z["depth"])


def summary(rows,q):
    u = [r["queries"][q] for r in rows]
    n = len(rows)
    def describe(v):
        return [min(v),fsum(v)/len(v),max(v)] if v else []
    out = {k:describe([t[k] for t in u]) for k in
           ("query_key_share","query_one_share","query_two_share","first_rank_front_share","first_key_fraction")}
    out.update(n=n,leaders=dict(Counter(str(t["largest"]) for t in u)),
               front_leaders=dict(Counter(str(t["front"]) for t in u)))
    for name in LABELS:
        raw = [t["methods"][name] for t in u]
        vals = [t for t in raw if not t["undefined"]]
        passes = [t for t in vals if t["approved"]]
        z = dict(n=n,valid=len(vals),approved=len(passes),ties=sum(t["ties"] for t in vals),
                 weak_cut=sum(t["gap"]<=1e-8 for t in vals))
        for rule in ("kendall","recall","direction","exact"):
            z[rule] = sum(p.good(rule,t["result"]) for t in vals)
            z["miss_"+rule] = sum(not p.good(rule,t["result"]) for t in passes)
        for k in ("tau","overlap","cos","raw"):
            z[k] = describe([t["result"][k] for t in vals if t["result"][k] is not None])
        out[name] = z
    out["layers"] = [{k:describe([r["inputs"][j][k] for r in rows]) for k in
        ("median_input_ratio","first_cotangent","first","rest","cross","rotary","bias")} for j in (0,1)]
    return out


def cohorts(optional):
    groups = [("base","old-training",[k+"-"+l for k,l in p.tasks(1)]),
              ("base","old-held",[k+"-"+l for k,l in p.tasks(4)[16:]]),
              *((tag,"transfer-"+tag,[tag+"-"+k for k in tp.keys()]) for tag in tp.MODELS)]
    if optional:
        groups.append(("base","old-later",[k+"-"+l for k,l in p.tasks()[32:]]))
    return groups


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("plans",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("--extra",action="store_true")
    ap.add_argument("--only",nargs="*")
    args = ap.parse_args()
    for tag,cohort,names in cohorts(args.extra):
        if args.only and cohort not in args.only:
            continue
        draw = json.loads((args.plans/("draws.json" if tag=="base" else "transfer-draws.json")).read_bytes())
        observations = {}
        for name in names:
            poll()
            observations[name] = file(args.root,name,tag,draw)
        agg = {q:summary(list(observations.values()),q) for q in p.QUERIES}
        emit(args.out/f"keys-{cohort}.json",dict(answers=observations,summary=agg))
        print(cohort,agg["single"]["leaders"],agg["single"]["query_key_share"])
        for k in LABELS:
            z = agg["single"][k]
            print(k,z["n"],z["kendall"],z["recall"],z["direction"],z["exact"],
                  z["approved"],z["miss_kendall"])


if __name__=="__main__":
    assert __debug__
    main()
