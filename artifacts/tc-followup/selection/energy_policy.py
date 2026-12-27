"""A query may choose one scoring depth before any random candidate ID is drawn."""
from collections import Counter
from hashlib import sha256
import argparse
import gzip
import json
from pathlib import Path
import numpy as np

import policy as p
import transfer_policy as tp
from evaluate import emit, poll

METHODS = ("head", "attention", "suffix", "chosen", "full")


def choices(g, q, tied):
    n = 4 if q == "average" else 1
    energy = g[:, 64:64+n, 64:64+n].mean((1, 2))
    offset = 4 if tied else 3
    layers = (len(g)-offset)//2
    assert layers in (6, 12, 24)
    if tied:
        energy[2] = 0.0
    assert np.min(energy) >= 0
    total = energy.sum()
    def suffix(depth):
        if depth == 0:
            return [0]
        return [0]+([] if tied else [2])+list(range(len(g)-2*depth, len(g)))
    def coverage(cols):
        return float(energy[cols].sum()/total) if total>0 else 0.
    masks = {"head":[0], "attention":[0,len(g)-4,len(g)-2], "suffix":suffix(layers//3)}
    depth = next((d for d in range(layers) if coverage(suffix(d))>=.9), layers)
    masks["chosen"] = suffix(depth) if depth < layers else None
    masks["full"] = None
    details = dict(available_fraction=coverage(suffix(layers-1)), selected_depth=depth,
                   layers=layers, energy=energy.tolist(), cross=float(
                   g[2,64:64+n,64:64+n].mean()) if tied else 0.)
    return masks, details


def measure(g, q, sample, tied):
    assert len(sample)==len(set(sample))==32
    masks, info = choices(g, q, tied)
    full = g.sum(0)
    f = p.score(full,q)
    reference = p.order(f)
    out = {}
    for method, mask in masks.items():
        pre = "query" if mask is None else None
        part = g[mask].sum(0) if mask is not None else full
        if np.min(part.diagonal()[:64])<=0 or part[64:,64:].mean()<=0 and q=="average" or (
                q=="single" and part[64,64]<=0):
            pre, part = "zero", full
        h = p.score(part,q)
        candidate = p.order(h)
        metrics = p.compare(candidate, reference, full)
        loss = p.inversions(p.order(f,sample),p.order(h,sample)) if pre is None else None
        released = pre is None and loss<=48
        e = info["energy"]
        out[method] = dict(target=metrics, pre=pre, inversions=loss, pilot=released,
            selected=candidate[:16], reference=reference[:16],
            share=1. if pre else sum(e[i] for i in mask)/sum(e))
    return dict(info=info, methods=out)


def summarize(rows):
    result = {"n":len(rows), "depth":dict(Counter(z["info"]["selected_depth"] for z in rows))}
    for method in METHODS:
        all_obs = [r["methods"][method] for r in rows]
        attempted = [z for z in all_obs if z["pre"] is None]
        approved = [z for z in attempted if z["pilot"]]
        test = all_obs if method=="full" else attempted
        obs = dict(n=len(test), pre=len(all_obs)-len(attempted), approved=len(approved),
                   paid=64*len(rows)-32*len(approved))
        for label in ("kendall","recall","direction","exact"):
            obs[label] = sum(p.good(label,r["target"]) for r in test)
            obs["released_miss_"+label] = sum(not p.good(label,r["target"]) for r in approved)
        for label in ("cos","raw","tau","overlap"):
            v = [r["target"][label] for r in test if r["target"][label] is not None]
            obs[label] = [min(v),float(np.mean(v)),max(v)] if v else []
        result[method] = obs
    return result


def acquire(root, tag, plans, qwen_count=26):
    if tag == "primary":
        p.GROUPS = tp.labels(6)
        draw = json.loads((plans/"draws.json").read_bytes())
        for key,loss in p.tasks():
            k = key+"-"+loss
            yield k,p.read(root/"grams"/(k+".json.gz"))[1],[
                draw[k+"-"+q]["kendall"][:32] for q in p.QUERIES]
    elif tag in tp.MODELS:
        p.GROUPS = tp.labels(tp.MODELS[tag])
        draw = json.loads((plans/"transfer-draws.json").read_bytes())
        for k in tp.keys():
            yield k,p.read(root/"transfer"/(tag+"-"+k+".json.gz"))[1],[
                draw[k+"-"+q]["kendall"][:32] for q in p.QUERIES]
    else:
        assert tag=="qwen"
        raw = (plans/"query-policy-draws.json").read_bytes()
        assert sha256(raw).hexdigest()=="c9efcc48f90f6aac5193e79528e30ac3d1fd4dda8832c4c569351e45464e86a2"
        draw = json.loads(raw)
        for i in range(qwen_count):
            name = f"final-{i:02}"
            z = json.loads(gzip.decompress((root/"qwen"/(name+".json.gz")).read_bytes()))
            assert z["idx"]==i and z["groups"][:4]==["readout","input","cross","small"]
            ix = np.triu_indices(68)
            g = np.empty((52,68,68))
            g[:, *ix] = g[:, ix[1], ix[0]] = z["grams"]
            assert np.isfinite(g).all()
            yield name,g,[v[:32] for v in draw[i]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("plans", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--tag", choices=["primary", "70", "160", "qwen"], required=True)
    ap.add_argument("--count", type=int, default=26)
    a = ap.parse_args()
    rows = {q:{} for q in p.QUERIES}
    for k,g,samples in acquire(a.root, a.tag, a.plans,a.count):
        poll()
        for q, sample in zip(p.QUERIES, samples):
            rows[q][k] = measure(g,q,sample,a.tag=="qwen")
    summary = {q:summarize(list(r.values())) for q,r in rows.items()}
    for q,s in summary.items():
        z = s["chosen"]
        print(a.tag,q,s["depth"],z["n"],z["approved"],z["kendall"],z["direction"],
              z["released_miss_kendall"],z["released_miss_direction"])
    emit(a.out/("energy-"+a.tag+".json"), dict(rows=rows,summary=summary))


if __name__ == "__main__":
    assert __debug__
    main()
