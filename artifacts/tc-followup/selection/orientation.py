"""Check a conditional orientation hypothesis on the frozen transfer and Qwen panels."""
import argparse
from collections import Counter
import json
from hashlib import sha256
from math import exp, log, sqrt, fsum
from pathlib import Path
import numpy as np

from energy_policy import acquire
from evaluate import emit, poll
import policy as p
import transfer_policy as tp

DIMENSIONS = (64,1024)
RHO = .8
RAYS = "b989f8f565820657b635c3923eba33661e13580693722657f842673c4f4c3b10"


def tails(a,b):
    out = {}
    for d in DIMENSIONS:
        t = 1/d
        assert -1 <= b <= 1 and 0 <= a <= 1
        kl = (0. if a<=t else log(d) if a==1 else
              a*log(a/t)+(1-a)*log((1-a)/(1-t)))
        out[str(d)] = dict(squared_tail=exp(-32*kl),
                            signed_two_sided=min(1.,1/(2016*d*b*b)) if b else 1.)
    return out


def separate(g):
    h = g[64:,64:]
    dots = g[:64,64:]
    chol = np.linalg.cholesky(h)
    coords = np.linalg.solve(chol,dots.T)
    visible = coords.T@coords
    a = g[:64,:64]
    diag = np.diag(a)
    residual = a-visible
    r = residual.diagonal().copy()
    assert np.isfinite(residual).all() and np.min(r)>0 and np.min(diag)>0
    gram = residual/np.sqrt(r[:,None]*r[None,:])
    e = np.linalg.eigvalsh(gram)
    assert min(e) > 1e-9
    w = gram[np.triu_indices(64,k=1)]
    a2,b = float((w*w).mean()),float(w.mean())
    data = dict(min_eig=float(e[0]),max_eig=float(e[-1]),condition=float(np.linalg.cond(h)),
                signed=b,squared=a2,mean_abs=float(abs(w).mean()),max_abs=float(abs(w).max()),
                q95=float(np.quantile(abs(w),.95)),min_rel=float((r/diag).min()),
                hidden_share=float(r.sum()/diag.sum()),tails=tails(a2,b))
    return visible+np.diag(r),r,data


def check(g,h,r,a,b):
    c,d = p.vector(a),p.vector(b)
    ref,x = p.cosine(g,c,d),p.cosine(h,c,d)
    assert ref is not None and x is not None and np.isfinite([ref,x]).all()
    xx = c @ h @ c
    yy = d @ h @ d
    q = sqrt(yy/xx)
    j = np.outer(c,d)+np.outer(d,c)-RHO*(q*np.outer(c,c)+np.outer(d,d)/q)
    m = 2*sqrt(xx*yy)*(x-RHO)
    assert abs(float((j*h).sum())-m)<1e-10*sqrt(xx*yy)
    v = 4*float(np.sum(np.triu(j*j*r[:,None]*r[None,:],1)))
    risks = {str(k):float(v/(v+k*m*m)) if m>0 else 1. for k in DIMENSIONS}
    return dict(actual=ref,approx=x,error=x-ref,good=ref>=RHO,lambda0=q,margin=m,
                variance1=v,risks=risks,overlap=len(set(a[:16])&set(b[:16])))


def compare(g,h,r,keysets):
    values = {}
    for name,(a,b) in keysets.items():
        assert len(set(a[:16]))==len(set(b[:16]))==16
        z = check(g[:64,:64],h,r,a,b)
        values[name] = z
    return values


def members(record):
    def group(pair):
        return [[i for i in range(64) if (val>>i)&1] for val in map(int,pair.split("-"))]
    return {pair:group(pair) for pair in record["entries"]}


def describe(seq):
    n = len(seq)
    errors = [z["error"] for z in seq]
    counts = {"n":n,"good":sum(z["good"] for z in seq),
              "positive":sum(z["approx"]>=RHO for z in seq),
              "miss":sum(z["approx"]>=RHO and not z["good"] for z in seq),
              "reject_good":sum(z["approx"]<RHO and z["good"] for z in seq),
              "mae":fsum(map(abs,errors))/n,
              "bias":fsum(errors)/n, "max_error":max(map(abs,errors))}
    for d in DIMENSIONS:
        released = [z for z in seq if z["risks"][str(d)]<=.05]
        counts[str(d)] = dict(n=len(released),wrong=sum(not z["good"] for z in released),
                   risk=sum(z["risks"][str(d)] for z in released))
    return counts


def run(base,tag,out,n):
    rays = (base.parent/"span"/"rays.json").read_bytes()
    assert sha256(rays).hexdigest()==RAYS
    raw = json.loads(rays)
    panels = {}
    for i,(k,x,_) in enumerate(acquire(base,tag,base.parent/"plans",n)):
        poll()
        g = x.sum(0)
        h,r,test = separate(g)
        if tag=="qwen":
            assert k==f"final-{i:02}"
            keys = members(raw[i])
        else:
            keys = {}
            for q in p.QUERIES:
                f = p.order(p.score(g,q))
                for method,idx in tp.indices(tp.MODELS[tag]).items():
                    a = p.order(p.score(x[idx].sum(0),q))
                    keys[method+"-"+q] = a,f
        pairs = compare(g,h,r,keys)
        panels[k] = dict(test=test,pairs=pairs)
    tests = [d["test"] for d in panels.values()]
    summary = {k:fsum(z[k] for z in tests)/len(tests)
               for k in ("squared","signed","q95","mean_abs","hidden_share")}
    summary["tails"] = tails(summary["squared"],summary["signed"])
    summary["condition_max"] = max(z["condition"] for z in tests)
    summary["min_eigenvalue"] = min(z["min_eig"] for z in tests)
    if tag=="qwen":
        summary["directions"] = {"archive":describe([z for t in panels.values() for z in t["pairs"].values()])}
        if n==26:
            assert summary["directions"]["archive"]["n"]==2040
    else:
        summary["directions"] = {j:describe([t["pairs"][j] for t in panels.values()]) for j in keys}
    print(tag,summary["squared"],summary["signed"],summary["tails"])
    for j,v in summary["directions"].items():
        print(j,v["n"],v["good"],v["positive"],v["miss"],v["reject_good"],
              *(str(v[str(i)]["n"])+"/"+str(v[str(i)]["wrong"]) for i in DIMENSIONS))
    emit(out/("orientation-"+tag+".json"),dict(summary=summary,panels=panels))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("--tags",nargs="+",choices=["70","160","qwen"],default=["70","160","qwen"])
    ap.add_argument("--n",type=int,default=26)
    args = ap.parse_args()
    for tag in args.tags:
        run(args.root,tag,args.out,args.n)
