"""Use the distinct query span. Keep every coefficient in both direction predictions."""
import argparse
from hashlib import sha256
import json
from math import fsum, sqrt
from pathlib import Path

import numpy as np

from repeated import positive, classes, rays
import orientation as o


def partition(g):
    same=classes(positive(g)[0])
    queries=[next(i for i in row if i>=64) for row in same if row[-1]>=64]
    hidden=[row for row in same if row[-1]<64]
    assert len(queries)>0
    return queries,hidden,same


def base(g,queries,hidden):
    h=g[np.ix_(queries,queries)]
    c=np.linalg.solve(np.linalg.cholesky(h),g[queries,:64])
    p=c.T@c
    a=g[:64,:64]
    w=a-p
    r=np.zeros(64)
    ix=[]
    for row in hidden:
        ix.append(row[0])
        r[row]=w[row[0],row[0]]
        assert r[row[0]]>0
    # Exact repeated query vectors have zero hidden part and all their inner
    # products are visible. Avoid assigning tiny numerical residues to them.
    p[r==0]=a[r==0]
    p[:,r==0]=a[:,r==0]
    stats=dict(n_query=len(queries),n_hidden=len(ix),n_active=int((r>0).sum()),
               hidden_share=float(r.sum()/np.trace(a)))
    if ix:
        q=w[np.ix_(ix,ix)]/np.sqrt(r[ix,None]*r[None,ix])
        ev=np.linalg.eigvalsh(q)
        assert ev[0]>1e-9
        stats["distinct_min_eig"]=float(ev[0])
        if len(ix)>1:
            u=q[np.triu_indices(len(ix),1)]
            stats["distinct_squared"]=float(np.mean(u*u))
            stats["distinct_signed"]=float(np.mean(u))
    active=np.nonzero(r>0)[0]
    if len(active)>1:
        q=w[np.ix_(active,active)]/np.sqrt(r[active,None]*r[None,active])
        u=np.clip(q[np.triu_indices(len(active),1)],-1,1)
        stats.update(squared=float(np.mean(u*u)),signed=float(np.mean(u)),max_abs=float(max(abs(u))))
    return p,r,stats


def grouped(g,p,r,hidden,a,b):
    c,d=o.p.vector(a),o.p.vector(b)
    z=np.zeros((64,len(hidden)))
    for j,row in enumerate(hidden):
        z[row,j]=sqrt(r[row[0]])
    h=p+z@z.T
    if len(hidden)<=1:
        assert np.allclose(h,g,rtol=1e-11,atol=1e-12*max(g.diagonal()))
        h=g
    rec=o.check(g,h,r,a,b)
    # Sum off-diagonal coefficients only across different residual classes.
    q=rec["lambda0"]
    u,v=c@z,d@z
    j=np.outer(u,v)+np.outer(v,u)-o.RHO*(q*np.outer(u,u)+np.outer(v,v)/q)
    rec["variance1"]=w=4*float(np.sum(np.triu(j*j,1)))
    m=rec["margin"]
    rec["risks"]={str(k):w/(w+k*m*m) if m>0 else 1. for k in o.DIMENSIONS}
    if len(hidden)<=1:
        assert w==0 and rec["actual"]==rec["approx"]
    return rec


def run(root,out):
    raw=(Path(__file__).parent/"rays.json").read_bytes()
    assert sha256(raw).hexdigest()==o.RAYS
    archive=json.loads(raw)
    results={}
    simple=[]
    exceptional=[]
    changed=[]
    for i,data in enumerate(archive):
        rays.poll()
        k=f"final-{i:02}"
        z,gs,digest=rays.read(root/"qwen"/(k+".json.gz"))
        assert z["idx"]==data["idx"]==i
        g=gs.sum(0)
        keys=o.members(data)
        queries,hidden,rows=partition(g)
        if len(rows)==68:
            h,r,test=o.separate(g)
            pairs=o.compare(g,h,r,keys)
            simple.extend(pairs.values())
            entry=dict(test=test,pairs=pairs)
        else:
            p,r,test=base(g,queries,hidden)
            pairs=o.compare(g,p+np.diag(r),r,keys)
            by_class={key:grouped(g[:64,:64],p,r,hidden,a,b)
                      for key,(a,b) in keys.items()}
            exceptional.extend(pairs.values())
            changed.extend(by_class.values())
            entry=dict(test=test,pairs=pairs,grouped=by_class,
                       duplicates=[row for row in rows if len(row)>1])
        entry["sha256"]=digest
        results[k]=entry
    assert len(archive)==26 and len(simple)+len(exceptional)==2040
    tests=[v["test"] for v in results.values() if "duplicates" not in v]
    summary={key:fsum(z[key] for z in tests)/len(tests)
             for key in ("squared","signed","q95","mean_abs","hidden_share")}
    summary["regular_panels"]=len(tests)
    summary["regular_tails"]=o.tails(summary["squared"],summary["signed"])
    groups=dict(archive=simple+exceptional,regular=simple,duplicates=exceptional,
                grouped=changed,combined=simple+changed)
    summary["directions"]={k:o.describe(v) for k,v in groups.items() if v}
    o.emit(out/"orientation-qwen.json",dict(summary=summary,panels=results))
    for name,x in summary["directions"].items():
        print(name,x["n"],x["good"],x["miss"],x["reject_good"],x["64"],x["1024"])


if __name__=="__main__":
    assert __debug__
    ap=argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("out",type=Path)
    args=ap.parse_args()
    run(args.root,args.out)
