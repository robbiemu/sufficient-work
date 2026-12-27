"""Find positivity failures and exact duplicate rows, without changing any Gram."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
import numpy as np
from measure_rays import poll, read, paid


def inspect(g):
    n=len(g)
    m,scale=paid.packed_integer(g)
    assert np.array_equal(m,m.T)
    d=np.diag(g)
    assert min(d)>0
    a=g/np.sqrt(d[:,None]*d[None,:])
    near=[(i,j,float(a[i,j]),float(np.max(np.abs(g[i]-g[j]))))
          for i in range(n) for j in range(i) if abs(a[i,j])>.999999]
    rows={}
    for i,x in enumerate(m):
        rows.setdefault(tuple(x),[]).append(i)
    ids=[r[0] for r in rows.values()]
    e=np.linalg.eigvalsh(a)
    part=g[np.ix_(ids,ids)]
    try:
        paid.positive(part)
        result="proved"
    except (AssertionError, np.linalg.LinAlgError) as err:
        result=type(err).__name__
    return dict(minimum=float(e[0]),next=float(e[1]),near=near,
                classes=[s for s in rows.values() if len(s)>1],compressed=result)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("src",type=Path)
    ap.add_argument("out",type=Path)
    args=ap.parse_args()
    results=[]
    for i in range(26):
        poll()
        z,g,digest=read(args.src/f"final-{i:02}.json.gz")
        full=g.sum(0)
        head=inspect(g[0])
        combined=inspect(full)
        h=full[64:,64:]
        c=full[:64,64:]
        iid=np.unique(h,axis=0,return_index=True)[1]
        small=None
        try:
            d=np.linalg.solve(np.linalg.cholesky(h[np.ix_(iid,iid)]),c[:,iid].T)
            res=full[:64,:64]-d.T@d
            w=np.diag(res)
            if min(w)>0:
                small=float(np.linalg.eigvalsh(res/np.sqrt(w[:,None]*w[None,:]))[0])
        except np.linalg.LinAlgError:
            pass
        results.append(dict(i=i,sha256=digest,head=head,full=combined,res_min=small))
        if small is None or small<=1e-9 or any(z["classes"] or z["compressed"]!="proved" for z in (head,combined)):
            print("exception",i,small,len(iid),head["compressed"],combined["compressed"],len(head["classes"]),len(combined["classes"]),flush=True)
    raw=(json.dumps(results,sort_keys=True,allow_nan=False,separators=(",",":"))+"\n").encode()
    with args.out.open("xb") as f:
        f.write(raw)
    print("diagnosed",len(results),sha256(raw).hexdigest())


if __name__=="__main__":
    assert __debug__
    main()
