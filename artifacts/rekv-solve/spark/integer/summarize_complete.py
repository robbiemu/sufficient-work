from pathlib import Path
from hashlib import sha256
import json
import sys
import numpy as np

def summary(a):
    lo,mid,p95,hi=np.quantile(a,[0,.5,.95,1],method='higher')
    return dict(min=float(lo),mean=float(np.mean(a)),median=float(mid),
                p95=float(p95),worst=float(hi))

def stats(rows,kind,limit):
    arms=[r['results'][kind] for r in rows]
    res=[s['limits'][str(limit)] for s in arms]
    expanded=[len(s['opens'])+s['completion_tiles'] for s in res]
    fallback=[r['id'] for r,s in zip(rows,res) if s['completion_tiles']]
    out=dict(count=len(rows),unsupported_groups=sum(bool(s['initial_unsupported']) for s in arms),
             unsupported_tiles=summary([len(s['initial_unsupported']) for s in arms]),
             tiles=summary(expanded),total_tiles=sum(expanded),fallback_groups=fallback,
             max_pressure=max(s['pressure'] for s in res),
             max_directed_error=max(s['directed_dense_error'] for s in res))
    for name in ['logical','line_padded','no_reuse_stress']:
        ratio=np.array([s['billed'][name]/r['packed_best'] for r,s in zip(rows,res)])
        out[name]=dict(bytes=summary([s['billed'][name] for s in res]),
                       packed_ratio=summary(ratio),worst_id=rows[int(np.argmax(ratio))]['id'],
                       smaller_than_packed=int(np.count_nonzero(ratio<1.)))
    return out

def main():
    allrows=[]
    for path in map(Path,sys.argv[1:]):
        rows=[json.loads(x) for x in path.read_text().splitlines()]
        allrows+=rows
        print(json.dumps(dict(file=path.name,sha256=sha256(path.read_bytes()).hexdigest(),
              results={k+'_'+str(l): stats(rows,k,l) for k in ('affine','dyad') for l in (16,32)})))
    print(json.dumps(dict(file='joint',results={k+'_'+str(l):stats(allrows,k,l)
        for k in ('affine','dyad') for l in (16,32)})))

if __name__=='__main__':main()
