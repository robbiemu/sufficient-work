"""A lower bound for all dyadic terminal partitions and arbitrary row peeling."""
import argparse
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import gzip
import json
from pathlib import Path

import numpy as np

import screen as sc


def upper_log_lattice(vals,scale):
    with localcontext() as ctx:
        ctx.prec=55
        ctx.rounding=ROUND_FLOOR
        unit=Decimal(128).sqrt().next_minus()*Decimal(2**(-scale))
        assert unit>0
        ctx.rounding=ROUND_CEILING
        def one(x):
            assert 0<x<=1
            l=min(Decimal(0),Decimal.from_float(float(x)).ln().next_plus())
            return int((l*unit).to_integral_value(rounding=ROUND_CEILING))
        return np.fromiter((one(x) for x in vals),np.int64,len(vals))


def partition(k, q, piv, logt, logu, mode):
    m,d=k.shape
    heads=len(q)
    top=max(n for _,n in sc.ref.dyadic_roots(m))
    def eqbound(x, v):
        """Raw row count including full revelation on an empty set."""
        return np.sum(x>v,axis=1)
    results={}
    prev=None
    prices=np.array([0,128,256,512],dtype=np.int64)
    for e in range(top.bit_length()):
        w=1<<e
        n=m//w
        sort=np.sort(k[:n*w].reshape(n,w,d),axis=1)
        if mode=='actual':
            lu=np.sort(logu[:n*w].reshape(n,w),axis=1)
        else:
            lu=0
        floor=np.zeros(n,dtype=np.int64)
        for j in range(heads):
            qj=q[j]
            signed=np.where(qj>=0,sort[:,::-1],sort)*qj
            b=signed.sum(axis=2)
            threshold=int(piv[j])+lu
            if mode!='pivot':
                threshold=threshold+int(logt[j])
            assert np.all(b[:,:-1]>=b[:,1:])
            floor=np.maximum(floor,eqbound(b,threshold))
        if prev is not None:
            floor=np.maximum(floor,prev[0][:2*n].reshape(n,2).sum(1))
        price=np.minimum(prices[:,None]+256*floor,256*w)
        if prev is not None:
            price=np.minimum(price,prev[1][:,:2*n].reshape(len(prices),n,2).sum(2))
        results[w]=(floor,price)
        prev=floor,price
    roots=sc.ref.dyadic_roots(m)
    cash=sum((results[w][1][:,lo//w] for lo,w in roots),start=np.zeros(len(prices),dtype=np.int64))
    ans=dict(mode=mode,totals_B=dict(zip(map(str,prices),map(int,cash))),
             no_partition_raw_floor=sum(int(results[w][0][lo//w]) for lo,w in roots))
    ans['fixed_width_B']={}
    for w,(raw,pr) in results.items():
        if w<=128:
            assert m%w==0
            cost=np.minimum(prices[:,None]+256*raw,256*w).sum(axis=1)
            ans['fixed_width_B'][str(w)]=dict(raw_floor=int(raw.sum()),total=list(map(int,cost)))
    return ans


def main():
    p=argparse.ArgumentParser()
    p.add_argument('capture',type=Path);p.add_argument('out',type=Path)
    args=p.parse_args()
    hfile=sc.REPO/'artifacts/kv-cache-reuse/rolling-generalization/index/rows/smollm3/pg19-65536/layer_17.json.gz'
    with gzip.open(hfile) as f:
        refs=json.load(f)['rows']
    split=json.loads((sc.REPO/'artifacts/kv-cache-reuse/rolling-pilots/split-prefix/actual_22.json').read_bytes())
    with np.load(args.capture,allow_pickle=False) as cap:
        k,ks=sc.integer_bf(cap['k'][:,0])
        qs,qscl=sc.integer_bf(cap['q'][[0,-1],:4])
    scale=ks+qscl
    assert sc.digest(args.capture)==refs[0]['input_sha256']==refs[1]['input_sha256']
    assert int(np.abs(k).max())*int(np.abs(qs).max())*128*4<2**63
    output=[]
    for i,(q,r,s) in enumerate(zip(qs,refs,[split[0],split[-1]])):
        m,n=r['m'],r['n']; lev=np.array(s['stops']); taus=sc.ref.GRID[lev]
        score=q@k[:n].T
        assert np.array_equal(score.argmax(1),s['funded_pivot_winners'])
        pivot=score.max(1)
        ident=tuple(r[f] for f in ('model','workload','nominal','layer','group','position'))
        tape=sc.ref.ClockForest(sc.ref.dyadic_roots(m),sc.ref.seed_for(ident,0)).complete(m)
        assert sc.hashlib.sha256(tape.astype('<f8').tobytes()).hexdigest()==r['replicas'][0]['shared_mark_sha256']
        logu,logt=upper_log_lattice(tape,scale),upper_log_lattice(taus,scale)
        res=dict(offset=r['offset'],tail_B=256*(n-m),split_B=s['paid_K_B'],signed_B=s['signed_K_B'])
        for mode in ('pivot','U1','actual'):
            res[mode]=partition(k[:m],q,pivot,logt,logu,mode)
            print(i,mode,res[mode]['totals_B'],flush=True)
        output.append(res)
        args.out.write_text(json.dumps(output,indent=2)+'\n')


if __name__=='__main__':
    main()
