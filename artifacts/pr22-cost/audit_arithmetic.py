"""Independent BF16 and service check. Run with the path to the compiled library."""
import sys
from bisect import bisect_left
import numpy as np
import products, service
from collections import Counter
from products import Engine
if not __debug__:
    raise RuntimeError("Enable assertions")
libpath=sys.argv[1]
eng=Engine(libpath,None)
# Independent nearest scale via binary search in the sorted 31743 positive finite half values, in units of 2^-133.
half=[0]+[int(float(v)*(2**133)) for v in np.arange(1,0x7c00,dtype=np.uint16).view(np.float16)]
def scale(peak, d):
    if not peak: return 1<<133
    pos=bisect_left(half,(peak+d-1)//d)
    i=min((k for k in [pos-1,pos] if 1<=k<len(half)),key=lambda k:(abs(peak-d*half[k]),k&1))
    return half[i]
def nearest(z,d,p):
    q,r=divmod(abs(z),d)
    return (1 if z>=0 else -1)*min(p,q+(2*r>d or (2*r==d and q%2)))
def lift(v): return int(float(v)*(2**133))
def quant(row,p,d):
    s=scale(max(map(abs,row)),d)
    return [s*nearest(v,s,p) for v in row]
def extrema():
    values=(np.arange(0x7f80,dtype=np.uint32)<<16).view(np.float32)
    pairs=np.column_stack((values,-values))
    for p,d in [(7,7),(7,8),(127,127)]:
        step, units=products.repair.scales(values.astype(np.float64),d)
        out=np.empty(pairs.shape,np.int8)
        for i in range(0,len(values),8192):
            part=pairs[i:i+8192]
            assert eng.lib.encode_full(part,step[i:i+8192],*part.shape,p,out[i:i+8192])==0
        for v, got_unit, (lo,hi) in zip(values,units,out):
            z=lift(v)
            s=scale(z,d)
            assert s==int(got_unit)<<109
            assert lo==nearest(z,s,p) and hi==-nearest(z,s,p)
    print('Extrema',len(values)*3,'scale decisions;',len(values)*6,'signed codes')
def reference(W,X):
    W=[list(map(lift,row)) for row in W.tolist()]
    X=[list(map(lift,row)) for row in X.tolist()]
    xq=[quant(x,127,127) for x in X]
    ref=[[[0,0],[0,0]] for i in range(0,len(W),64)]
    def dot(a,b): return sum(x*y for x,y in zip(a,b))
    for i,w in enumerate(W):
        if not any(w): continue
        for option in range(2):
            wq=quant(w,7,7+option)
            for j,x in enumerate(X):
                res=dot(w,x)-dot(wq,xq[j])
                ref[i//64][option][j//32]+=res*res
    return ref
def cases():
    w=np.zeros((64,16),np.float32); x=np.zeros_like(w)
    w[0,:2]=(8,1); x[32,1]=127
    yield 'tie',w,x
    yield 'high-sum',np.full_like(w,-255*2.**26),np.full_like(x,255*2.**24)
    M=255*2.**120; tiny=2.**-133
    a=w.copy(); b=x.copy()
    a[0]=0; b[32]=0
    a[:2,:3]=[M,tiny,-M]
    b[[0,32],:3]=[M,tiny,M]
    yield 'cancel',a,b
    a[2,2]=-tiny; b[1,2]=tiny; b[44,2]=tiny
    a[5,1]=M; b[2,1]=M
    yield 'mixed-one-tick-max',a,b
    rng=np.random.default_rng(713)
    a=rng.integers(-127,128,size=(192,16)).astype(np.float32)
    b=rng.integers(-127,128,size=(64,16)).astype(np.float32)
    yield 'three-tiles',a,b
    signs=np.where(b<0,1,-1)
    b=np.ldexp(b, signs*26)
    a=np.ldexp(a,np.where(a<0,22,-2))
    yield 'three-tiles-exponents',a,b
def check():
    tested=Counter()
    for tag,w,x in cases():
        ref=reference(w,x)
        n=len(ref); assert n==len(w)//64
        # Run bounds first to force separate arithmetical paths (inc. code checking).
        W=eng.weights(w); X=eng.inputs(x)
        for mode in ('bounds','exact'):
            rows,detail=eng.run(W,X,mode)
            for rr,gg in zip(ref,rows):
                for o,z in zip(rr,gg):
                    for v,(c,e) in zip(o,z):
                        assert abs(v-c)<=e, (tag,v,c,e)
                        assert (mode!='exact' or e==0)
                        tested[mode]+=1
                        if mode=='bounds' and c==0 and v>0: tested['zero-missed']+=1
        print(tag,detail['route'],max(v.bit_length() for rr in ref for opt in rr for v in opt))
        table=[]
        for mask in range(1<<n):
            a,b=[sum(row[(mask>>i)&1][j] for i,row in enumerate(ref)) for j in (0,1)]
            table.append((a,mask,b))
        qs=sorted({b+offset for a,m,b in table for offset in (-1,0,1)}|{0})
        for method in service.METHODS:
            # Two query orders, repeating cached answers after possible fallback.
            for budgets in (qs,qs[::-1]):
                svc=service.Service(method,eng,w,x,{},'toy',lambda:None)
                for B in budgets+budgets:
                    best=min(((a,m) for a,m,b in table if b<=B),default=None)
                    exp=None if best is None else (best[1],None if method in service.MASK_ONLY else best[0])
                    got=service.undo(svc.ask(B),n)
                    if method=='float':
                        tested['float']+=1
                        tested['float-mismatches']+=int(got!=exp)
                    else:
                        assert got==exp, (tag,method,B,exp,got)
                        tested['certified']+=1
                    tested[method+'-fallback']+=int(svc.fallback==svc.index)
    assert tested["float-mismatches"] and tested["zero-missed"]
    assert tested["bounded_cost-fallback"] and tested["global-fallback"]
    assert tested["certified"] == (len(service.METHODS)-1)*tested["float"]
    print(dict(tested))
extrema()
check()
