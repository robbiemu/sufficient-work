"""Small independent integer references for the common dyadic pipeline."""
from pathlib import Path
import sys
import numpy as np

import repair as core
import centers
import dyadic as dy


def bfloat(a):
    v=np.ascontiguousarray(a,dtype=np.float32)
    return (v.view(np.uint32)&np.uint32(0xffff0000)).view(np.float32)


def data(lib,w,x):
    a,b=core.split(lib,w,7),core.split(lib,x,127)
    for obj,f in [(a,centers.weights),(b,centers.activations)]:
        raw,(q,s,desc)=f(obj.raw)
        assert desc==obj.report
        assert np.array_equal(np.stack(obj.words),np.stack(q))
        assert np.array_equal(obj.units,np.stack(s))
        back=np.ldexp(np.ldexp(obj.hi,obj.info[:,1,None])+obj.lo,obj.info[:,0,None])
        assert np.array_equal(raw,back)
    y,unit,_=dy.exact_target(w.astype(float),x.astype(float))
    dots=centers.dense_ref(a.words,b.words).astype(np.int32)
    base=centers.costs(y,unit,dots,a.units,b.units)
    prev=None
    for route in ("compact","repair","force"):
        out,e,res=core.product(lib,a,b,route)
        assert e==unit
        if prev is not None:
            assert np.array_equal(out,prev)
        assert all(y[i,j]==core.at(out[i,j]) for i,j in np.ndindex(y.shape))
        assert core.costs(lib,out,e,dots,a,b)==base
        centers.raw_check(w,x,core.Sample(out),e)
        if route=="repair":
            assert (res["used"]=="repair")== (128*a.n+len(w)*b.n<=w.size)
        prev=out
    return y.size,a.n,b.n,e


def run(lib):
    rng=np.random.default_rng(411)
    cases=[]
    for k in (16,96,512):
        z=np.zeros((64,k),np.float32)
        cases.append((z,z.copy()))
        a=np.tile(np.arange(16,dtype=np.float32)*.5,(64,k//16))
        cases.append((a,-a[:,::-1].copy()))
        for level in (7,14,21):
            def draw():
                return bfloat(np.ldexp(rng.uniform(-1,1,(64,k)),rng.integers(-level,1,(64,k))))
            cases.append((draw(),draw()))
    p=np.ones((64,128),np.float32)
    p[:,0]=2**-26
    p[0,9]=-2**-26
    cases.extend([(p,p),(p,-p),(p,np.ones_like(p)),(np.ones_like(p),p)])
    z=np.ones((64,128),np.float32)
    z[0,1]=2**-26
    cases.append((z,-z))
    # 1024 maximum magnitude terms per cell would still fit the accumulator.
    a=np.ones((64,16),np.float32)*2**-20
    a[:,0]=2**-28
    cases.append((a,a))
    done=0
    stats=[]
    for w,x in cases:
        try:
            info=data(lib,w,x)
        except core.Fallback:
            continue
        done+=1
        stats.append(info)
    assert done>=len(cases)-2
    assert any(a and b for _,a,b,_ in stats)
    # Inputs outside the format and values outside the stated BF16 domain.
    for j,v in enumerate([2**-120,2**-133,.1,float("inf"),float("nan")]):
        w=np.ones((64,64),np.float32)
        w[0,0]=v
        try:
            core.split(lib,w,7)
        except (core.Fallback,ArithmeticError) as err:
            assert isinstance(err,core.Fallback)==(j<2)
        else:
            raise AssertionError(v)
    # Explicitly stress all four limbs with either sign and carry.
    a=core.split(lib,p,7)
    b=core.split(lib,p,127)
    dots=np.full((2,64,2,64),12345,np.int32)
    for z in (0,1,-1,(1<<64)-1,-((1<<64)+1),(1<<118)-1,-((1<<118)-1)):
        out=np.empty((64,64,2),np.uint64)
        out[:]=[z%(1<<64),(z>>64)%(1<<64)]
        y=np.full((64,64),z,dtype=object)
        assert core.costs(lib,out,-48,dots,a,b)==centers.costs(y,-48,dots,a.units,b.units)
    print("maps",done,"of",len(cases),"entries",sum(s[0] for s in stats),"x 3 routes")
    print("largest nonzero digit counts",max(s[1] for s in stats),max(s[2] for s in stats))
    print("5 domain boundaries, 7 signed carry cases, exact targets and costs passed")


if __name__=="__main__":
    run(core.load(Path(sys.argv[1])))
