"""Initial-only optimal sequence under a proxy rounding prior."""
from pathlib import Path
import ctypes,itertools,os
import numpy as np
from functools import lru_cache
def specs():
    for scale in [1,0]:
        for keep,wt,spread,raw in itertools.product([5,8],[0,.5,1],[.5,1.],[True,False] if scale else [True]):
            key='_'.join(map(str,('FR','zero',scale,1.5 if scale else 0,70,keep,wt,spread,int(raw))))
            yield key,dict(adaptive=False,reserve=keep,hard=(scale,wt,spread,raw))
@lru_cache(None)
def library():
    p=Path(__file__).resolve().parent
    loc=p/"risk.so"
    if not loc.exists():loc=p/"risk.dylib"
    lib=ctypes.CDLL(os.getenv("REKV_RISK_LIB",str(loc)))
    lib.opt.argtypes=[ctypes.c_int]+[ctypes.c_void_p]*5
    lib.opt.restype=None
    return lib
def plan(hard,x,cut,dis,g,rel,candidate,rem):
    _,weight,spread,raw=hard
    base,_,_,_,_,V,_,A,B,C,_,_=x
    z=base[0];ym=base[1]/z[:,None]
    counts=np.exp2(np.floor(np.log2(np.maximum(2.**-126,abs(ym))))-7)/V
    big=counts.max(1)
    lower=np.sqrt(np.maximum(0,(counts**2).sum(1)-big**2)/12)
    upper=np.sqrt(lower**2+.25*big**2)
    target=(1-weight)*cut+weight*(.5*upper+.5*lower)
    half=.5*spread*(upper-lower)
    lo=target-half;hi=target+half
    if not (lo<hi).all():raise ValueError("degenerate cut prior")
    if raw:
        gg=(A+B*dis[:,None])/(V*z[:,None]);offset=C/(V*z)
    else:gg=g/rel[:,None];offset=C/(V*z*rel)
    score=np.ascontiguousarray(gg[:,candidate])
    residual=gg[:,rem].sum(1)+offset
    out=np.empty(len(candidate),np.int32)
    assert 0<len(out)<=16 and score.shape==(6,len(out))
    arrays=[score,residual,lo,hi]
    assert all(v.dtype==np.float64 and v.flags.c_contiguous and np.isfinite(v).all() for v in arrays)
    library().opt(len(out),*(v.ctypes.data for v in arrays+[out]))
    assert np.array_equal(np.sort(out),np.arange(len(candidate)))
    return candidate[out]
