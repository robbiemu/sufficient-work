"""Boundary probes. Pass the compiled strict library as the first argument."""
import sys
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import replay_tc_t2_certified as d
import replay_tc_t2_reuse as r
import check_tc_t2_cache as k
from exact_tc_t2_fallback import score_bounds

lib=d.load_kernel(Path(sys.argv[1]))
F=lambda x: Q(float(x))
def row(size,*data):
    a=np.zeros(size,dtype=np.float32)
    a[:len(data)]=data
    return a

print('Rounded logit-span boundary, 256 plus 2^-45')
for d0 in (16, 1024):
    W=np.array([row(d0,1),row(d0,0,-2.**-13)])
    for tiny in (np.float32(2.**-32),np.nextafter(np.float32(2.**-32),np.float32(1))):
        x=row(d0,256,tiny); X=x[None,:]
        d.validate(W,X,np.array([0]))
        for mode in ('fp32','fp64'):
            z,rad=d.logits(lib,mode,W,X,d.max_norm(W))
            exactspan=F(z[0,0])-F(z[0,1])
            measured=z[0,0]-z[0,1]
            assert exactspan>256
            ok=lib.masses(*z.shape,z)==0
            assert ok==(tiny==2.**-32)
            print(d0,mode,'increment',exactspan-256, 'measured',measured,'pass',ok)
            if ok:
                for y,t in ((0,0),(0,1),(1,1)):
                    p=d.masses(lib,mode,W,X,np.array([y]),d.max_norm(W))
                    q=d.masses(lib,'fp64',W,X,np.array([t]),d.max_norm(W))
                    raw,l,h=d.score(p,q,np.array([y]),np.array([t]),*d.features(X,X))
                    a,b,f=d.exact_products(W,x,x)
                    u,v=score_bounds(a,b,y,t,f,896)
                    assert F(l.item())<=u<=v<=F(h.item())
                    if mode=='fp32': k.read(lib,W,x,x,x,1,y,t)
print('Exact radius 16 at D=32, all classes have a common huge offset')
W=np.tile(row(240,2048),(4,1))
v=row(240,2048);V=v[None,:];wm=d.max_norm(W)
for entry in [np.nextafter(np.float32(2048),np.float32(0)),2048,np.nextafter(np.float32(2048),np.float32(4096))]:
    x=row(240,entry); X=x[None,:]
    y=np.array([0]); t=np.array([1])
    d.validate(W,X,y);d.validate(W,V,t)
    z,rad=d.logits(lib,"fp32",W,X,wm)
    assert rad[0]==entry/128
    S=-(float(entry)*2048/4)
    cuts=np.array([[np.nextafter(S,-np.inf), S, np.nextafter(S,np.inf),0.]])
    answer=d.execute(lib,'fp32',W,X,y,V,t,cuts)
    assert answer['flags'].tolist()==[[[True,False,False,False]]]
    assert answer['repairs']=={'rational':3,'decimal':0}
    assert bool(np.isfinite(answer['bounds'][0].item()))==(entry<2048)
    try:
        r.candidate(lib,W,X,y,wm)
    except ArithmeticError as exc:
        assert str(exc)=='unsupported candidate radius' and entry>=2048
        event='stops'
    else:
        assert entry<2048
        k.read(lib,W,x,x,v,2,0,1)
        event='ok'
    print('candidate',float(entry),'radius',rad.item(),'initial pending',answer['pending'].tolist(),'compact',event)
print('Zero score, single class, signed zeros')
W=np.array([row(16)]); X=np.array([row(16)]); y=np.array([0]);V=-X
cuts=np.array([[np.nextafter(0.,-np.inf), -0., 0., np.nextafter(0.,np.inf)]])
for mode in ('fp32','fp64','bf16'):
    a=d.execute(lib,mode,W,X,y,V,y,cuts)
    print(mode,a['bounds'][0].item(),a['bounds'][1].item(),a['flags'].tolist())
    assert a['flags'].tolist()==[[[True,False,False,False]]]
print('Single positive reduction at 200,000 classes')
z=np.full((1,200000),-256.0)
z[0,0]=0
assert lib.masses(*z.shape,z)==0
lo=F(z[0,-1])
total=z.sum(axis=1)[0]
assert abs(F(total)-(1+lo*199999))<Q(1,2**35)
print('minimum normalized product surrogate',float(lo*lo/Q(200000**2)),'minimum double normal',np.finfo(np.float64).tiny)
print('passed')
