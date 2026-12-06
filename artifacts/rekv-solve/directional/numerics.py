"""Boundary/coverage fixtures for the frozen directional replay."""
from decimal import Decimal,localcontext
import numpy as np
import reader as r
from kv_cert_reference import dense_reference_bounds,reference_error_bounds

def pressure_edge():
    z=np.full(6,0.5615589639501127)
    scale=0.9210426035519519
    zero=np.zeros(6);a=np.zeros(128)
    au=np.full(6,0.02586098651022741)
    _,_,pressure,ok=r.issue(z,np.zeros((6,128)),au,zero,zero,zero,scale,1.,a)
    assert ok and np.all(pressure<=r.down(.05))
    # When the guard passes, t/scale <= down(.05) is an independent bound.
    capped=np.minimum(pressure,r.down(.05))
    assert np.all(capped<=r.down(.05))
    return dict(passed=bool(ok),reported=float(pressure[0]),capped=float(capped[0]))

def quotient_check():
    with localcontext() as ctx:
        ctx.prec=90
        d=np.r_[np.geomspace(1.e-5,249.,160),r.down(250.)]
        f=r.up(r.up(r.exp_bounds(d,d)[1]-1)/d)
        g=r.up(r.up(f-1)/d)
        for a,b,c in zip(d,f,g):
            a=Decimal.from_float(float(a))
            ex=a.exp()
            assert Decimal.from_float(float(b))>(ex-1)/a
            assert Decimal.from_float(float(c))>(ex-1-a)/(a*a)
    return len(d)

def cancellation(trial):
    k=np.zeros((1,32,128));v=np.zeros_like(k)
    k[0,:,:2]=1.;k[0,0,:2]=-1.
    k[0,1,:2]=[2.**-12,-2.**-12] if trial else [0,0]
    v[0,:,0]=1.;v[0,1,0]=-1.
    q=np.zeros((6,128));q[:,0]=65536 if trial else 51200;q[:,1]=-q[:,0]
    z=np.zeros((1,128))
    data=r.prepare(q,k,v,z,z,r.seal(k,v,8,3,0),{},0)
    st,_,_=data[2](data[0],np.array([0]),np.array([False]))
    ref=dense_reference_bounds(q,np.r_[k[0],z],np.r_[v[0],z])
    if trial:assert st[0][0]<0
    else:assert not data[1](st)[3] and st[2][0]>1.
    found={}
    for mode in ['QU','FR','VU','OU']:
        cost,y=r.replay(data,0,mode,.00005,0,2,complete=lambda:r.checked_dense(ref),dense_bytes=33*512)
        bound=reference_error_bounds(y,ref)[1]
        assert bound.max()<=cost[6] and cost[9]['dense_completion']==33*512
        found[mode]=dict(bill=cost[0],dense_bytes=cost[9]['dense_completion'],bound=cost[6])
    return dict(initial_A=float(data[0][2][0]),remaining_A=float(st[2][0]),mass=float(st[0][0]),policies=found)

def subnormal():
    q=np.zeros((6,128));k=np.zeros((2,128));v=np.zeros_like(k)
    v[1,0]=2.**-133
    ref=dense_reference_bounds(q,k,v)
    try:r.checked_dense(ref)
    except ArithmeticError:return True
    raise AssertionError("unrepresentable target was accepted")

if __name__=='__main__':
    import json
    print(json.dumps(dict(pressure=pressure_edge(),exp_grid=quotient_check(),ghost=cancellation(False),
                          signed=cancellation(True),subnormal_rejected=subnormal()),indent=2))
