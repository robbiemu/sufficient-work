"""Numerical rejection, offset retirement, and paid completion checks."""
import json
import numpy as np
import stacked as S
from numerics import pressure_edge,subnormal
from kv_cert_reference import dense_reference_bounds,reference_error_bounds

def cancellation(signed):
    # Fixtures from the directional numerics tests.
    k=np.zeros((1,32,128));v=np.zeros_like(k)
    k[0,:,:2]=1.;k[0,0,:2]=-1.
    k[0,1,:2]=[2.**-12,-2.**-12] if signed else [0,0]
    v[0,:,0]=1.;v[0,1,0]=-1.
    q=np.zeros((6,128));q[:,0]=65536 if signed else 51200;q[:,1]=-q[:,0]
    tail=np.zeros((1,128))
    ref=dense_reference_bounds(q,np.r_[k[0],tail],np.r_[v[0],tail])
    header=S.seal(k,v,8,3,0,6)
    data=S.setup(q,k,v,tail,tail,header)
    result={}
    for name in ('A_zero_1_1.5_70_5_-2_0','F_zero_1_1.5_70_-5_-2_0'):
        spec=S.policies(False)[name]
        out,y,event=S.plan(data,data[4](),spec,lambda:S.R.checked_dense(ref),
                           33*512,data[-1],1,ref)
        assert reference_error_bounds(y,ref)[1].max()<=out[6]
        assert out[1]==1 and out[0]==data[-1]+16384+8192+out[3]+event['dense_bytes']
        if signed:assert event['dense_bytes']==33*512
        else:assert event['retired'] and not event['dense_bytes']
        result[name]=dict(bill=out[0],bound=out[6],event=event)
    return result

if __name__=='__main__':
    print(json.dumps(dict(pressure=pressure_edge(),ghost=cancellation(False),
                          signed=cancellation(True),subnormal_rejected=subnormal()),indent=2))
