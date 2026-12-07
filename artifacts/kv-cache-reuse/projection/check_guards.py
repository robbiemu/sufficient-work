"""Finite BF16 inputs exercising guarded exact completion and skipped snapshots."""
import hashlib,json
from pathlib import Path
import numpy as np
import cert_projection as c
import compact_projection as cp

def run(name,q,k,v,pool,want,check):
    st,cap=c.seal(v[:pool])
    out,snapshot=c.execute(q,k,v,pool,st,cap,[],False)
    assert out['fallback'] and snapshot is None and max(out['bound'])<=.05
    assert check(out)
    print(name,out['fallback_reason'],max(out['bound']),flush=True)
    return out

n=129
q=np.zeros((6,128)); k=np.zeros((n,128));v=np.zeros_like(k)
run('all-zero RMS',q,k,v,128,None,lambda r:r['output_sha']==c.hashes(q.astype('<f8')))
run('no sealed rows',q,k[:1],v[:1],0,None,lambda r:r['output_sha']==c.hashes(q.astype('<f8')))
q[:,0]=2.**60;q[:,1]=1.;k[:,0]=2.**60;k[0,1]=128.;v[0,0]=1.
row=run('large shared score offset',q,k,v,128,None,lambda r:True)
from retained_rms import retained_value
lo,hi=c.ci.norm_bounds(v);x,e=retained_value(q,k,v,lo,max(hi),np.zeros(6))
ref=np.exp(np.sqrt(128))/(np.exp(np.sqrt(128))+128)
assert abs(x[0,0]-ref)<1.e-10 and x[0,0]>.99 and c.hashes(x.astype('<f8'))==row['output_sha']
v.fill(0.);v[:128:2,0]=2.**126;v[1:128:2,0]=-2.**126
q.fill(0.);k.fill(0.); assert c.seal(v[:128])[0] is None
run('unrepresentable spectral field',q,k,v,128,None,lambda r:r['fallback_reason']=='dense-only sealed header')
peak=1.5*2.**127;center=np.full((1,128),-peak);code=np.zeros((1,1,128),dtype='u1');code[:,:,0]=200
keep=np.zeros((1,128),bool);keep[0,0]=True;paid=np.full((1,128),peak)
with np.errstate(all='ignore'):
    assert c.harvest(q,code,keep,paid,center) is None
    assert cp.capture(code,q,keep,paid,center,None) is None
print('unrepresentable retained mean skips the snapshot')
# A zero-weight-scale region is harmless after identifying the full norm lower.
q[:,0]=128.;k[:128,0]=16.;v=np.zeros_like(k);v[-1,1]=1.
row=run('signal below exponential floor',q,k,v,128,None,lambda r:True)
assert max(row['bound'])<=.05
