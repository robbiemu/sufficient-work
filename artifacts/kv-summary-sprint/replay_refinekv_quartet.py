from fractions import Fraction as F
from math import isqrt
Q=10**18
S=F(isqrt(128*Q*Q),Q)
assert S*S<128<(S+F(1,Q))**2
# Rational exponential for nonnegative x.
def eb(x):
 t=acc=F(1)
 for j in range(1,61):
  t=t*x/j
  acc+=t
 return acc,acc+t*x/(61-x)
def md(q,c):
 a=q*c/(S+F(1,Q));b=q*c/S
 e=(eb(a)[0],eb(b)[1])
 return tuple(16*(y+1/y-2) for y in e), tuple(32*(y-1)/(y+1) for y in e)
def rational_oracle(i,h,r):
 q=F(249+i,32)
 m,d=md(q,8); n,u=md(q,F(9,2))
 light=h==i%4
 def farg(rho):
  l=eb(q*rho/(S+F(1,Q)))[0];v=eb(q*rho/S)[1]
  return tuple(k-1/k for k in (l,v))
 aa,bb=farg(8),farg(F(9,2))
 a=(1 if light else 16)*r
 return tuple((a*aa[j]*16+bb[j]*16*4*r)/(1024*r+1+a*m[1-j]+4*r*n[1-j]) for j in range(2))
def bounds(r):
 L=[];U=[]
 for i in range(249,255):
  q=F(i,32)
  m,d=md(q,8)
  n,u=md(q,F(9,2))
  z=1024*r+1+16*r*m[0]
  M=4*r*n[1]; D=4*r*u[1]
  U.append(2*(M/(z+M)+D/z))
  t=F(1,40)
  wA=(1-t)*m[0]+d[0]+t*m[0]/16
  wB=n[0]+u[0]
  assert wA>=wB
  L.append(t*(1024*r+1+r*m[1]+4*r*n[1])/wB)
 assert max(U)<F(1,20)
 allowance=int(max(L)); worst=32*r-4*allowance; mean=26*r-F(5,2)*allowance
 return allowance,worst,mean
import sys
sys.path.insert(0,"scripts")
import numpy as np
from kv_refinekv_rescore import Group,Header,Reader
from kv_cert_reference import dense_reference_bounds,reference_error_bounds
from math import sqrt
from kv_refinekv_rescore import MA,MT,RA,RB
def controls(g,pair):
 m=np.ldexp(g.coeff[RA],g.exponent)
 d=g.coeff[RB]/g.vhi
 a=g.coeff[MA]
 z=a.sum(axis=1,keepdims=True)+g.suffix.mass[0].sum(axis=1,keepdims=True)
 T=z+m.sum(axis=1,keepdims=True); zmid=(z+T)/2
 zstar=z+(g.raw.mass[0]-a).sum(axis=1,keepdims=True)
 t=.025
 scores={
 'mass-only/T':m/T,'mass-only/Z':m/z,
 'final_chord':(m+d)/T,
 'mid_chord':m/T+d/zmid,
 'necessary@zero_gain':((1-t)*m+d)/z,
 'necessary@half_gain':((1-t/2)*m+d)/zmid,
 'final_ORACLE':(m+d)/zstar,
 'necessary_ORACLE':((1-t)*m+d+t*(g.raw.mass[0]-a))/zstar,
 }
 orders={name:np.argsort(-s.max(axis=0),kind='stable') for name,s in scores.items()}
 if pair:
  n=g.npages
  prefix=np.arange(n//2)
  bins=np.arange(n//2,n).reshape(4,-1)
  orders['balanced']=np.r_[prefix,bins.T.flatten()]
  needed=n//8-limit
  orders['serve_in_turn']=np.r_[prefix,bins[:,:needed].flatten(),bins[:,needed:].flatten()]
 for name,order in orders.items():
  r=Reader(g,'fixed')
  r.rank(initial=True) # price *one* ranking at the regular protocol's fixed ledger
  for ids in order.reshape(32, -1):
   r.expand(ids)
   if r.can_stop():
    output,bound,err=r.candidate()
    if np.max(bound)<=.05:
     assert not output[:,1:].any()
     for i,ref in enumerate(exact): assert max(abs(F(float(output[i,0]))-b) for b in ref)<=F(bound[i])
     row=r.report(output,bound,err)
     print(name, row['opened_blocks'],row['traffic_bytes'])
     break

r=int(sys.argv[1]); nb=[4]*4; p=32*32*r; d=128
coords=[0,1,2,3]
q=np.zeros((6,d))
for i in range(6):q[i,coords[i%4]]=(249.+i)/32.
k=np.zeros((p+1,d)); v=np.zeros_like(k); sign=np.tile([1.,-1.],16)
idmap=np.repeat([-1]+list(range(4)),np.array([16]+nb)*r)
for j,c in enumerate(coords): k[:p,c]=np.repeat(np.where(idmap==j,4.5,0),32)*np.tile(sign,32*r)
v[:p,0]=np.tile(sign,32*r)
limit,worst,mean=bounds(r)
print('allowance, worst, mean, worst raw, mean raw',limit,worst,mean,512+16384*worst,512+16384*mean)
for h in range(4):
 for c in coords:k[:512*r,c]=np.tile(sign*8,16*r)
 k[:512*r,coords[h]]=np.tile(np.array([8.,-8.]+[0.]*30),16*r)
 hdr=Header.build(k,v,p)
 if h==0:old=hdr
 else:assert all(val.tobytes()==getattr(old,key).tobytes() for key,val in hdr.__dict__.items())
 g=Group(hdr,q,k,v,p,dense_reference_bounds(q,k,v) if r==1 else None)
 a=Reader(g,'two'); order=a.rank(True)[0]
 assert np.all(idmap[order[:16*r]]==-1)
 a.expand(order[:16*r]);assert np.all(idmap[a.rank()[0][:nb[h]*r]]==h)
 print('world',h,'dense',512*(p+1))
 exact=[rational_oracle(i,h,r) for i in range(6)]
 for m in ('fixed','two','four','every','tau01','tau10'):
  row,out=g.run(m)
  assert not out[:,1:].any()
  for i,ref in enumerate(exact): assert max(abs(F(float(out[i,0]))-b) for b in ref)<=F(row['issued_per_head'][i])
  print(m,row["opened_blocks"], row["traffic_bytes"],row["max_bound"], max(reference_error_bounds(out,g.reference)[1]) if r==1 else row['max_dense_error'],row['ledger']['global_checks'],row["state_bytes"],row["spill_bytes_if_totals_reload_each_batch"])

 controls(g,True)
