import sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import replay_tc_t2_means as m
lib=m.dense.load_kernel(Path(sys.argv[1]))
w=np.zeros((5,16),np.float32); w[:,:2]=[(0,0),(1,0),(-4,5),(0,1),(0,1)]
x=np.zeros((1,16),np.float32); x[0,:2]=1
v=np.zeros_like(x); v[0,0]=1
y=np.array([1]); t=np.array([0])
m.dense.validate(w,x,y); m.dense.validate(w,v,t)
wm=m.dense.max_norm(w)
mv=m.dense.masses(lib,'fp64',w,v,t,wm)
query=m.prepare('mean',w,y,t,mv,1)
assert query.ids.tolist()==[0,1]
a,b,h=m.dense.exact_products(w,x[0],v[0])
assert a[2:]==[F(1)]*3
est=np.ldexp(np.floor(np.ldexp((query.center*x).sum(axis=1),110)),-110).item()
assert F(est)==1+F(1,2**52)
lo,hi=m.bounds(lib,wm,x,y,v,t,mv,query)
l,u=m.score_bounds(a,b,1,0,h,180)
assert F(lo.item())<=l<=u<=F(hi.item())
print(query.ids.tolist(),query.center[:2].tolist(),est,F(est)-1,lo.item(),float(l),hi.item())
