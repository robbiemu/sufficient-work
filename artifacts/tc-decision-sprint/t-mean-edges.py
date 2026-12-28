from pathlib import Path
import sys
from fractions import Fraction as F
import numpy as np
import replay_tc_t2_means as m
lib=m.dense.load_kernel(Path(sys.argv[1]))

class Calls:
    def __init__(self): self.products=0
    def head(self,wide,n,c,*args):
        self.products+=n*c
        return lib.head(wide,n,c,*args)
    def masses(self,*args): return lib.masses(*args)
real=m.dense.exact_pair
def exact(w,*args):
    global extra
    decision,key=real(w,*args)
    extra+=len(w)*2*(1+int(len(w)>256 and key=='rational'))
    return decision,key
m.dense.exact_pair=exact
def bank(c,d,w0,x0,cuts):
    w=np.zeros((c,d),np.float32); w[:,0]=w0
    x=np.zeros((len(x0),d),np.float32); x[:,0]=x0
    y=np.ones(len(x),dtype=np.int16)
    t=np.zeros(1,dtype=np.int32)
    v=np.zeros((1,d),np.float32); v[:,0]=1
    m.dense.validate(w,x,y); m.dense.validate(w,v,t)
    truth=np.asarray([[[F(-float(xi))/c>F(float(z)) for z in cuts]] for xi in x0])
    data=(w,x,y,v,t,np.array([cuts]))
    for method in m.ORDER:
        global extra
        calls=Calls(); extra=0
        stats,_=m.run(calls,data,method,1,truth,True)
        assert stats['row_products']==calls.products+extra+stats['extra_mean_dots']
        print(c,d,method,stats['row_products'],stats['full32'],stats['full64'],stats['exact'])
t=-1/512
bank(512,16,0,[1],[np.nextafter(t,-np.inf),t,np.nextafter(t,np.inf),0])
t=-256
bank(8,240,2048,[np.nextafter(np.float32(2048),np.float32(0)),2048,np.nextafter(np.float32(2048),np.float32(4096))],[np.nextafter(t,-np.inf),t,np.nextafter(t,np.inf),2**26])
# 4096 is the block size for the mean loop. Exercise the crossing without exact repair.
bank(4103,16,0,[1],[2**26])
w=np.zeros((4,16),np.float32); w[0,2]=2
x=np.eye(1,16,dtype=np.float32)
v=x.copy(); v[0,1]=1
t=np.array([0]); y=np.array([1]); cuts=np.array([[-.25]])
for lam in (0,1,512):
    w[2,:2]=[lam,-lam];w[3,:2]=[-lam,lam]
    m.dense.validate(w,x,y); m.dense.validate(w,v,t)
    wm=m.dense.max_norm(w)
    mv=m.dense.masses(lib,'fp64',w,v,t,wm)
    ids=np.array([0,1]); spots=np.array([0,1,-1,-1])
    q=m.Query(ids,spots,w[ids],mv[0][:,2:].max(axis=1),np.zeros(16),2)
    lo,hi=m.bounds(lib,wm,x,y,v,t,mv,q)
    print('lambda',lam,'wm',wm,'bounds',lo.item(),hi.item())
    if lam in (0,1):
        assert lo.item()<=-.25<hi.item()
        ans=m.dense.execute(lib,'fp64',w,x,y,v,t,cuts)
        assert ans['flags'].item()==(lam==1)
    else:
        assert hi.item()<.125
        try: m.dense.execute(lib,'fp64',w,x,y,v,t,cuts)
        except ArithmeticError as e: print('hidden full-span breach',str(e))
        else: raise AssertionError
