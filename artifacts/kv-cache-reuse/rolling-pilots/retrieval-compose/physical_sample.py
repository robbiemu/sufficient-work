"""Physical BF16 Q/K/V extension of the small four-mask gate test."""
from fractions import Fraction as F
import math
from pathlib import Path
import sys
import numpy as np
repo=Path.cwd()
sys.path.insert(0,str(repo/"artifacts/kv-cache-reuse/cross-layer-rolling/compact/program"))
import rolling_replay as roll
roll.modules(repo,Path(__file__).resolve().parent)
import split_values as sv
import kv_cert_intervals as ci

def bf(x):
    u=np.asarray(x,dtype="<f4").view("<u4")
    return ((u+32767+((u>>16)&1))>>16).astype("<u2")

def rational(v):
    return tuple(F(float(x)) for x in v)

def l1(v):
    return sum(abs(x) for x in v)

m=128
v=np.zeros((m,128))
v[0,:2]=(1,1/4)
v[1]=-v[0]
q=np.zeros((1,128))
q[:,0]=1
keys=np.zeros((192,128))
keys[:2,0]=-64
assert np.array_equal(roll.decode(bf(q)),q) and np.array_equal(roll.decode(bf(keys)),keys)
assert np.array_equal(roll.decode(bf(v)),v)
# In the 64-row exact suffix, each key is all-zero, each value e1.
# All remaining sealed rows are true heavies with zero original value and logit 0.
# The first two sealed rows are light at level 0, theta=1. Their true
# probabilities are exp(-64/sqrt(128)). Enclose these on the native BF16 words.
sl,sh=ci.scores(q,keys[:1]); wl,wh=ci.exp_bounds(sl,sh)
assert .001 < float(wl.item())<=float(wh.item())<.5
p=math.exp(-64/math.sqrt(128))
assert wl.item()<=p<=wh.item()
# A paid global V=17/16 exceeds the pool's maximum. At most two light
# coefficients vary, each by at most theta=1. The centered radius at c=0 is 2V.
V=F(17,16)
assert rational(v[0,:2])[0]**2 + rational(v[0,:2])[1]**2 <= V*V
tape=sv.SplitValues(.049,compress=True)
tape.append(bf(v))
f=tape.decode(0,False)
_,_,_,e,r=tape.get_fields(0)
assert not f[2:].any() and not f[:,:][...,2:].any()
dmin,dmax,ql=F(190),F(192),F(64)
D=190+2*p
Q=64+2*p*(17/16)
worst={}
for alpha in (0,1):
    for beta in (0,1):
        marked=[.001 if alpha else .5,.001 if beta else .5]
        assert [u<=p for u in marked]==[bool(alpha),bool(beta)]
        support=np.array([alpha,beta]+[1]*126,dtype=bool)
        A=64+int(support.sum())
        raw=sum(F(float(z)) for z in r[support])
        n_hat=tuple(F(64*(i==0))+sum(F(float(z)) for z in f[support,i]) for i in range(2))
        for name,point in (("f32",np.asarray([float(z/A) for z in n_hat],dtype="<f4")),
                           ("bf16",roll.decode(bf([float(z/A) for z in n_hat])))):
            x=rational(point)
            rx=raw+l1([n_hat[i]-A*x[i] for i in range(2)])
            b=2*V
            joint=0
            for d in (dmin,dmax):
                lhs=rx+b+abs(A-d)*l1(x)
                assert lhs*lhs <= F(1,400)*d*ql
                joint=max(joint,float(lhs)/math.sqrt(d*ql))
            true=math.hypot(64-D*float(x[0]),D*float(x[1]))/math.sqrt(D*Q)
            assert true<=joint<.05
            prev=worst.get(name,(0,0))
            worst[name]=(max(prev[0],joint),max(prev[1],true))
print("128 physical seal; 64 BF16 suffix; 4 masks per word type; full prefix/refinement",tape.prefix_bytes(0),tape.suffix_bytes(0),"light probability bracket",wl.item(),wh.item(),"max gate/actual",worst)

