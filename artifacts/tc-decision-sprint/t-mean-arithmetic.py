# Run from repo root with PYTHONPATH=...:scripts and kernel path as argv[1].
import sys
from decimal import Decimal, Context
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import replay_tc_t2_means as m

ctx = Context(prec=210)
lib = m.dense.load_kernel(Path(sys.argv[1]))
s = dict(banks=0, mean=0, intervals=0, conditional=0, signs=[0]*3, empty=0, singleton=0, missing_y=0)
def dy(a): return F(float(a))
def dot(a,b): return sum(dy(i)*dy(j) for i,j in zip(a,b,strict=True) if i and j)
def expi(r):
    r=F(r)
    d=ctx.divide(Decimal(r.numerator), Decimal(r.denominator))
    assert F(d)==r
    y=ctx.exp(d)
    return F(ctx.next_minus(y)), F(ctx.next_plus(y))
def probs(a,last=1):
    # Independent centered exponents. Full logits are exact input dyadics.
    z=[expi(aa-max(a)) for aa in a]
    z[-1]=tuple(zz*last for zz in z[-1])
    L,U=map(sum,zip(*z))
    return [(l/U,u/L) for l,u in z]
def score(p,q,y,t,h):
    l=u=F(0)
    for i,(a,b) in enumerate(zip(p,q)):
        corners = [h*(z-(i==y))*(f-(i==t)) for z in a for f in b]
        l+=min(corners); u+=max(corners)
    return l,u
def check(w,x,v,y,t,k):
    m.dense.validate(w,x,y); m.dense.validate(w,v,t)
    s['banks']+=1
    wm=m.dense.max_norm(w)
    mv=m.dense.masses(lib,'fp64',w,v,t,wm)
    p=[[dot(z,xi) for z in w] for xi in x]
    q=[probs([dot(z,vi) for z in w]) for vi in v]
    truth={}
    for i,xi in enumerate(x):
        pr=probs(p[i])
        for j,vi in enumerate(v):
            h=dot(xi,vi)
            s['signs'][1+(h>0)-(h<0)]+=1
            truth[i,j]=score(pr,q[j],int(y[i]),int(t[j]),h)
    ww=max(dot(z,z) for z in w)
    for method in m.ORDER[1:]:
        g=m.prepare(method,w,y,t,mv,k)
        I=g.ids.tolist()
        O=sorted(set(range(len(w)))-set(I))
        n=len(O)
        assert n==g.unseen and set(t)<=set(I)
        s['empty']+=int(n==0); s['singleton']+=int(n==1)
        s['missing_y']+=sum(int(yy) not in I for yy in y)
        if method!='probe': assert set(y)<=set(I)
        l,u=m.bounds(lib,wm,x,y,v,t,mv,g)
        z,r,f,bad=m.conditional(lib,wm,x,g)
        assert not bad.any()
        for i,row in enumerate(p):
            A=[row[j] for j in I]
            B=[dy(z[i,j]) for j in range(len(I))]
            if g.center.size:
                mean=sum(row[j] for j in O)/n
                est=np.ldexp(np.floor(np.ldexp((g.center*x[i]).sum(),110)),-110)
                diff=max(F(0),abs(dy(est)-mean)-F(1,2**110))
                assert diff**2*2**68<=ww*dot(x[i],x[i])
                s['mean']+=1
                A.append(mean); B.append(dy(r[i]))
                # Using the exact non-dyadic mean requires dividing by n first.
                # For general n, exp interval below combines directed log rounding.
            mass=[]
            for j,a in enumerate(A):
                rr=F(a-max(A))
                d=ctx.divide(Decimal(rr.numerator), Decimal(rr.denominator))
                eps=n if j==len(I) else 1
                mass.append([eps*F(ctx.next_minus(ctx.exp(ctx.next_minus(d)))),
                             eps*F(ctx.next_plus(ctx.exp(ctx.next_plus(d))))])
            L,U=map(sum,zip(*mass))
            for (a,b),z0 in zip(mass,B,strict=True):
                gain=dy(f[i])**2
                assert z0/gain<=a/U and b/L<=z0*gain
                s['conditional']+=1
            for j in range(len(v)):
                a,b=truth[i,j]
                assert dy(l[i,j])<=a<=b<=dy(u[i,j]), (i,j,a,b,method,l,u)
                s['intervals']+=1
rng=np.random.default_rng(5520)
for index,c in enumerate([1,2,3,4,5,6,7,8,11,14,19,23,27,31]):
    w=m.dense.bf16(rng.uniform(-2,2,(c,16)).astype(np.float32))
    x=rng.uniform(-2,2,(3,16)).astype(np.float32)
    v=rng.uniform(-2,2,(2,16)).astype(np.float32)
    x[0,::2]=0
    if index%3==0: x[1]=0
    if index%4==0: w[:c//2]=0
    if index%5==0: v[0]=0
    y=np.asarray([0,c-1,max(0,c-2)],dtype=np.uint64)
    t=np.asarray([0,0 if index%2 else c-1],dtype=np.int32)
    check(w,x,v,y,t,1 if index%2 else min(c,3))
for d in (16,1024):
    w=np.zeros((9,d),np.float32)
    w[:,0]=[-128,128,0,0,-127,127,-3,0,1]
    w[:,1]=[0,0,2**-32,-2**-32,4096,-4096,2**-32,2**-25,-2**-30]
    w[:,-1]=4096
    x=np.zeros((3,d),np.float32); x[:,0]=1,-1,2**-32; x[:,1]=0,-2**-32,2**-32
    v=np.zeros((2,d),np.float32); v[:,0]=-1,1
    y=np.asarray([0,4,3]); t=np.asarray([0,3])
    check(w,x,v,y,t,1)
print(s)
