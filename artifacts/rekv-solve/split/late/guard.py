"""Prospective K-only guard using sealed data and the current compact state."""
import numpy as np
from compact_state import down, norm, round_bf16, up, usum
from kv_cert_intervals import sqrt_upper

P = 2.**-29
L = 2.**-21

def add(a, b):
    return up(a + b)


def mul(a, b):
    return up(a * b)


def div(a, b):
    return up(a / b)



def basis(st,U,V):
    z,n,au,bu,ee,du=st
    if not (1<=V<=U<=128 and U<=2*V and np.all((.5<=z)&(z<=2.**64))
            and np.all(div(au,down(V*z))<=4) and np.all(div(bu,z)<=4)
            and np.all(div(ee,z)<=.01) and np.all(div(du,z)<=16.)):return None
    p=np.abs(n/z[:,None])
    Y=div(norm(p),V)
    if np.max(Y)>2:return None
    BF=round_bf16(p)
    c=div(norm(up(abs(BF-p))),V)
    # Dual lattice inequality for a BF16 rounding cell. Nearest
    # midpoints can be found exactly by scaling with powers of two.
    base=np.ldexp(np.ones_like(p),np.frexp(np.maximum(p,2.**-126))[1]-1)
    bins=np.maximum(base[None,:,:]*np.array([.5,1.,2.])[:,None,None],2.**-126)
    spacing=bins/128.
    near=(np.clip(np.rint(p[None,:,:]/spacing-.5),128,255)+.5)*spacing
    half=div(spacing/2,V)
    gap=np.maximum(0.,down(down(abs(near-p[None,:,:]))/V))
    lam=np.exp2(np.arange(-12,1,2))
    cost=up(half**2)[:,None,:,:]-down(lam[None,:,None,None]*down(gap**2)[:,None,:,:])
    phi=usum(np.maximum(up(cost).max(0),2.**-252))
    return Y,c,lam,phi

def qualify(st,U,V,info,A,B,C,b):
    z,n,au,bu,ee,du=st
    rm, ro = info
    if b is None or not 0<=rm<=ro<=U:return None
    Y,c,lam,phi=b
    eta=div(U,V)
    den=down(V*z)
    ca,cb,cc=div(A,den),div(B,z),div(C,den)
    if any(np.any(r>=.1) for r in (ca,cb,cc)):return None
    p=div(du,z)
    W=add(p/4,cb)
    E=add(mul(2.**-18,W),P)
    W=add(W,E)
    # Signed disturbance from opening only K.
    dz=add(add(cb,E),L)
    dn=np.minimum(add(ca,mul(cb,div(rm,V))),mul(eta,cb))
    dn=add(dn,mul(eta,add(E,L)))
    zmin=down(1.-dz)
    R=add(P,div(add(dn,mul(add(Y,P),dz)),zmin))
    ym=add(Y,R)
    d=np.minimum(add(c,R),mul(2.**-8,ym))
    dd=sqrt_upper(add(phi,mul(lam[:,None],up(R**2)[None,:]))).min(0)
    # The tiny BF16 subnormal allowance fits the absolute pad.
    d=add(np.minimum(d,dd),add(P,mul(2.**-22,ym)))
    ce=mul(1.+2.**-9,add(cc,mul(div(ro,V),add(cb,E))))
    # Subtract certified *lower* bounds on the removed coefficients.
    low=down(down(A+C)/up(V*z))
    au1=add(add(up(div(au,den)-low),ce),P)
    bu1=add(up(div(bu,z)-down(B/z)),P)
    uq=add(p,mul(3.,W))
    arith=add(add(add(div(ee,z),E),L),add(mul(2.**-28,uq),P))
    alpha=add(au1,mul(eta,arith))
    beta=add(bu1,arith)
    yt=add(add(ym,d),add(.05,P))
    final=add(add(div(add(alpha,mul(beta,yt)),zmin),d),P)
    if not np.all(np.isfinite(final)):return None
    return float(final.max())
