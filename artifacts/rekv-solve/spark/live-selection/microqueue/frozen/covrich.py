"""Restricted BF16 replay of a stacked covariance guard at one grouped query."""
import numpy as np
from common import R
from reader import (up,down,mul,add,norm,usum,positive_sum_bounds as ps,norm_bounds,
                    _inverse_sqrt_bounds,exp_bounds,distance_upper,measure,compact_checkpoint,issue)
from kv_cert_intervals import sqrt_upper
def align(n):return (int(n)+127)//128*128

def lambda_cap(v,ref,den):
    """Upper bound squared operator norm of stacked (v-ref)/den, prefix only."""
    n=len(den)
    assert n*32<=65536 and min(den)>=2.**-10 and v.shape==(n,32,128)
    x=((v-ref)/den[:,None,None]).reshape(-1,128)
    assert np.max(abs(x))<=2.
    A=x.T@x
    eps=2.**-10  # true product-vs-floating product op diff, x represented
    # Operator cap by repeated squaring of Gram, no eigenvalue needed.
    pads=[]
    for h in range(5):
        mm=abs(A).max()
        pads.append(add(mul(mul(mm,mm),2.**-27),2.**-840))
        A=A.T@A
    b=norm(A.ravel())
    for pad in pads[::-1]:b=sqrt_upper(add(b,pad))
    s=add(sqrt_upper(add(b,eps)),2.**-13)
    return mul(s,s)

def seal(k,v,kb,vb,H,kh,omit,keyaxis=None):
    P=len(k);l=P-H
    K,V,lo,U,a,size=R.seal(k,v,kb,vb,H,kh)
    if H and omit:
        j=int(np.argmax(np.sum((k[:l]-k[:l].mean(axis=1,keepdims=True))**2,axis=(0,1)))) if keyaxis is None else keyaxis
        K[0][l:,:,j]=k[l:,:,j].mean(axis=1,keepdims=True).astype('f4').astype(float)
        rk=k[l:]-K[0][l:]
        single=rk[:,:,j].copy()
        K[2][l:]=up(norm(rk.mean(1))+2.**-27)
        rk[:,:,j]=0
        K[3][l:],K[4][l:]=R.J.sealed_norm(rk,2.**-38)
        K[5][l:],K[6][l:]=R.J.sealed_norm(rk/K[1][l:,None,:],2.**-13)
        axis=(j,add(abs(single).max(1),2.**-38),add(norm(single),2.**-35))
    else:axis=None
    V[4][:l]=np.maximum(V[4][:l],2.**-10)
    V[6][:l]=np.maximum(V[6][:l],2.**-10)
    Lv=lambda_cap(v[:l],V[0][:l],V[4][:l])
    Lk=lambda_cap(v[:l],V[1][:l,None,:],V[6][:l])
    return K,V,lo,U,a,size,l,axis,Lv,Lk

def parts(q,hdr,u,E,t,U):
    K,V,_,_,a,_,l,axis,_,_=hdr
    ky,sc,kmu,km,ks,sm,ss=K
    vy,c,vmu,rm,rs,vm,vs=V
    r=_inverse_sqrt_bounds(128)[1]
    qn=mul(norm(q),r)[:,None]
    dn=mul(norm(mul(abs(q[:,None,:]),sc)),r)
    d=np.maximum(1.e-5,np.minimum(mul(qn,km),mul(dn,sm)))
    D=np.minimum(mul(qn,ks),mul(dn,ss))
    if axis is not None:
        j,mj,lj=axis
        mag=mul(abs(q[:,j,None]),r)
        d[:,l:]=add(d[:,l:],mul(mag,mj))
        D[:,l:]=add(D[:,l:],mul(mag,lj))
    assert d.max()<250
    f=up(up(exp_bounds(d,d)[1]-1)/d)
    g=up(up(f-1)/d)
    m=usum(u);u2=norm(u);mx=u.max(-1)
    hc=distance_upper(u,(m/32)[:,:,None])
    L0=np.minimum(mul(d,m),mul(D,u2))
    L=mul(L0,f)
    lin=add(mul(D,add(hc,E)),mul(m,mul(qn,kmu)))
    rem=mul(np.minimum(mul(m,mul(d,d)),mul(mx,mul(D,D))),g)
    low=np.minimum(np.minimum(m,L0),lin)
    high=np.minimum(L,add(lin,rem))
    K1=mul(mul(vs,f),np.minimum(mul(u2,d),mul(mx,D)))
    K0=np.minimum(mul(vm,L),K1)
    V1=mul(hc,rs)
    V0=np.minimum(np.minimum(mul(m,rm),mul(u2,rs)),V1)
    A=add(add(mul(t,low),mul(high,distance_upper(c,a))),mul(m,vmu))
    A=add(A,mul(E,add(add(U,norm(a)),t)))
    B=add(high,E)
    assert np.all(high>=low)
    return tuple(R.prefixes(c,32) for c in [A,B,K0,K1,V0,V1])

def hub(x,s,L):
    # Only the chosen represented t enters the proof.
    live=x[:,s]
    lo=np.zeros((6,1));hi=norm(live)[:,None]/np.sqrt(L)
    for _ in range(32):
        t=(lo+hi)/2
        ok=((np.minimum(live,t)**2).sum(1,keepdims=True)<=L*t*t)
        lo,hi=np.where(ok,lo,t),np.where(ok,t,hi)
    t=np.maximum(hi,2.**-460)
    a=np.minimum(x,t)
    return t,add(np.maximum(up(x-t),0.),up(mul(a,a)/down(2*t))),mul(L,t[:,0]/2)
def reweight(hdr,part,scale,z,n):
    _,_,_,_,anchor,_,l,axis,Lv,Lk=hdr
    A,B,K0,K1,V0,V1=part
    dis=norm(n/z[:,None]-anchor)
    G=A+K0+V0+B*dis[:,None]
    offset=np.zeros(6)
    for _ in range(2):
        ok=np.ones(A.shape[1],bool)
        for g,c,m in zip(G,offset,z):
            ix=np.argsort(g)
            ok[ix[g[ix].cumsum()+c>.05*scale*m]]=False
        offset=np.zeros(6);A0=A.copy()
        s=ok[:l]
        params=[]
        for X0,X1,lam in [(K0,K1,Lk),(V0,V1,Lv)]:
            tt,x,c=hub(X1[:,:l],s,lam)
            xx=np.minimum(x,X0[:,:l])
            take=(xx[:,s].sum(1)+c<X0[:,:l][:,s].sum(1))&(c<.02*scale*z)
            cost=X0.copy()
            cost[take,:l]=xx[take]
            offset=add(offset,c*take)
            A0=add(A0,cost)
            params.append(np.where(take,tt[:,0],0.))
        G=A0+B*dis[:,None]
    return R.prefixes(A0,32),B,offset,params

def setup(q,k,v,tk,tv,hdr):
    K,V,lo,U,a,size,l,axis,Lv,Lk=hdr
    scale=max(lo,norm_bounds(tv)[0].max())
    U=max(U,norm(tv).max());t=down(down(.05)*scale)
    P=len(k)
    assert q.shape==(6,128) and max(abs(tk).max(),abs(tv).max(),abs(q).max())<=2.**16
    assert P*32+len(tk)<=65536 and scale>0
    p=R.J.scores(q,tk)[1].max(-1)
    tail,nt,et=measure(q,tk,tv,p)
    u,N,E=measure(q,K[0],V[0],p)
    part=parts(q,hdr,u,E,t,U)
    M=u.sum(-1)
    z,n,e,wide=tail.sum(-1),nt,et,0
    for start in range(0,P,32):
        ix=slice(start,start+32)
        z,n,e,wi=compact_checkpoint(z+M[:,ix].sum(-1),n+N[:,ix].sum(1),e,U)
        wide+=wi
    A,B,C,params=reweight(hdr,part,scale,z,n)
    base=(z,n,add(usum(A),C),usum(B),e,add(mul(2,usum(usum(u))),usum(tail)))
    # Capture exact page moments in closure only. issue_prefixes sees its named IDs.
    w,Ne,Ee=measure(q,k,v,p)
    me=w.sum(-1);we=usum(w)
    target=(Ne.sum(1)+nt)/(me.sum(-1)+tail.sum(-1))[:,None]
    def check(st):return issue(*st,scale,U,a)
    def prefixes(st,ix):
        # Signed states accumulate in fixed order across all waves.
        # To keep fixed joins and adaptive partitions equivalent, execute a
        # directed update per page (including only the exposed exact terms).
        Z,Y,AU,BU,EX,DU=st
        for j in ix:
            Z=Z+(me[:,j]-M[:,j])
            Y=Y+(Ne[:,j]-N[:,j])
            AU=up(AU-A[:,j]);BU=up(BU-B[:,j])
            EX=add(EX,Ee[:,j]);DU=add(DU,we[:,j])
            yield Z,Y,AU,BU,EX,DU
    def error(y):return float((norm(y-target)/scale).max())
    def virtual():
        ds=(q/np.sqrt(128))**2@(K[1]**2).T/12
        mass=M/z[:,None]
        sigm=np.minimum(ds,1)*mass**2
        hspread=norm(u-M[:,:,None]/32)/z[:,None]
        rdev=hspread*V[3][None,:]/scale
        crisk=np.sqrt((rdev**2).sum(-1));coher=rdev.sum(-1)
        zdev=np.sqrt(sigm.sum(-1))
        drift=np.expm1(np.minimum(ds,1)*.5)*mass
        snap=mass*np.expm1((q/np.sqrt(128))@(R.J.round_bf16(K[0])-K[0]).mean(1).T)
        regress=gauss=np.zeros_like(mass)
        if axis is not None:
            j=axis[0]
            d=K[0]-K[0].mean(1,keepdims=True)
            x=d[:l].reshape(-1,128).copy()
            y=x[:,j].copy();x[:,j]=0
            beta=np.linalg.solve(x.T@x+1.e-6*np.eye(128),x.T@y)
            fit=d[l:]@beta
            sg=np.std(y-x@beta);sr=np.std(y)
            h=q[:,j,None,None]/np.sqrt(128)
            gauss=np.zeros_like(mass)
            gauss[:,l:]=mass[:,l:]*np.expm1((h.reshape(6,1)*sr)**2/2)
            mm=np.expm1(h*fit+(h*sg)**2/2)
            regress[:,l:]=(mm*u[:,l:]).sum(2)/z[:,None]
        corrections=dict(drift=drift,snap=snap,gauss=gauss,regress=regress)
        dfore={}
        # These richer virtual forecasts are free only to fixed controls.
        def forecast(label,ww,vv):
            mm=ww.sum(2)-M
            nn=np.einsum('hpr,prd->hd',ww,vv)-N.sum(1)
            yp=(n+nn)/(z+mm.sum(1))[:,None]
            corrections[label]=mm/z[:,None]
            yb=R.J.round_bf16(yp)
            dfore[label]=(norm(yb-a),norm(yb-yp)/scale)
        ksn=R.J.round_bf16(K[0])
        ws=u*np.exp((q/np.sqrt(128)@(ksn-K[0]).reshape(-1,128).T).reshape(6,P,32))
        forecast("ks",ws,V[0])
        forecast("kv",ws,R.J.round_bf16(V[0]))
        if l<P:
            for count,label in [(128,"near"),(l,"fit")]:
                ce=K[0]-K[0].mean(1,keepdims=True)
                x=ce[max(0,l-count):l].reshape(-1,128).copy()
                y=V[0][max(0,l-count):l]
                y=(y-y.mean(1,keepdims=True)).reshape(-1,128)
                beta=np.linalg.solve(x.T@x+1.e-3*np.eye(128),x.T@y)
                vv=V[0].copy()
                vv[l:]+=ce[l:]@beta
                forecast(label,ws,vv)
        return crisk,coher,zdev,corrections,dfore
    bill=size+640+2048+512*len(tk)+2*align(144*P)+8192*((P+31)//32+wide)
    return base,check,prefixes,error,virtual,scale,a,A,B,C,U,bill
