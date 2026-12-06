"""Restricted BF16 replay of a stacked covariance guard at one grouped query."""
import numpy as np
import argparse,hashlib,json,os,sys
from pathlib import Path
here = Path(__file__).resolve().parent
src = Path(os.getenv("REKV_DIRECTIONAL",here.parent))
sys.path[:0] = [str(src),str(src.parents[2]/"scripts")]
import reader as R
from kv_cert_reference import dense_reference_bounds,reference_error_bounds

from reader import (up,down,mul,add,norm,usum,positive_sum_bounds as ps,norm_bounds,
                    _inverse_sqrt_bounds,exp_bounds,distance_upper,measure,compact_checkpoint,issue)
from kv_cert_intervals import sqrt_upper
from file_pages import COEFFICIENT_BYTES, ExactFile, RAW_BYTES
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

def seal(k,v,kb,vb,H,kh):
    P=len(k);l=P-H
    K,V,lo,U,a,size=R.seal(k,v,kb,vb,H,kh)
    V[4][:l]=np.maximum(V[4][:l],2.**-10)
    V[6][:l]=np.maximum(V[6][:l],2.**-10)
    Lv=lambda_cap(v[:l],V[0][:l],V[4][:l])
    Lk=lambda_cap(v[:l],V[1][:l,None,:],V[6][:l])
    return K,V,lo,U,a,size,l,Lv,Lk

def parts(q,hdr,u,E,t,U):
    K,V,_,_,a,_,l,_,_=hdr
    ky,sc,kmu,km,ks,sm,ss=K
    vy,c,vmu,rm,rs,vm,vs=V
    r=_inverse_sqrt_bounds(128)[1]
    qn=mul(norm(q),r)[:,None]
    dn=mul(norm(mul(abs(q[:,None,:]),sc)),r)
    d=np.maximum(1.e-5,np.minimum(mul(qn,km),mul(dn,sm)))
    D=np.minimum(mul(qn,ks),mul(dn,ss))
    assert d.max()<250
    # Public upper bound suffices to test the exponent restriction without
    # consulting any unopened exact key. 2^399 leaves implementation slack.
    assert mul(u.max(2),exp_bounds(d,d)[1]).max() <= 2.**399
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

def hub_cost(x,t):
    a=np.minimum(x,t)
    return add(np.maximum(up(x-t),0.),up(mul(a,a)/down(2*t)))

def hub(x,s,L):
    # Only the chosen represented t enters the proof.
    live=x[:,s]
    if not live.shape[1]:return np.zeros((6,1)),x,np.zeros(6)
    lo=np.zeros((6,1));hi=norm(live)[:,None]/np.sqrt(L)
    for _ in range(32):
        t=(lo+hi)/2
        ok=((np.minimum(live,t)**2).sum(1,keepdims=True)<=L*t*t)
        lo,hi=np.where(ok,lo,t),np.where(ok,t,hi)
    t=np.maximum(hi,2.**-460)
    return t,hub_cost(x,t),mul(L,t[:,0]/2)
def reweight(hdr,part,scale,z,n):
    _,_,_,_,anchor,_,l,Lv,Lk=hdr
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

def setup(q,k,v,tk,tv,hdr,files=None):
    K,V,lo,U,a,size,l,Lv,Lk=hdr
    scale=max(lo,norm_bounds(tv)[0].max())
    U=max(U,norm(tv).max());t=down(down(.05)*scale)
    P=len(k)
    assert q.shape==(6,128) and max(abs(tk).max(),abs(tv).max(),abs(q).max())<=2.**16
    assert P*32+len(tk)<=65536 and scale>0
    # Keep suffix score endpoints until the maximum is known. Each suffix
    # key row enters the score routine once, and values enter the fold once.
    sl,su=R.J.scores(q,tk)
    p=su.max(-1)
    lo,tail=exp_bounds(down(sl-p[:,None]),up(su-p[:,None]))
    if not np.isfinite(tail).all() or tail.max()>2.**400:
        raise ArithmeticError("unsupported suffix exponential")
    nt=tail@tv
    et=usum(up(tail-lo))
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
    if files is None:
        w,Ne,Ee=measure(q,k,v,p)
        me=w.sum(-1);we=usum(w)
        target=(Ne.sum(1)+nt)/(me.sum(-1)+tail.sum(-1))[:,None]
        tape_bytes=144

        def exact(j):
            return me[:,j]-M[:,j],Ne[:,j]-N[:,j],A[:,j],B[:,j],Ee[:,j],we[:,j]

        def error(y):
            return float((norm(y-target)/scale).max())
    else:
        exact=files.bind(q,p,part,E,params,hub_cost)
        error=None
        tape_bytes=COEFFICIENT_BYTES
    def check(st):
        if not (st[0]>0).all() or not all(np.isfinite(x).all() for x in st):
            raise ArithmeticError("invalid signed state")
        ret=issue(*st,scale,U,a)
        if not np.isfinite(ret[2]).all():
            raise ArithmeticError("nonfinite mixed pressure")
        return ret
    def prefixes(st,ix):
        # Signed states accumulate in fixed order across all waves.
        # To keep fixed joins and adaptive partitions equivalent, execute a
        # directed update per page (including only the exposed exact terms).
        Z,Y,AU,BU,EX,DU=st
        for j in ix:
            dz,dy,da,db,de,du=exact(j)
            Z=Z+dz;Y=Y+dy
            AU=up(AU-da);BU=up(BU-db)
            EX=add(EX,de);DU=add(DU,du)
            yield Z,Y,AU,BU,EX,DU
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
        corrections=dict(drift=drift,snap=snap)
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
    bill=size+640+2048+512*len(tk)+2*align(tape_bytes*P)+8192*((P+31)//32+wide)
    return base,check,prefixes,error,virtual,scale,a,A,B,C,U,bill

def _plan(x,vc,spec,spent,ref=None,trace=False):
    base,check,opened,error,_,V,a,A,B,C,U,common=x
    name,f,b,margin,pilot,extras,join=spec
    micro=extras<0;adaptive=pilot>0
    Y,d0,pr,done=check(base)
    z0=base[0];D0=V*z0
    P=A.shape[1];allids=np.arange(P)
    live=np.ones(P,dtype=bool)
    read=stages=cw=cr=rescan=0;hist=[]
    crisk,coher,zdev,fields,dfore=vc
    round0=norm(Y-base[1]/z0[:,None])/V
    dis=d0
    if name in dfore:dis,round0=dfore[name]
    est=V*(np.sqrt((dis/V)**2+(f*.9*crisk)**2)+f*.07*coher)
    def ratio(ids):
        if name=='zero':a=1.
        else:a=np.maximum(.01,1+fields[name][:,ids].sum(1))
        return a*np.exp(-b*zdev)
    def gg(ids,dis):return (A[:,ids]+B[:,ids]*dis[:,None])/D0[:,None]
    g=gg(allids,est)
    giant=allids[gg(allids,d0).max(0)>.05]
    def cover(ids,h,need):
        if need.max()<=0:return allids[:0]
        if not len(ids) or (h.sum(1)<need).any():return None
        return ids[R.order(h,need)]
    fixedcost=C/D0
    def pred(ids):
        return g[:,ids].sum(1)+fixedcost-(.05-margin*1.e-6-round0)*ratio(allids)
    pressure=pr;st=base
    if not done:
        c=np.setdiff1d(allids,giant)
        rest=cover(c,g[:,c],pred(c))
        if rest is None:rest=c
        initial=np.r_[giant,rest]
        if not len(initial):initial=np.array([g.sum(0).argmax()])
        limit=len(initial)
        if adaptive or join<0 or micro:
            reserve=abs(pilot) if micro else (pilot if adaptive else -join)
            limit=max(1,len(giant),len(initial)-int(reserve) if reserve>=1 else int(reserve*len(initial)))
        wave=initial[:limit]
        candidate=initial[limit:]
        if micro:
            if len(wave)<10:wave=initial;candidate=np.empty(0,dtype=int)
            rem=np.setdiff1d(allids,initial)
            targets=np.flatnonzero(pred(rem)/ratio(allids)>-.004)
            if not len(targets):targets=np.arange(6)
            # Interleave strongest alternatives by initial head gain.
            more=rem[np.argsort(-g[targets][:,rem],axis=1)[:,:16]].T.ravel()
            pool=np.r_[candidate,more]
            _,pos=np.unique(pool,return_index=True)
            candidate=pool[np.sort(pos)][:16]
            gr=g[:,candidate]/ratio(allids)[:,None]
            # One byte exponential code per head, 16 levels/octave.
            # The score is proposal-only; true coefficients are re-derived on opening.
            words=np.uint8(np.minimum(255,np.maximum(0,np.round(np.log2(np.maximum(gr,2.**-100))*16+284))))
            gm=np.where(words==0,0.,2.**((words.astype(float)-284)/16))
            assert 8*len(candidate)<=128
            cw=spent['write']=128 if adaptive else 0
    boost=1.
    while not done:
        assert len(wave) and live[wave].all() and len(np.unique(wave))==len(wave)
        spent['waves']+=1
        stream=opened(st,wave)
        for count,idx in enumerate(wave,1):
            spent['ids'].append(int(idx))
            st=next(stream)
            if not (st[0]>0).all():
                raise ArithmeticError("signed mass became nonpositive")
            z,n,au,bu=st[:4]
            if (au>.05*V*z).any():continue
            y=R.J.round_bf16(n/z[:,None])
            # This is the same directed distance used by issue. The test
            # only eliminates a prefix if even the two closed terms fail.
            ap=distance_upper(y,a)
            if (au+bu*ap>.05000000001*V*z).any():continue
            Y,dist,pressure,done=check(st)
            if done:break
        selected=wave[:count]
        live[selected]=False;read+=count
        assert np.all(st[0]>0)
        stages+=1
        if not done:
            Y,dist,pressure,done=check(st)
        if trace:
            hist.append(dict(ids=selected.tolist(),zratio=(st[0]/z0).tolist(),d=(dist/V).tolist(),pr=pressure.tolist()))
        if done:break
        if not live.any():
            # Empty family has exactly zero total uncertainty. Remove both
            # constant offsets and subtraction residue without changing the
            # mass, numerator or their numerical error allowances.
            st=(*st[:2],np.zeros(6),np.zeros(6),*st[4:])
            Y,dist,pressure,done=check(st)
            spent['retired']=True
            if trace:hist[-1]['after_retiring_closed']=pressure.tolist()
            if done:break
            raise ArithmeticError('fully refined state failed the guard')
        if micro:
            alive=live[candidate]
            ids=candidate[alive]
            if adaptive:cr=spent['read']=128
            if len(ids):
                ww=gm[:,alive]
                if adaptive:need=pressure-.05
                else:
                    ids0=allids[live]
                    need=pred(ids0)/ratio(allids)
                    if need.max()<=0:
                        need=need-need.max()+.00001
                active=need>0
                if extras==-1:
                    score=ww[np.argmax(need)]
                else:
                    aa=ww[active]/np.maximum(need[active,None],1.e-10)
                    score=np.minimum(aa,1).sum(0)+.001*(aa/(1+aa)).sum(0)
                wave=ids[[score.argmax()]]
            elif adaptive:
                rescan+=1;spent['rescan']=rescan;ids=allids[live]
                gain=gg(ids,dist)
                wave=cover(ids,gain,np.minimum((pressure-.05)*st[0]/z0,gain.sum(1)))
                if wave is None:wave=ids
            else:
                ids=allids[live]
                wave=ids[np.argsort(-g[:,ids].sum(0))]
        else:
            ids=allids[live]
            need=pred(ids)
            if need.max()<=0:
                rel=np.minimum(.1,zdev+.002)
                need=need/rel
                need=(need-need.max()+.006*boost)*rel
                boost*=1.5
            wave=cover(ids,g[:,ids],np.minimum(need,g[:,ids].sum(1)))
            if wave is None:wave=ids
            if join==1:wave=ids[np.argsort(-g[:,ids].sum(0))]
            if join==2:wave=ids
        if not len(wave):wave=ids[:1]
    billed=int(stages>0)+2*rescan
    charged=common+16384*read+8192*billed+cw+cr+rescan*align(144*P)
    bound=float(pressure.max())
    err=error(Y) if error is not None else None
    assert bound<=.05 and (err is None or err<=bound)
    out=[charged,read,billed,cw,cr,rescan,bound,err,hashlib.sha256(live.tobytes()).hexdigest()[:12],stages]
    if ref:out.append(float(reference_error_bounds(Y,ref)[1].max()));assert out[-1]<=bound
    if trace:out.append(hist)
    return out,Y

def specs(small):
    for f,b in ([(0,0),(1,1.5),(.7,.6)] if small else [(0,0),(.3,0),(.7,0),(.7,.6),(1,1.5)]):
        for reserve in ([1,3] if small else [1,2,3,5,8]):
            for n in ([-2] if small else [-1,-2]):
                for pilot in (reserve,-reserve):
                    yield 'zero',f,b,70,pilot,n,0
    methods=['zero'] if small else ['zero','drift','snap']
    for name in methods:
        for f,b in ([(0,0),(.7,.6),(1,1.5)] if small else [(0,0),(.3,.6),(.7,0),(.7,.6),(1,1.5),(1.8,.6)]):
            for m in ([70] if small else [0,70,350]):
                yield name,f,b,m,0,0,0
    for join in [-2,-12,-32,-.5,-.75,1,2]:
        yield 'zero',0,0,50,0,0,join


def plan(data,vc,spec,complete,raw_bytes,common,P,ref=None,trace=False,rejected=None):
    spent=dict(write=0,read=0,rescan=0,waves=0,ids=[],retired=False)
    try:
        if data is None:raise ArithmeticError(rejected or "preparation rejected")
        with np.errstate(invalid="raise",over="raise",divide="raise"):
            out,Y=_plan(data,vc,spec,spent,ref,trace)
        return out,Y,dict(dense_bytes=0,retired=spent["retired"])
    except (ArithmeticError,ValueError) as exc:
        # No unchecked return. complete must run a directed independent
        # reference and can itself raise on unrepresentable/invalid data.
        Y,pr=complete()
        rb=float(pr.max());assert rb<=down(.05)
        reads=len(spent["ids"]);n=spent["rescan"]
        billed=int(spent["waves"]>0)+2*n
        total=common+reads*16384+billed*8192+n*align(144*P)+spent["read"]+spent["write"]+raw_bytes
        live=np.ones(P,bool);live[spent["ids"]]=False
        # Position 7 holds the directed error bound on a dense return.
        out=[total,reads,billed,spent["write"],spent["read"],n,rb,rb,
             hashlib.sha256(live.tobytes()).hexdigest()[:12],spent["waves"]]
        if ref is not None:out.append(float(reference_error_bounds(Y,ref)[1].max()))
        if trace:out.append([dict(ids=spent["ids"],dense=True)])
        return out,Y,dict(dense_bytes=raw_bytes,retired=spent["retired"],reason=str(exc))

def policies(warm,small=False):
    modes=set(specs(small))|set(specs(True))
    if not small:
        for label in (['ks','kv','near','fit'] if warm else ['ks','kv']):
            for f,b in [(0,0),(.7,.6),(1.,1.5)]:
                for m in [0,70,350,700]:
                    modes.add((label,f,b,m,0,0,0))
                for p in [-1,-3]:
                    modes.add((label,f,b,70,p,-2,0))
    return {('A' if spec[4]>0 else 'F')+'_'+'_'.join(map(str,spec)):spec for spec in modes}

def main():
    arg=argparse.ArgumentParser()
    arg.add_argument('captures')
    arg.add_argument('--manifest-sha256',required=True)
    arg.add_argument('--prices',default="")
    arg.add_argument('--layer',type=int,choices=(0,27),required=True)
    arg.add_argument('--indices',default="")
    arg.add_argument('--reg')
    arg.add_argument('--direct',type=int)
    arg.add_argument('--last',type=int)
    arg.add_argument('--coarse',type=int,default=6)
    arg.add_argument('--small',action='store_true')
    arg.add_argument('--trace',action='store_true')
    arg.add_argument('--audit',action='store_true')
    arg.add_argument('--methods',default='')
    arg.add_argument('--exact-files',action='store_true')
    arg.add_argument('--reuse-moments',action='store_true',
                     help="reuse post-read calculations across offline comparison arms")
    arg.add_argument('--batch-orders',action='store_true')
    args=arg.parse_args()
    args.all_offsets=False
    batched_modes={}
    if args.batch_orders:
        from batched import safe_replay
        from risk_fixed import specs as rounding_specs

        batched_modes={
            'A_batch8':{},
            'F_batch8':{'adaptive':False},
            **{'F_'+name:spec for name,spec in rounding_specs()},
        }

    if args.reg is None:args.reg="72" if args.layer==27 else "83"
    if args.last is None:args.last=64 if args.layer==27 else 0
    if args.direct is None:args.direct=2 if args.layer==27 else 32
    if not args.indices:
        args.indices=','.join(str(i) for i in range(128) if (i%16>=8)==(args.layer==27))
    prev=None
    files=None
    kb,vb=map(int,args.reg)
    for row,q,k,v in R.inputs(args):
        if row['id'][1]!=args.layer:raise ValueError('unexpected layer')
        ident=row['id'][:3]
        pages=row['n']//32
        H=args.last
        assert 0<=H<=pages and 0<=args.direct<pages
        P=pages-args.direct;warm=max(0,H-args.direct)
        assert warm<P
        ek,ev=[xx[:P*32].reshape(P,32,128) for xx in (k,v)]
        tk,tv=k[P*32:],v[P*32:]
        vc=data=rejected=None
        regsize=(1664 if vb else 1408)+512*(kb+vb)
        warmsize=1408+512*args.coarse
        size=(P-warm)*regsize+warm*warmsize
        if args.exact_files and ident!=prev:
            if files is not None:files.close()
            files=ExactFile(R,ek,ev,(P-warm,kb,vb,args.coarse),args.reuse_moments)
        try:
            with np.errstate(invalid="raise",over="raise",divide="raise"):
                if ident!=prev:
                    hdr=seal(ek,ev,kb,vb,warm,args.coarse)
                    if files is not None:files.verify_proxy(ek,ev,hdr)
                    prev=ident
                data=setup(q,ek,ev,tk,tv,hdr,files)
                vc=data[4]()
        except (ArithmeticError,ValueError,AssertionError) as exc:
            data=None
            rejected=repr(exc)
        if data is None:
            # Pay a complete initial pass with wide folds on rejection.
            tape_bytes=COEFFICIENT_BYTES if files is not None else 144
            common=size+640+2048+512*len(tk)+2*align(tape_bytes*P)+16384*((P+31)//32)
        else:common=data[-1]
        ref=dense_reference_bounds(q,k,v) if args.audit else None
        dense_ref=ref
        def complete():
            nonlocal dense_ref
            if files is not None:
                raw_k,raw_v=files.dense(tk,tv)
                if dense_ref is None:dense_ref=dense_reference_bounds(q,raw_k,raw_v)
            elif dense_ref is None:dense_ref=dense_reference_bounds(q,k,v)
            return R.checked_dense(dense_ref)
        pol={};events={};reads={};commands={};live_decisions={}
        available=policies(warm,args.small)
        active=args.methods.split(',') if args.methods else (*available,*batched_modes)
        for name in active:
            if files is not None:files.reset()
            if name in batched_modes:
                rec,Y=safe_replay(data,vc,complete,512*len(k),common,**batched_modes[name])
                event=dict(dense_bytes=rec['completion'],retired=False)
                if rec['completion']:event['reason']=rec['reason']
                live=np.ones(P,bool);live[rec['ids']]=False
                commands[name]=rec['cmd']
                live_decisions[name]=int(rec['read']>0)
                n=len(rec['ids'])
                # The file ledger below accounts for named reads. Remove the
                # estimate in batched.charge before issuing the common receipt.
                total=rec['charged']-1536-rec['cmd']-(256*n if files is not None else 0)
                pol[name]=[total,n,int(n>0),rec['write'],rec['read'],0,
                           rec['pressure'],rec['error'],hashlib.sha256(live.tobytes()).hexdigest()[:12],
                           len(rec['stages'])]
                if ref is not None:
                    upper=float(reference_error_bounds(Y,ref)[1].max())
                    assert upper<=rec['pressure']
                    pol[name].append(upper)
                if args.trace:
                    trace=[]
                    start=0
                    for count in rec['stages']:
                        trace.append(dict(ids=rec['ids'][start:start+count]))
                        start+=count
                    assert start==n
                    pol[name].append(trace)
            else:
                pol[name],Y,event=plan(data,vc,available[name],complete,512*len(k),
                                      common,P,ref,args.trace,rejected)
            if event['dense_bytes'] or event['retired']:events[name]=event
            if files is not None:
                if event['dense_bytes']!=files.fallback or len(files.opens)!=pol[name][1]:
                    raise RuntimeError("exact-page and fallback ledger mismatch")
                if args.trace:
                    planned=[j for wave in pol[name][-1] for j in wave['ids']]
                    if planned!=files.opens:raise RuntimeError("unplanned exact page read")
                rescans=int(pol[name][5])
                rescan_extra=rescans*(align(COEFFICIENT_BYTES*P)-align(144*P))
                pol[name][0]+=files.directory_reads+rescan_extra
                reads[name]={"raw_bytes":len(files.opens)*RAW_BYTES,
                             "coefficient_bytes":files.directory_reads,
                             "fallback_bytes":files.fallback}
        sealcost=(pages-H)*regsize+H*warmsize+640
        cfg=[args.reg,0,args.last,args.coarse,True,args.direct,False]
        row.update(dense=min(row['packed_first'],row['packed_fixed'])+2048,P=pages,
                   direct=args.direct,H=H,prefill=sealcost+pages*16384,cfg=cfg,
                   lambda_k=None if data is None else hdr[-1],
                   lambda_v=None if data is None else hdr[-2],common=common,
                   pol=pol,completion=events)
        if files is not None:row['file_reads']=reads
        if commands:row.update(commands=commands,live_decisions=live_decisions)
        print(json.dumps(row,separators=(',',':'),sort_keys=True,allow_nan=False),flush=True)
    if files is not None:files.close()
if __name__=='__main__':main()
