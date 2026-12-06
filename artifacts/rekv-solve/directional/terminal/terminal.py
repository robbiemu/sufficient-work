"""Bounded terminal plan for split K8/V4 compact checkpoints.
Import beside compact_state. All control forecasts are initial-only except apc,
which uses only the last committed checkpoint and observed C records.
The CPU enumerates in short blocks. A device implementation can stream the
same lexicographic comparison with a resident stack.
"""
import hashlib
import itertools
import numpy as np
import compact_state as cs
from choose_lp import plan
from smallplan import pool
BIDS=np.array([10880,12800,16384,16384,16384],dtype=np.int64)

def split_order(K,R,pressure):
    now=np.zeros(K.shape[1],dtype=np.uint8)
    order=plan(K,R,pressure,BIDS,now,"a",50.e-6,True)
    L=len(order)
    if L<=128:return None
    heavy=K.max(0)>.003
    optional=np.flatnonzero(~heavy[order[:,0]])[-5:]
    if len(optional)!=5:return None
    fixed=np.delete(order,optional,axis=0)
    weight=2*heavy[fixed[:,0]]+(fixed[:,1]!=1)
    fixed=fixed[np.argsort(-weight,kind="stable")]
    front=min((L-1)//128*128,L-5)
    ix,act=fixed.T
    now[ix]=act
    pv=pressure-K[:,ix[act&1!=0]].sum(1)-R[:,ix[act&2!=0]].sum(1)
    cand=pool(K,R,now,BIDS,order[optional],pv,1,"a")
    return fixed[:front],fixed[front:],order[optional],cand,now

def enumerate_tail(now,gain,risk,zrat,shared,body_count,margin):
    """Minimize price at the target. At equal price, minimize peak pressure."""
    ops={0:(0,1,3),1:(0,2),2:(0,1)}
    it=itertools.product(*(ops[k] for k in now))
    priceper=np.where(now[:,None]==0,BIDS[None,:3],16384)
    priceper[shared]-=BIDS[now[shared]-1,None]
    tag=None
    total=0
    for batch in iter(lambda:list(itertools.islice(it,256)),[]):
        patterns=np.asarray(batch,dtype=int)
        cost=np.zeros(len(patterns),dtype=int)
        diff=np.zeros((6,len(patterns)))
        for i in range(len(now)):
            a=patterns[:,i]
            cost+=np.where(a>0,priceper[i,a-1],0)
            diff+=np.where(a[None,:]>0,gain[:,i,a-1],0.)
        length=body_count+np.count_nonzero(patterns[:,~shared],axis=1)
        cost+=8192*((length+127)//128)
        loss=((risk[:,None]-diff)/zrat[:,None]).max(0)
        good=loss<=-1e-6*margin
        if good.any():
            j=np.argmin(np.where(cost==cost[good].min(),loss,np.inf))
            rank=(0,cost[j],loss[j])
        else:
            j=loss.argmin()
            rank=(1,loss[j])
        if tag is None or rank<tag:
            tag=rank
            best=patterns[j]
            best_loss=loss[j]
        total+=len(patterns)
    return best,float(best_loss),total

def run(data,row,mode="apc",margin=0,trace=False,complete=None,nudges=None,
        free=None):
    """Return a charged record and the guard-checked BF16 output.
    Forecast modes s* never consume observations except to stop. ssy and
    ssd take externally generated initial-only snap/dictionary numerators.
    Free checks are counterfactual and may use fwd/rev/last/rate.
    """
    assert cs.SHORT=="trio" and mode in ("apc","spc","ssc","ssy","ssd","sse","ssh")
    P,V,U,base,A,B,C,opened,target,ds,Cs,wide=data
    y0,t0,p0,h0=cs.issue(base,V,U)
    z0=base[0]
    an=A/(V*z0[:,None]);bn=B/z0[:,None];cn=C/(V*z0[:,None])
    geo=split_order((A+t0[:,None]*B)/(V*z0[:,None]),cn,p0) if h0.any() else None
    if geo is None:
        rec,y=cs.run(data,row,8,4,False,"lpsn1~50",128,trace,complete)
        rec["terminal"]=False
        return rec,y
    prefix,body,optional,cand,tm=geo
    adaptive=mode=='apc'
    # The following sums and candidate subsets can be emitted during
    # initial ordering while its coefficient tape is still resident.
    proj=body if adaptive else np.vstack([prefix,body])
    ix,ac=proj.T
    ks=ix[ac&1!=0];vs=ix[ac&2!=0];kps=ix[ac==1]
    sn=cn if mode[1]=='p' else Cs/(V*z0[:,None])
    dz=np.zeros_like(cn) if mode[1]=='p' else ds
    red=an[:,ks].sum(1)+cn[:,vs].sum(1)+(cn-sn)[:,kps].sum(1)
    bred=bn[:,ks].sum(1)
    mass=dz[:,ks].sum(1)
    # per-candidate prefix C updates; no C tape update outside the pool
    c_record=cn[:,cand].copy()
    c_seen=np.zeros(len(cand),bool)
    counts=np.zeros(5,int)
    steps=0; repairs=[]; reranks=0;states=0;pick=[];hist=[];pred=None
    st=base;now=np.zeros(P,np.uint8);used_dense=False
    stopped=False
    def step(oo):
        nonlocal st,steps,wide,stopped,used_dense
        for start in range(0,len(oo),128):
            if stopped:return
            wave=oo[start:start+128]
            assert len(np.unique(wave[:,0]))==len(wave)
            lengths=range(1,len(wave)+1) if free else (len(wave),)
            for size in lengths:
                ids,act=wave[:size].T
                old=now[ids];new=old|act
                assert np.all(old!=new)
                temp,j,ce=opened(ids,old,new,st)
                z,n,err,ww=cs.compact_checkpoint(temp[0],temp[1],temp[4],U)
                state=(z,n,temp[2],temp[3],err,temp[5])
                invalid=not ((z>0).all() and np.isfinite(z).all() and np.isfinite(n).all())
                if not invalid:
                    y,t,pr,h=cs.issue(state,V,U)
                    invalid=not np.isfinite(pr).all()
                    if not invalid and not h.any():break
            if adaptive and pred is None and len(j):
                shared,ic,ij=np.intersect1d(cand,j,return_indices=True)
                c_record[:,ic]=ce[:,ij]/(z0[:,None]*V)
                c_seen[ic]=True
            st=state;steps+=1;wide+=ww
            counts[:]+=np.bincount(np.where(old==0,act-1,old+2),minlength=5)
            now[ids]=new
            if trace:hist.append([ids.tolist(),act.tolist()])
            used_dense=bool(invalid or (h.any() and (now==3).all()))
            stopped=used_dense or not h.any()
    # Static arms make their terminal choice before the first exact read.
    if adaptive:step(prefix)
    if not stopped:
        z,f,au,bu,_,_=st
        y,t,p,_=cs.issue(st,V,U)
        c=np.linalg.norm(f/z[:,None]-y,axis=-1)/V
        numeric=p-c-(au+t*bu)/(V*z)
        zrat=z/z0+mass
        if mode[2] in "yd":
            nn=(nudges[0][:,ks,:].sum(1)+nudges[1][:,vs,:].sum(1)
                if mode[2]=='d' else nudges[:,ks,:].sum(1))
            q=(f/z0[:,None]+nn)/zrat[:,None]
            yo=cs.round_bf16(q)
            t=np.linalg.norm(yo,axis=-1)+.05*V
            c=np.linalg.norm(q-yo,axis=-1)/V
        if mode[2] in "eh":
            ulp=np.exp2(np.frexp(np.maximum(np.abs(f/z[:,None]),2.**-126))[1]-8)
            expect=np.linalg.norm(ulp,axis=-1)/(np.sqrt(12)*V)
            c=expect if mode[2]=='e' else (c+expect)*.5
        ratio=t/V;rhs=.05-c-numeric-.15e-6
        risk=au/(z0*V)-red+ratio*(bu/z0-bred)-rhs*zrat
        def gains(ix):
            k=an[:,ix]+bn[:,ix]*ratio[:,None]+rhs[:,None]*dz[:,ix]
            v=cn[:,ix];s=sn[:,ix]
            g=np.stack([k+(v-s),v,k+v],axis=2)
            g[:,tm[ix]==1,1]=s[:,tm[ix]==1]
            g[:,tm[ix]==2,0]=k[:,tm[ix]==2]
            return g
        gain=gains(cand)
        gain[:,c_seen,1]=c_record[:,c_seen]
        shared=np.isin(cand,body[:,0])
        sel,pred,states=enumerate_tail(tm[cand],gain,risk,zrat,shared,len(body),margin)
        loc=np.flatnonzero(sel)
        chosen=np.column_stack((cand[loc],sel[loc]))
        pick=chosen.tolist()
        residual=risk-gain[:,loc,sel[loc]-1].sum(1)
        oo=body.copy()
        last=chosen[~shared[loc]]
        for p,a in chosen[shared[loc]]:
            oo[oo[:,0]==p,1]|=int(a)
        if free=='rev':
            last=last[::-1]
        if free=='last':
            rank={int(p):j for j,(p,_) in enumerate(optional)}
            last=last[np.argsort([-rank.get(int(p),-1) for p,_ in last],kind="stable")]
        if free=='rate':
            ix,act=last.T
            rates=np.maximum(risk/zrat,0)@gain[:,np.searchsorted(cand,ix),act-1]/BIDS[act-1]
            last=last[np.argsort(-rates,kind='stable')]
        if not adaptive:step(prefix)
        step(np.vstack((oo,last)))
        def adjust(j,a):
            if a==1:gain[:,j,1]=gain[:,j,2]-gain[:,j,0]
            if a==2:gain[:,j,0]=gain[:,j,2]-gain[:,j,1]
        for j in loc:adjust(j,int(sel[j]))
        while not stopped:
            h=int(np.argmax(residual/zrat))
            def repair(ix,g):
                k=now[ix]
                ok=np.column_stack([k&1==0,k&2==0,k==0])
                cost=np.where(k[:,None]==0,BIDS[None,:3],16384)
                rate=np.where(ok,g[h]/cost,-np.inf)
                j,a=np.unravel_index(rate.argmax(),rate.shape)
                return int(ix[j]),int(a+1),rate[j,a],g[:,j,a]
            ii,aa,val,estimate=repair(cand,gain)
            if val<=1.e-12:
                broad=gains(np.arange(P))
                broad[:,cand]=gain
                ii,aa,_,estimate=repair(np.arange(P),broad)
                reranks+=1
            step(np.array([[ii,aa]]))
            repairs.append([ii,aa]);residual-=estimate
            if ii in cand:adjust(int(np.searchsorted(cand,ii)),aa)
    if used_dense:
        if complete is None:raise ArithmeticError("checked dense completion required")
        y,pr=complete()
        error=float(pr.max())
    else:
        y,yt,pr,h=cs.issue(st,V,U)
        error=float(max(cs.norm(y-target))/V)
        assert not h.any() and error<=pr.max() and pr.max()<=.05
    base_charge=(7552+96)*P+row['dense']-16384*P+2176+8192*((P+31)//32)
    # Grant the static terminal choices, snap arithmetic and dictionary free.
    primary=512+128*len(cand)+128*int(c_seen.sum()) if adaptive else 0
    recost=primary+48*P*reranks
    traffic=int(BIDS@counts)
    charged=base_charge+traffic+recost+8192*(steps+wide)+int(used_dense)*row['dense']
    r=dict(terminal=True,charged=charged,checked_dense_fallback=used_dense,
           recost=recost,counts=counts.tolist(),traffic=traffic,steps=steps,
           wide_checkpoints=wide,ids=hashlib.sha256(now.tobytes()).hexdigest(),
           bound=float(pr.max()),error=error,pick=pick,repairs=repairs,states=states,
           reranks=reranks,candidates=cand.tolist(),prefix=len(prefix),
           body=len(body),predicted_excess=pred)
    if trace:r.update(history=hist)
    return r,y
