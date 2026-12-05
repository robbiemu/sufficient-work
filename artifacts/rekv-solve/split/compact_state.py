"""Replay independent exact K and V actions with certified compact checkpoints."""
import sys,hashlib,json,argparse
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "joint"))
import joint_freeze as J
from joint_freeze import (up,down,scores,norm_bounds,norm,usum,round_bf16,
  exp_bounds,positive_sum_bounds,_inverse_sqrt_bounds,measure,issue,prefixes)
serve=J.serve
def pin(path,holdout):
    if holdout==2:
        b=(Path(path)/"manifest.json").read_bytes()
        assert hashlib.sha256(b).hexdigest()=="e4f1bfc61b77595694bfa9e60a0935a82392ec40e532e3dc6206605a0639020e"
        for meta in json.loads(b)["prompts"]:
            yield Path(path)/meta["id"],dict(meta,length=meta["rows"]),0,range(4)
        return
    yield from serve(path,holdout)
J.serve=pin
SHORT=None


def compact_checkpoint(mass, numerator, numeric, max_value):
    # Use a wider checkpoint if the compact one would lose a positive
    # mass or produce an infinity.
    with np.errstate(over='ignore', under='ignore', invalid='ignore'):
        mass_words = mass.astype('<f4')
        numerator_words = numerator.astype('<f4')
    mass32 = np.frombuffer(mass_words.tobytes(), dtype='<f4').astype(float)
    numerator32 = np.frombuffer(numerator_words.tobytes(), dtype='<f4').reshape(numerator.shape).astype(float)
    if np.any(mass32 <= 0) or not np.isfinite(mass32).all() or not np.isfinite(numerator32).all():
        return mass, numerator, numeric, 1
    assert mass_words.nbytes + numerator_words.nbytes + 4*6*8 <= 4096
    mass_loss = np.maximum(up(mass32 - mass), up(mass - mass32))
    numerator_loss = norm(np.maximum(up(numerator32 - numerator), up(numerator - numerator32)))
    # Future binary64 additions can amplify a represented perturbation
    # by at most (1+2^-53)^(2^20). Allow a wider factor.
    loss = up((1. + 2.**-27) * np.maximum(mass_loss, up(numerator_loss/max_value)))
    return mass32, numerator32, up(numeric + loss), 0

def checked_dense(reference):
    from kv_cert_reference import reference_error_bounds

    y = round_bf16(reference.lower / 2 + reference.upper / 2)
    bound = reference_error_bounds(y, reference)[1]
    if not np.all(bound <= down(.05)):
        raise ArithmeticError("the dense enclosure did not verify a BF16 output within tolerance")
    return y, bound


def coeff(x):return prefixes(x,32)
def lsum(x):return positive_sum_bounds(x)[0]
def prep(q,k,v,n,hdr,kb,vb,retain):
    kt,vt,km,ko,rm,ro,vm,vo,box,lo,vo_proxy=hdr
    P=len(kt);end=P*32
    assert end<len(k)<=65536 and (abs(q)<=2.**16).all()
    assert (abs(k[end:])<=2.**16).all() and (abs(v[end:])<=2.**16).all()
    b=scores(q,k[end:])[1].max(axis=1)
    tail,NT,ET=measure(q,k[end:],v[end:],b)
    V=max(lo.max(),norm_bounds(v[end:])[0].max())
    U=max(vm.max(),vo_proxy.max(),norm(v[end:]).max())
    assert V>0
    u,N,E=measure(q,kt,vt,b)
    m=u.sum(-1); mu=usum(u); u2=norm(u)
    z0=tail.sum(-1)
    n0=NT
    initial_wide=0
    for start in range(0,P,32):
        stop=min(start+32,P)
        z0=z0+m[:,start:stop].sum(-1)
        n0=n0+N[:,start:stop].sum(1)
        z0,n0,ET,wide=compact_checkpoint(z0,n0,ET,U)
        initial_wide+=wide
    qn=up(norm(q)*_inverse_sqrt_bounds(128)[1])[:,None]
    d=np.minimum(up(qn*km),scores(abs(q),box)[1])
    d2=up(qn*ko)
    assert np.all(d>0) and np.all(d<=40)
    em1=up(exp_bounds(d,d)[1]-1)
    f=up(em1/d)
    B0=np.minimum(up(mu*em1),up(up(u2*f)*d2))
    C=coeff(np.minimum(up(mu*rm),up(u2*ro)))
    Ak=np.minimum(up(B0*vm),up(up(u2*em1)*vo))
    A=coeff(up(Ak+up(E*vm)))
    B=coeff(up(B0+E))
    if SHORT=='trio':
        # Three nonnegative endpoints in one 64-bit word. Exponent (11)
        # and high fraction (10) per scalar. Explicit encode/decode test.
        t=prefixes(np.stack((A,B,C)),22)
        low=np.uint64((1<<21)-1)
        code=t.view(np.uint64)>>42
        assert np.all(code<=low)
        tape=code[0]|(code[1]<<21)|(code[2]<<42)
        dec=np.stack([((tape>>h)&low)<<42 for h in (0,21,42)]).view(np.float64)
        assert np.array_equal(t,dec)
        A,B,C=dec
    if SHORT=='vm':
        A=up(B*coeff(vm))
    # At most four appearances of proxy and three of exact weights:
    # initial + two old/subtracted + two new/added terms.
    du=up(up(4*usum(mu))+usum(tail))
    base=(z0,n0,up(usum(A)+usum(C)),usum(B),ET,du)
    # Extra frozen predictor from snapping proxy K to nearest BF16.
    ws,_,_=measure(q,round_bf16(kt),vt,b)
    ds=(ws.sum(-1)-m)/z0[:,None]
    Cs=coeff(np.minimum(up(usum(ws)*rm),up(norm(ws)*ro)))
    # Offline ledger. A policy sees these quantities only at open().
    ke,ve=(x[:end].reshape(-1,32,128) for x in (k,v))
    w,Ne,Ee=measure(q,ke,ve,b)
    me=w.sum(-1)
    target=(Ne.sum(1)+NT)/(me.sum(-1)+tail.sum(-1))[:,None]
    if retain:
        ww=coeff(w)
        Ee=up(Ee+usum(up(ww-w)))
        w=ww;me=w.sum(-1)
        Ne=(w.transpose(1,0,2)@ve).transpose(1,0,2)
    we=usum(w)
    Ce=coeff(np.minimum(up(we*rm),up(norm(w)*ro)))
    if SHORT=="trio":Cs=prefixes(Cs,22);Ce=prefixes(Ce,22)
    N1=(w.transpose(1,0,2)@vt).transpose(1,0,2)
    N2=(u.transpose(1,0,2)@ve).transpose(1,0,2)
    nums=np.stack((N,N1,N2,Ne)).transpose(0,2,1,3)
    assert np.array_equal(J.codec(ke,kb,False),kt) and np.array_equal(J.codec(ve,vb,False),vt)
    def opened(ids,old,new,st):
        z,n,au,bu,ee,du=st
        K=ids[(old^new)&1!=0]
        VP=ids[(old==0)&(new&2!=0)]
        VE=ids[(old==1)&(new==3)]
        KP=ids[(old==0)&(new==1)]
        z=z+(me[:,K]-m[:,K]).sum(1)
        n=n+(nums[new,ids]-nums[old,ids]).sum(0)
        if len(K):
            au=up(au-lsum(A[:,K]))
            bu=up(bu-lsum(B[:,K]))
            ee=up(ee+usum(Ee[:,K]))
            du=up(du+up(3*usum(we[:,K])))
        if len(VP):au=up(au-lsum(C[:,VP]))
        if len(VE):au=up(au-lsum(Ce[:,VE]))
        if len(KP):au=up(up(au-lsum(C[:,KP]))+usum(Ce[:,KP]))
        return (z,n,au,bu,ee,du),KP,Ce[:,KP].copy()
    return P,V,U,base,A,B,C,opened,target,ds,Cs,initial_wide
def greedy(G,D,den,mode):
    # G and D enumerate normalized potential benefit and target excess by head.
    typ=mode.split('_')[-1]
    if typ.startswith("clip"):G=np.minimum(G,D[None,:,None])
    if typ.startswith("def"):G=G*D[None,:,None]
    if typ.startswith("max"):T=G.max(axis=1)
    else:T=G.sum(axis=1)
    return T/den
def run(data,row,kb,vb,retain,mode,blk,trace=False,complete=None):
    P,V,U,base,A,B,C,opened,target,ds,Cs,wide_count=data
    st=base
    now=np.zeros(P,np.uint8)
    y,yt,pr,h=issue(st,V,U)
    y0,t0,p0,h0=y,yt,pr,h
    c=C.copy()
    # Counter by action 0=>1,0=>2,0=>3,1=>3,2=>3, respectively.
    counts=np.zeros(5,int)
    # Exact K only must reread V proxy and residual scalars (one 128B line).
    # Exact V only must reread K proxy. Combined rebuilds each proxy.
    # Late V on exact-K can read saved 32-bit weights. Late K on exact-V
    # rereads raw V. With no retained weights, late V rereads exact K.
    bids=np.array([8192+512*(vb+1)+128+768*retain,8192+512*(kb+1),16384,
                       8192+(768 if retain else 8192),16384])
    K0=(A+t0[:,None]*B)/(V*base[0][:,None])
    C0=C/(V*base[0][:,None])
    virt=p0.copy()
    steps=0
    used_dense=False
    history=[]
    if mode.startswith('lp'):
        from smallplan import plan,limited,pool
        import re
        ma=re.search('n([0-9]+)',mode)
        NALT=int(ma[1]) if ma else None
        ma=re.search('x([0-9]+)',mode)
        backlog=int(ma[1]) if ma else 8
        nwrite=nread=nhull=nhigh=miss=nranks=nupdate=0
        cand=np.empty(0,int)
        ctl=mode[2];want='j' if 'j' in mode else 'a'
        order=[];plans=0
        if ctl=='w':
            # Expected BF16 relative residual, independent of exact reads.
            val=norm(y0)*.00165/V
            old=norm(base[1]-base[0][:,None]*y0)/(base[0]*V)
            virt+=val-old
        margin=.0003 if 'r3' in mode else (.001 if 'r1' in mode else (-.0001 if 'p1' in mode else 0.))

        if '~' in mode:
            margin=float(mode.split('~')[-1])*1.e-6
    while h.any():
        # Active heads frozen, forecasted or actual. All use actual stop.
        if mode.startswith(('f_','v','lp')):
            unc=p0 if mode.startswith('f_') else virt
            delta=.0003 if 'r3_' in mode else (.001 if 'r1_' in mode else 0)
            D=unc-(.05-delta)
            H=D>0
            if not H.any():
                D=virt-virt.max()+.0001;H=D>0
        else:
            D=pr-.05;H=h
        if mode.startswith(('a_','k_','w_','j_','mask_','z_')):
            if mode.startswith('mask_'):
                K=K0;R=C0
            else:
                K=(A+yt[:,None]*B)/(V*st[0][:,None])
                R=(C if mode.startswith('z_') else c)/(V*st[0][:,None])
        else:
            K=K0;R=C0
        bits=now==0
        if mode.startswith('lp'):
            if not len(order):
                plans+=1
                if ctl in ('a','m','z','b'):
                    pp=pr
                    if ctl in ('a','z'):
                        K=(A+yt[:,None]*B)/(V*st[0][:,None])
                        R=(C if ctl=='z' else c)/(V*st[0][:,None])
                    if ctl=='z':
                        pp=pr+((C-c)[:,now==1]).sum(1)/(V*st[0])
                    if ctl=='b':
                        R=c/(V*base[0][:,None])
                        pp=virt+((R-C0)[:,now==1]).sum(1)
                elif ctl in ('t','s'):
                    pred=(c if ctl=='t' else Cs)/(V*base[0][:,None])
                    zr=st[0]/base[0] if ctl=='t' else 1+ds[:,now&1!=0].sum(1)
                    cm=norm(base[1]-base[0][:,None]*y0)/(base[0]*V)
                    pp=(virt-cm+((pred-C0)[:,now==1]).sum(1))/zr+cm
                    K=K0/zr[:,None]
                    R=np.where(now[None,:]==1,pred,C0)/zr[:,None]
                else:pp=virt
                order=None
                if NALT is not None and plans>1:
                    nread+=len(cand)
                    order,kind=limited(K,R,pp,bids,now,want,margin,cand,not 'slow' in mode)
                    if kind=='hull':nhull+=1
                    elif kind=='highs':nhigh+=1
                    else:miss+=1
                if order is None:
                    order=plan(K,R,pp,bids,now,want,margin,True)
                    nranks+=1
                    nout=len(order)
                    if plans==1:
                        if 'half' in mode:nout=(len(order)+1)//2
                        elif 'trim' in mode:nout=max(1,len(order)-backlog)
                        elif 'last' in mode:nout=(len(order)-1)//blk*blk if len(order)>blk else len(order)
                        elif 'pilot' in mode:nout=1
                    if NALT is not None:
                        temp=now.copy()
                        rows,chosen=order[:nout].T
                        temp[rows]|=chosen.astype(np.uint8)
                        pv=pp-K[:,rows[chosen&1!=0]].sum(1)-R[:,rows[chosen&2!=0]].sum(1)
                        cand=pool(K,R,temp,bids,order[nout:],pv,NALT,want)
                        nwrite+=len(cand)
                    order=order[:nout]
            size=min(blk,len(order)) if 'fine' not in mode else min(blk,max(1,len(order)-4))
            items=order[:size];order=order[size:]
            ids,act=items.T
        else:
            da=np.stack((np.where(bits,bids[0],bids[4]),np.where(bits,bids[1],bids[3]),np.full(P,bids[2])))
            a,b=K[H],R[H]
            T=greedy(np.stack((a,b,a+b)),D[H],da,mode)
            T[0,now&1!=0]=-np.inf
            T[1,now&2!=0]=-np.inf
            T[2,~bits]=-np.inf
            if mode.startswith(('k_','vk_')) and bits.any(): T[1:,:]=-np.inf
            if mode.startswith(('w_','vw_')) and bits.any(): T[::2,:]=-np.inf
            if mode.startswith(('j_','vj_')): T[:2,:]=-np.inf
            t=T.max(axis=0)
            ids=np.argsort(-t,kind='stable')[:blk]
            ids=ids[np.isfinite(t[ids])]
            assert len(ids)>0
            act=T[:,ids].argmax(axis=0)+1
        old=now[ids]
        new=old|act
        assert np.all(old!=new)
        actions=np.where(old==0,act-1,2+old)
        counts+=np.bincount(actions,minlength=5)
        if trace:
            history.append(dict(pp=pp.tolist() if mode.startswith("lp") else None,plan_id=plans if mode.startswith("lp") else None,deltaC=(((c-C)[:,now==1]).sum(1)/(V*st[0])).tolist(),ids=ids.tolist(),act=act.tolist(),H=H.tolist(),pr=pr.tolist(),virt=virt.tolist(),z_ratio=(st[0]/base[0]).tolist()))
        now[ids]=new
        virt-=K0[:,ids[act&1!=0]].sum(-1)+C0[:,ids[act&2!=0]].sum(-1)
        st,kids,ce=opened(ids,old,new,st)
        mass,numerator,au,bu,numeric,du=st
        mass,numerator,numeric,wide=compact_checkpoint(mass,numerator,numeric,U)
        st=(mass,numerator,au,bu,numeric,du)
        wide_count+=wide
        c[:,kids]=ce
        # Candidate Av need only be updated once exact K actually arrives.
        if mode.startswith('lp') and ctl in ('a','t','b'):
            nupdate+=int(np.isin(kids,cand).sum())
        if trace:history[-1].update(kids=kids.tolist(),cratio=(ce/C[:,kids]).tolist())
        steps+=1
        if np.any(st[0] <= 0) or not np.isfinite(st[0]).all() or not np.isfinite(st[1]).all():
            used_dense=True
            break
        y,yt,pr,h=issue(st,V,U)
        if not np.isfinite(pr).all() or (h.any() and np.all(now==3)):
            used_dense=True
            break
    if used_dense:
        if complete is None:
            raise ArithmeticError("checked dense completion is required for the mixed state")
        y,pr=complete()
        e=float(pr.max())
    else:
        e=float(max(norm(y-target))/V)
        assert e<=pr.max()
    # Coefficients charged in both directions, kept resident thereafter.
    side=512*(kb+vb)+1408
    traffic=int(bids@counts)
    common=side*P+row['dense']-16384*P
    width={None:72,"vm":52,"trio":48}[SHORT]
    dense_completion=row['dense'] if used_dense else 0
    cost=common+width*P*(1+int(steps>0))+traffic+dense_completion
    spill=cost+16384*((P+31)//32+steps)+(width+8)*P*(plans if mode.startswith('lp') else steps)
    digest=hashlib.sha256(now.tobytes()).hexdigest()
    r=dict(counts=counts.tolist(),steps=steps,bytes=cost,traffic=traffic,spill=spill,error=e,bound=float(pr.max()),ids=digest)
    r.update(prepared=True, checked_dense_fallback=used_dense, dense_completion_bytes=dense_completion)
    if mode.startswith('lp'):
        # Replan reads and writes are 64 B/entry, including six head
        # coefficients, ID and eligibility. Sparse exact Av updates pay
        # one 128 B transaction. An extra full ranking from scratch costs
        # the broad tape pass. Initial LP's internal solver workspace,
        # later solver scratch, and index list are resident.
        recost=64*(nwrite+nread)+128*nupdate+48*P*max(0,nranks-1)
        paid=cost+recost
        tested=paid+8192*((P+31)//32+steps+wide_count)
        r.update(plans=plans,paid=paid,tested=tested,recost=recost,wide_checkpoints=wide_count,pool=[nwrite,nread,nupdate],ranking=[nranks,nhull,nhigh,miss])
        # First obtain the prefix norm caps. Price a separate aligned
        # line read before the compact scan even when the page is later cached.
        r["prefetched_norm_bytes"]=128
        r["append_and_output_bytes"]=2048
        r["charged"]=tested+128+2048
    if trace:r.update(history=history)
    return r,y
modes="a_sum,v_sum,v_clip,vr3_sum,vr1_sum,v_max,f_sum,mask_sum,z_sum,a_clip,a_max,vk_sum,vw_sum,vj_sum"
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('captures')
    ap.add_argument('--format',default='84')
    ap.add_argument('--blk',default=8,type=int)
    ap.add_argument('--modes',default=modes)
    ap.add_argument('--indices',default='')
    ap.add_argument('--holdout',type=int,default=0)
    ap.add_argument('--retain',action='store_true')
    ap.add_argument('--audit',action='store_true')
    ap.add_argument('--trace',action='store_true')
    ap.add_argument('--joint',action='store_true')
    ap.add_argument('--short',choices=['vm','trio'])
    args=ap.parse_args()
    global SHORT
    SHORT=args.short
    kb,vb=map(int,args.format)
    pick=list(map(int,args.indices.split(','))) if args.indices else []
    prev=None
    for row,q,k,v,n in J.jobs(args.captures,args.holdout,pick[0] if pick and len(pick)==1 else -1):
        i=row['i']
        if pick and i not in pick:continue
        ref=None
        if args.audit:
            from kv_cert_reference import dense_reference_bounds,reference_error_bounds
            ref=dense_reference_bounds(q,k,v)

        def complete():
            nonlocal ref
            if ref is None:
                from kv_cert_reference import dense_reference_bounds
                ref=dense_reference_bounds(q,k,v)
            return checked_dense(ref)
        row.update(append=512,side_seal=(512*(kb+vb)+1408)*(n//32),format=[kb,vb,args.blk,args.retain],pol={})
        try:
            if prev!=i//4:
                hdr=J.seal(k,v,n,kb,vb)
                prev=i//4
            data=prep(q,k,v,n,hdr,kb,vb,args.retain)
        except (AssertionError, ArithmeticError):
            _, bound = complete()
            pages = n//32
            # A full charged proxy scan upper-bounds work before rejection.
            scan = (512*(kb+vb)+1408+144)*pages + row['dense'] - 16384*pages
            checkpoint = 16384*((pages+31)//32)
            fallback = dict(
                prepared=False, checked_dense_fallback=True, dense_completion_bytes=row['dense'],
                append_and_output_bytes=2048, prefetched_norm_bytes=128,
                error=float(bound.max()), bound=float(bound.max()), wide_checkpoints=0,
                bytes=scan+row['dense'], paid=scan+row['dense'], recost=0, steps=0,
                tested=scan+row['dense']+checkpoint, charged=scan+row['dense']+checkpoint+2176)
            row['pol'].update({mode:fallback for mode in args.modes.split(',') if mode!='-'})
            print(json.dumps(row,separators=(',',':')),flush=True)
            continue
        if args.joint:
            joint_data=J.score(q,k,v,n,hdr,kb,vb)
            for m in ('a3','vr3','vr6','fixed'):
                rec,y=J.run(joint_data,row,kb,vb,m,32)
                row['pol']['joint_'+m]=rec
        for mode in args.modes.split(','):
            if mode=='-':continue
            m,bs=mode.split(':') if ':' in mode else (mode,args.blk)
            rec,y=run(data,row,kb,vb,args.retain,m,int(bs),args.trace,complete)
            if args.audit:
                e=reference_error_bounds(y,ref)[1]
                assert e.max()<=rec["bound"]
                rec["reference_upper"]=float(e.max())
            row['pol'][mode]=rec
        print(json.dumps(row,separators=(',',':')),flush=True)
if __name__=='__main__':main()
