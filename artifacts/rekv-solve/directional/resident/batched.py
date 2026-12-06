"""One observed selection of a complete order on up to 16 pages.

Call replay(stacked.setup(...), vc, ...) with the three initial scalar
forecast aggregates. Exact observations are available exclusively through
the supplied iterator. Raises on invalid state or failed full issuance.
"""
import struct, hashlib, itertools, functools
import numpy as np
import stacked as S
R=S.R
def encode(ids,g,A,B,near):
    count=len(ids)
    assert count<=16 and len(set(ids))==count and max(ids,default=0)<2048
    heads=np.argsort(-near)[:2]
    both=(near>-.002).sum()<=2
    exponent=[0]*4
    if both:
        values=np.concatenate((A[heads],B[heads]),axis=0)
        exponent=np.frexp(values.max(axis=1))[1]
        t=np.clip(np.rint(np.ldexp(values,(12-exponent)[:,None])),0,4095)
        width=12
    else:
        t=np.where(g<2.**-18,0.,np.clip(np.rint(np.log2(np.maximum(g,2.**-100))*16+285),1,255))
        width=8
    header=(int.from_bytes(struct.pack('<4h',*exponent),'little')<<16)
    header|=(count<<7)|(int(heads[1])<<4)|(int(heads[0])<<1)|int(both)
    words=[]
    for j in range(16):
        w=int(ids[j]) if j<count else 0
        w|=((header>>(5*j))&31)<<11
        if j<count:
            for i in range(len(t)):w|=int(t[i,j])<<(16+width*i)
        words.append(w)
    return struct.pack('<16Q',*words)
def decode(data,z,dis,V):
    words=struct.unpack('<16Q',data)
    header=sum(((w>>11)&31)<<(5*j) for j,w in enumerate(words))
    exponent=struct.unpack('<4h',(header>>16).to_bytes(8,'little'))
    count=(header>>7)&31
    heads=np.array([(header>>1)&7,(header>>4)&7])
    both=bool(header&1)
    ids=np.array([w&2047 for w in words[:count]],dtype=int)
    width=12 if both else 8
    t=np.array([[(w>>(16+width*j))&((1<<width)-1) for w in words[:count]] for j in range(48//width)],float)
    if both:
        v=np.ldexp(t,(np.array(exponent,dtype=int)-12)[:,None])
        score=np.zeros((6,count))
        score[heads]=(v[:2]+v[2:]*dis[heads,None])/(V*z[heads,None])
    else:score=np.where(t==0,0.,2.**((t-285)/16))
    return ids,score
@functools.lru_cache(maxsize=24)
def combos(n,k):
    return np.array(tuple(itertools.combinations(range(n),k)))
def cover(g,need):
    active=np.flatnonzero(need>0)
    if len(active)<=1:
        j=need.argmax()
        order=np.argsort(-g[j])
        return order[:np.searchsorted(g[j,order].cumsum(),need[j])+1]
    h=g[active]
    mx=np.maximum(h.max(axis=1),1.e-10)
    h=h/mx[:,None];req=need[active]/mx
    k0=np.max((np.sort(h,axis=1)[:,::-1].cumsum(1)<req[:,None]).sum(1))+1
    for k in range(k0,len(h[0])+1):
        sub=combos(len(h[0]),k)
        value=np.min(h[:,sub].sum(2)-req[:,None],axis=0)
        if value.max()>=0:
            take=sub[value.argmax()]
            return take[np.argsort(-h[:,take].sum(0))]
    return np.arange(len(g[0]))
def order(ids,g,need):
    win=cover(g,need)
    live=np.ones(len(ids),bool);live[win]=False
    left=need-g[:,win].sum(1)
    out=win.tolist()
    while live.any():
        c=np.flatnonzero(live)
        d=left if left.max()>0 else left-left.max()+.00001
        h=d>0
        r=g[h][:,c]/np.maximum(d[h,None],1.e-10)
        score=np.minimum(r,1).sum(0)+.001*(r/(1+r)).sum(0)
        j=c[score.argmax()];live[j]=False;out.append(j);left-=g[:,j]
    return ids[out]
def initial(x,vc,reserve,adapt,hard=None):
    base,check,_,_,_,V,a,A,B,C,U,common=x
    P=A.shape[1]
    assert P<=2048
    Y,dis,pr,done=check(base)
    if done:return (),(),False,0
    z=base[0]
    crisk,coher,zdev=vc[:3]
    cut=R.norm(Y-base[1]/z[:,None])/V
    f=hard[0] if hard is not None else 1
    est=V*(np.sqrt((dis/V)**2+(f*.9*crisk)**2)+f*.07*coher)
    rel=np.exp(-1.5*f*zdev)
    g=(A+B*est[:,None])/(V*z[:,None])
    mandatory=np.flatnonzero(((A+B*dis[:,None])/(V*z[:,None])).max(0)>.05)
    prlim=(.05-70e-6-cut)*rel-C/(V*z)
    ids=np.arange(P)
    cand=np.setdiff1d(ids,mandatory)
    sel=R.order(g[:,cand],g[:,cand].sum(1)-prlim) if len(cand) else cand
    init=np.r_[mandatory,cand[sel]]
    if not len(init):init=np.array([g.sum(0).argmax()])
    lim=max(1,len(mandatory),len(init)-reserve)
    prefix=init[:lim]
    rem=np.setdiff1d(ids,init)
    heads=np.flatnonzero((g[:,rem].sum(1)-prlim)/rel>-.004)
    if not len(heads):heads=np.arange(6)
    extra=rem[np.argsort(-g[heads][:,rem],axis=1)[:,:16]].T.ravel()
    pool=np.r_[init[lim:],extra]
    _,pos=np.unique(pool,return_index=True)
    cand=pool[np.sort(pos)][:16]
    rem=np.setdiff1d(ids,prefix)
    near=(g[:,rem].sum(1)-prlim)/rel
    use=bool(adapt and (near>-.002).sum()>=2 and len(cand))
    if len(prefix)>=32:
        bm=np.zeros(P,np.uint8);bm[prefix]=1
        cmd=np.packbits(bm).tobytes()
        prefix=np.flatnonzero(np.unpackbits(np.frombuffer(cmd,dtype=np.uint8)))
    else:
        cmd=prefix.astype('<u4').tobytes()
        prefix=np.frombuffer(cmd,'<u4')
    if not len(cand):return prefix,[],False,2*S.align(len(cmd))
    if hard is not None:
        assert not adapt
        import risk_fixed
        wave=risk_fixed.plan(hard,x,cut,dis,g,rel,cand,rem)
        return prefix,wave,False,2*S.align(len(cmd))
    buf=encode(cand,g[:,cand]/rel[:,None],A[:,cand],B[:,cand],near)
    assert len(buf)==128
    if not use:buf=order(*decode(buf,z*rel,est,V),near)
    return prefix,buf,use,2*S.align(len(cmd))
def replay(x,vc,*,reserve=8,adaptive=True,spent=None,hard=None):
    if spent is None:spent={}
    base,check,opened,error,_,V,a,A,B,C,U,common=x
    st=base
    Y,dist,pr,done=check(st)
    prefix,buf,use,cmd=initial(x,vc,reserve,adaptive,hard)
    spent.update(cmd=cmd,write=128 if use else 0,read=0,broad=0,ids=[],stages=[])
    P=A.shape[1]
    ids=spent['ids'];stages=spent['stages']
    def stage(wave):
        nonlocal st,Y,dist,pr,done
        stream=opened(st,wave)
        stages.append(0)
        for j in wave:
            ids.append(int(j));stages[-1]+=1
            st=next(stream)
            z,n,au,bu=st[:4]
            if not (z>0).all():raise ArithmeticError("invalid mass")
            if (au>.05*V*z).any():continue
            y=R.J.round_bf16(n/z[:,None])
            if (au+bu*R.distance_upper(y,a)>.05000000001*V*z).any():continue
            Y,dist,pr,done=check(st)
            if done:return
        Y,dist,pr,done=check(st)
    if not done:
        if not use and len(buf):spent['cmd']+=128
        stage(prefix)
        if not done and len(buf):
            if use:
                spent['read']=128
                wave=order(*decode(buf,st[0],dist,V),pr-.05)
                spent['cmd']+=256
            else:
                wave=buf;spent['cmd']+=128
            stage(wave)
        if not done and len(ids)<P:
            # Explicit deterministic continuation. No coefficient tape reread.
            # First-stage IDs and shortlist are sufficient to form the complement.
            wave=np.setdiff1d(np.arange(P),ids)
            spent['broad']+=2*S.align(4*len(wave))+2*S.align((P+7)//8)+16384
            stage(wave)
        if not done:
            st=(*st[:2],np.zeros(6),np.zeros(6),*st[4:])
            Y,dist,pr,done=check(st)
            if not done:raise ArithmeticError("fully opened guard rejected")
    assert done and len(ids)==len(set(ids))
    rb=float(pr.max())
    err=float(error(Y)) if error is not None else None
    assert rb<=.05 and (err is None or err<=rb)
    bill=charge(common,spent,error is None)
    return dict(charged=bill,observed=use,pressure=rb,error=err,**spent),Y

def charge(common,spent,ondemand):
    ids=spent.get("ids",[])
    per_page=16384+(256 if ondemand else 0)
    return (common+1536+8192*bool(ids)+per_page*len(ids)
            +sum(spent.get(k,0) for k in ("cmd","write","read","broad")))

def safe_replay(x,vc,complete,raw_bytes,common,**spec):
    spent=dict(cmd=0,write=0,read=0,broad=0,ids=[],stages=[])
    try:
        if x is None:raise ArithmeticError("initial preparation rejected")
        with np.errstate(invalid="raise",over="raise",divide="raise"):
            out,Y=replay(x,vc,spent=spent,**spec)
        out["completion"]=0
        return out,Y
    except (ArithmeticError,ValueError) as exc:
        Y,pr=complete()
        rb=float(pr.max())
        assert rb<=R.down(.05)
        bill=charge(common,spent,x is None or x[3] is None)+raw_bytes
        return dict(charged=bill,completion=raw_bytes,reason=str(exc),
                    observed=bool(spent["read"]),pressure=rb,error=None,**spent),Y
