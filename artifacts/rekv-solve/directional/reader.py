"""Development-only outward, centered and directional whole-page reader."""
import gzip,hashlib,json,sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "joint"))
import joint_freeze as J
sys.path.insert(0, str(HERE.parent / "split"))
from compact_state import compact_checkpoint,checked_dense
from kv_cert_intervals import distance_upper
from joint_freeze import up,down,positive_sum_bounds,usum,norm,norm_bounds,prefixes,exp_bounds,_inverse_sqrt_bounds,measure
def code(x,b):
    if b==0:
        mu=x.mean(1,keepdims=True).astype('f4').astype(float);step=np.ones_like(mu[:,0])
        y=np.broadcast_to(mu,x.shape)
    else:
        lo=x.min(axis=1,keepdims=True); hi=x.max(axis=1,keepdims=True)
        step=((hi-lo)/(2**b-1)).astype('f2').astype(float)
        step[step==0]=2.**-24
        g=np.rint((x-lo)/step).clip(0,2**b-1)
        offset=(x-g*step).mean(1,keepdims=True).astype('f4').astype(float)
        y=offset+step*g;step=step[:,0]
    return y,step
def order(G,d):
    from scipy.optimize import linprog
    d=d.copy();H=d>0
    if not H.any():return np.array([],dtype=int)
    h=G[H];need=d[H]
    if H.sum()==1:
        p=np.argsort(-h[0]);p=p[:np.searchsorted(h[0,p].cumsum(),need[0])+1];return p
    r=linprog(np.ones(len(G[0])),-1e3*h,-1e3*need,bounds=(0,1),method='highs-ds')
    if not r.success: return np.array([np.argmax(G.sum(0))])
    pr=-r.ineqlin.marginals@h
    ix=np.flatnonzero(r.x>=1-1e-7)
    ix=ix[np.argsort(-pr[ix])]
    left=need-h[:,ix].sum(-1)
    while left.max()>1.e-11:
        live=(left>0);score=np.minimum(h[live]/left[live,None],1.).sum(0)+1.e-9*pr
        score[ix]=-np.inf;k=np.argmax(score)
        if k in ix:break
        ix=np.r_[ix,k];left-=h[:,k]
    return ix
def cap(x,b,key):
    y,d=code(x,b)
    assert max(abs(x).max(),abs(y).max())<=2.**13
    assert np.all(d>=2.**-24) and np.all(d<=2.**15)
    if b:
        lo=x.min(axis=1,keepdims=True)
        g=np.rint((x-lo)/d[:,None,:]).clip(0,2**b-1).astype(np.uint8)
        planes=np.stack([np.packbits(g>>l&1,axis=2) for l in range(b)])
        gg=sum(np.unpackbits(planes[l],axis=2)<<l for l in range(b))
        off=(x-g*d[:,None,:]).mean(1,keepdims=True).astype('f4')
        assert planes.nbytes+d.astype('f2').nbytes+off.nbytes==len(x)*(512*b+768)
        assert np.array_equal(y,off.astype(float)+gg*d[:,None,:])
    else:assert y[:,0].astype('f4').nbytes==512*len(x)
    r=x-y
    # At most 2^14 per term; single subtract error <= 2^-38. The computed
    # average over 32 terms adds <2^-33 absolute error per coordinate.
    mu=up(norm(r.mean(1))+2.**-27)
    m,s=J.sealed_norm(r,2.**-38)
    if key:
        xhat=r/d[:,None,:]
        assert abs(xhat).max()<=2.**20
        sm,ss=J.sealed_norm(xhat,2.**-13)
        return y,d,mu,m,s,sm,ss
    c=y.mean(1)
    assert abs(c).max()<=2.**14
    vm,vs=J.sealed_norm(x-c[:,None,:],2.**-37)
    return y,c,mu,m,s,vm,vs
def seal(k,v,kb,vb,count,kh=4,vh=0):
    g=len(k)-count
    def stream(x,b,bh,key):
        first=cap(x[:g],b,key)
        if count==0:return first
        second=cap(x[g:],bh,key)
        return tuple(np.concatenate((a,b)) for a,b in zip(first,second))
    K=stream(k,kb,kh,True)
    V=stream(v,vb,vh,False)
    U=max(norm(v).max(),norm(V[0]).max())
    lo=norm_bounds(v)[0].max()
    anchor=V[1].mean(0).astype('f4').astype(float)
    def size(b,c):return (1664 if c else 1408)+512*(b+c)
    return K,V,lo,U,anchor,g*size(kb,vb)+count*size(kh,vh)
def add(x,y):return up(x+y)
def mul(x,y):return up(x*y)
def coeff(q,K,V,u,E,t,a,U):
    ky,sc,kmu,km,ks,sm,ss=K
    vy,c,vmu,rm,rs,vm,vs=V
    r=_inverse_sqrt_bounds(128)[1]
    qn=mul(norm(q),r)[:,None]
    dn=mul(norm(mul(abs(q[:,None,:]),sc)),r)
    d=np.maximum(1.e-5,np.minimum(mul(qn,km),mul(dn,sm)))
    D=np.minimum(mul(qn,ks),mul(dn,ss))
    assert d.max()<250
    f=up(up(exp_bounds(d,d)[1]-1)/d)
    g=up(up(f-1)/d)
    m=usum(u);u2=norm(u);mx=u.max(-1)
    # Any represented constant removes at least as little energy as the mean.
    hc=distance_upper(u,(m/32)[:,:,None])
    L0=np.minimum(mul(d,m),mul(D,u2))
    L=mul(L0,f)
    # u* and u differ by at most E in l1 and l2. Projection is a contraction.
    lin=add(mul(D,add(hc,E)),mul(m,mul(qn,kmu)))
    rem=mul(np.minimum(mul(m,mul(d,d)),mul(mx,mul(D,D))),g)
    low=np.minimum(np.minimum(m,L0),lin)
    high=np.minimum(L,add(lin,rem))
    key=np.minimum(mul(vm,L),mul(mul(vs,f),np.minimum(mul(u2,d),mul(mx,D))))
    val=np.minimum(np.minimum(mul(m,rm),mul(u2,rs)),add(mul(hc,rs),mul(m,vmu)))
    A=add(add(key,val),add(mul(t,low),mul(high,distance_upper(c,a))))
    A=add(A,mul(E,add(add(U,norm(a)),t)))
    B=add(high,E)
    assert np.all(high>=low)
    return prefixes(A,32),prefixes(B,32)
def issue(z,n,au,bu,e,du,scale,U,a):
    assert np.all(z>0) and np.all(np.isfinite(n)) and np.all(np.isfinite(z))
    y=J.round_bf16(n/z[:,None])
    err=add(e,mul(2.**-28,du))
    ez=add(err,2.**-850)
    en=add(mul(err,U),2.**-850)
    yz=y*z[:,None]
    cut=norm(np.maximum(up(n-down(yz)),up(up(yz)-n)))
    t=down(down(.05)*scale)
    dis=distance_upper(y,a)
    g=add(add(add(cut,en),mul(ez,add(norm(y),t))),add(au,mul(bu,dis)))
    pr=up(g/down(scale*z))
    passed = bool((g <= down(t*z)).all())
    if passed:
        # The signed mass proof gives error/scale <= t/scale directly.
        # Refine the separate, outward pressure quotient with that cap.
        pr = np.minimum(pr, down(.05))
    return y, dis, pr, passed
def prepare(q,k,v,tk,tv,header,info,recent):
    K,V,lo,U,a,size=header
    scale=max(lo,norm_bounds(tv)[0].max())
    U=max(U,norm(tv).max());t=down(down(.05)*scale)
    assert max(abs(tk).max(),abs(tv).max(),abs(q).max())<=2.**16
    assert len(k)*32+len(tk)<=65536 and scale>0
    p=J.scores(q,tk)[1].max(-1)
    tail,nt,et=measure(q,tk,tv,p)
    u,N,E=measure(q,K[0],V[0],p)
    A,B=coeff(q,K,V,u,E,t,a,U)
    M=u.sum(-1)
    z,n,e,wide=tail.sum(-1),nt,et,0
    for l in range(0,len(k),32):
        ix=slice(l,l+32)
        z,n,e,wi=compact_checkpoint(z+M[:,ix].sum(-1),n+N[:,ix].sum(1),e,U)
        wide+=wi
    # Compare fixed forecasters with free virtual mass/mean corrections, even
    # for the expensive forecast that uses a second set of per-page moments.
    sig2=((q/np.sqrt(128))**2)@(K[1]**2).T/12
    mass=M/z[:,None]
    sigm=(np.minimum(sig2,1)*mass**2)
    hspread=norm(u-M[:,:,None]/32)/z[:,None]
    rdev=hspread*V[3][None,:]/scale
    crisk=np.sqrt((rdev**2).sum(-1))
    coher=rdev.sum(-1)
    zdev=np.sqrt(sigm.sum(-1))
    rel=np.expm1(np.minimum(sig2,1)/2)
    us,Ns,_=measure(q,J.round_bf16(K[0]),V[0],p)
    snap=(us.sum(-1)-M,Ns-N)
    drift=(rel*M,rel[:,:,None]*N)
    P=len(k);index=np.arange(P)
    base=(z,n,usum(A),usum(B),e,add(mul(2,usum(usum(u))),usum(tail)))
    w,Ne,Ee=measure(q,k,v,p)
    me=w.sum(-1);we=usum(w)
    target=(Ne.sum(1)+nt)/(me.sum(-1)+tail.sum(-1))[:,None]
    def opened(st,ix,seen):
        z,n,au,bu,e,du=st
        assert len(ix)>0 and len(np.unique(ix))==len(ix) and not seen[ix].any()
        z=z+(me[:,ix]-M[:,ix]).sum(1)
        n=n+(Ne[:,ix]-N[:,ix]).sum(1)
        e=add(e,usum(Ee[:,ix]));du=add(du,usum(we[:,ix]))
        z,n,e,wide=compact_checkpoint(z,n,e,U)
        au=up(au-positive_sum_bounds(A[:,ix])[0]);bu=up(bu-positive_sum_bounds(B[:,ix])[0])
        live=seen.copy();live[ix]=True
        rerank=0
        if (au/(scale*z)>1.e3).any() or (bu/z>1.e3).any():
            au=usum(A[:,~live]);bu=usum(B[:,~live]);rerank=1
        return (z,n,au,bu,e,du),wide,rerank
    # Per-page tape uses two 4-byte coefficients per head, rounded
    # upward in the binary64 bit representation. IDs fit in uint16.
    common=size+640+2048+512*len(tk)+48*P+8192*((P+31)//32+wide)
    def check(st):return issue(*st,scale,U,a)
    return base,check,opened,target,common,A,B,scale,a,snap,drift,sigm,rdev,crisk,coher,zdev,wide
def replay(data,recent,mode,margin=0.,beta=0.,reserve=0,extra=2,trace=False,complete=None,dense_bytes=0,
           prefix_check="wave"):
    base,check,opened,target,common,A,B,scale,a,snap,drift,sigm,rdev,crisk,coher,zdev,wide0=data
    P=A.shape[-1]
    live=np.ones(P,dtype=bool);allids=np.arange(P)
    st=base;y,dis,pr,pass_=check(st)
    d0=dis;pr0=pr
    m0=base[0]
    b0=norm(y-base[1]/m0[:,None])/scale
    G0=(A+B*d0[:,None])/(scale*m0[:,None])
    steps=reads=paid=falls=extra_ranks=0
    wide=wide0
    history=[]
    h=dict(cand_read=0,cand_write=0,rebuilds=0,reranks=0,dense_completion=0,max_wave=0,extra_32_folds=0,prepared=True)
    def fallback():
        nonlocal y,pr,pass_,paid,falls
        if complete is None:raise ArithmeticError("full dense enclosure needed")
        y,pr=complete()
        pass_=True
        h['dense_completion']=dense_bytes
        paid+=dense_bytes;falls=1
    def buy(ix):
        nonlocal st,y,dis,pr,pass_,paid,reads,steps,wide
        assert len(ix)>0
        check_prefix = prefix_check == "all" or (prefix_check == "fixed" and kind in ("F","V","O"))
        if check_prefix:
            for stop in range(1,len(ix)):
                trial,_,_=opened(st,ix[:stop],~live)
                valid = (trial[0]>0).all() and all(np.isfinite(value).all() for value in trial)
                if valid and check(trial)[3]:
                    ix=ix[:stop]
                    break
        st,wi,rank=opened(st,ix,~live)
        paid+=8192*(wi+1)+48*P*rank
        live[ix]=False;reads+=len(ix);wide+=wi;steps+=1
        h["max_wave"]=max(h["max_wave"],len(ix))
        h["extra_32_folds"]+=(len(ix)-1)//32
        h["rebuilds"]+=rank
        if np.any(st[0]<=0) or not all(np.isfinite(v).all() for v in st):
            fallback()
            return
        y,dis,pr,pass_=check(st)
        if not np.isfinite(pr).all() or (not pass_ and not live.any()):fallback()
        if trace:history.append([ix.tolist(),pr.tolist(),(st[0]/m0).tolist()])
    def virtual(rem,typ):
        mm=m0.copy();nn=base[1].copy()
        if typ in ['S','X']:
            mm+=snap[0][:,~rem].sum(1);nn+=snap[1][:,~rem].sum(1)
        if typ in ['D','X']:
            mm+=drift[0][:,~rem].sum(1);nn+=drift[1][:,~rem].sum(1)
        yy=nn/mm[:,None]
        dis=d0 if typ=='U' else norm(yy-a)
        risk=np.sqrt(sigm[:,~rem].sum(1))
        ratio=(mm/m0)*np.exp(-beta*risk)
        if typ in "JNRT":
            # Distant outputs differ from the anchor in partly coherent
            # directions, especially once mean-only values are expanded.
            sdev={"J":.3, "N":.7, "R":1., "T":1.8}[typ]
            # crisk and coher are only six scalars each, folded initially.
            # Charge corrections on every page, even before expansion.
            predicted=np.sqrt((dis/scale)**2+(sdev*.9*crisk)**2)+sdev*coher*.07
            dis=predicted*scale
            risk=zdev
            ratio=np.exp(-beta*risk)
        return dis,ratio,risk
    typ=mode[1]
    def gain(dis,cand):
        return (A[:,cand]+B[:,cand]*dis[:,None])/(scale*m0[:,None])
    def cover(g,need,ix):
        # order() is a floating proposal; true certificate always required.
        if not (need>0).any():return np.array([],int)
        if not len(ix) or (np.sum(g,axis=1)<need).any():return None
        return ix[order(g,need)]
    candidate=np.array([],int)
    pilot=np.array([],int)
    kind=mode[0];adaptive=kind in ('A','G','P','Q')
    ranks=0
    if not pass_:
        paid+=48*P
        # Mandatory is a forecast only, based on the initial proxy.
        giant=allids[G0.max(0)>.05]
        rem=live.copy();rem[giant]=False
        d,ratio,risk=virtual(rem,typ)
        c=allids[rem];g=gain(d,c)
        pred=g.sum(1)-(.05-margin-b0)*ratio
        rest=cover(g,pred,c)
        if rest is None:rest=c
        plan=np.r_[giant,rest]
        if len(plan)==0:plan=np.array([np.argmax(G0.sum(0))])
        # Same initial layout, scores, nominal LP and checkpoint on both arms.
        limit=max(1,len(giant),len(plan)-reserve) if reserve>0 else len(plan)
        if kind=='G' and len(plan)<20:limit=len(plan)
        if kind in ('P','Q','V'):
            rem2=allids[~np.isin(allids,plan)]
            gleft=gain(d,rem2).sum(1)
            # d estimates a distance, not the true BF16 output.
            residual=(gleft/ratio)+b0
            expect=zdev*.05+crisk*B[:,rem2].sum(1)/m0
            near=(residual+2*expect>.047)
            width=max(.0006, .12/len(plan))
            if len(plan)<50 or not (near & (expect>width)).any():
                limit=len(plan)
            if kind=='Q':
                # Estimate the number of pages needed beyond the whole plan.
                # Candidate prediction does not use any revealed outcomes.
                extra=6 if len(plan)>=50 else 2
        pilot=plan[:limit]
        un=plan[limit:]
        rem=live.copy();rem[plan]=False
        gains=G0.copy();gains[:,~rem]=-np.inf
        if kind in ('P','Q','V'):gains=gains[near]
        extras=np.argsort(-gains,axis=1)[:,:extra]
        candidate=np.unique(np.r_[un,extras.ravel()])
        if adaptive:
            paid+=64*len(candidate)
            h['cand_write']+=len(candidate)
        buy(pilot)
    else:plan=[]
    budget_step=1.
    while not pass_:
        if kind=='O':
            buy(allids[live]);falls=1
            assert pass_;break
        ranks+=1
        if adaptive:
            c=candidate[live[candidate]]
            paid+=64*len(c)
            h['cand_read']+=len(c)
            pred=(pr-.05)*st[0]/m0
            if mode[-1]=='m':pred+=margin*st[0]/m0
            ext=cover(gain(dis,c),pred,c)
            if ext is None:
                extra_ranks+=1;paid+=48*P;h['reranks']+=1
                c=allids[live]
                ext=cover(gain(dis,c),pred,c)
                if ext is None:ext=c
        else:
            # Genuine initial-only order with arbitrarily many virtual LPs,
            # their coefficient/forecast traffic waived in full.
            c=allids[live];d,ratio,risk=virtual(live,typ)
            g=gain(d,c)
            pred=g.sum(1)-(.05-margin-b0)*ratio
            if pred.max()<=0:
                rel=np.minimum(.1,risk+.002)
                x=pred/rel
                pred=(x-x.max()+.006*budget_step)*rel
                budget_step*=1.5
            ext=cover(g,np.minimum(pred,g.sum(1)),c)
            if ext is None:ext=c
        if not len(ext):
            c=allids[live];assert len(c)>0
            ext=np.array([c[np.argmax(G0[:,c].sum(0))]])
        buy(ext)
        if steps>=300 and not pass_:fallback()
    bound=float(pr.max())
    err=bound if h['dense_completion'] else float((norm(y-target)/scale).max())
    assert err<=bound and bound<=.05
    r=[common+paid+16384*reads,reads,steps,extra_ranks,wide,err,bound,hashlib.sha256(live.tobytes()).hexdigest(),falls,h]
    if trace:r.append(history)
    return r,y
def spec():
    a=[(f'{m}'+t,50,b,j) for m in ['P','Q'] for t in ['U','J','N'] for j in [2,4,12] for b in ([0.5] if t!='U' else [0])]
    f=[('F'+t,i,b,0) for i in [0,70] for b in [0,.6,1.5] for t in ['J','N','R','T']]
    f+=[('F'+t,i,b,0) for i in [0,70,150,350] for b in [0,1.,2.] for t in ['U','X']]
    f+=[('F'+t,50,0,j) for t in ['U'] for j in [2,4]]
    f+=[('V'+t,50,b,j) for t in ['U','J','N'] for j in [2,4,12] for b in ([0] if t=='U' else [.5])]
    f+=[('F'+t,i,b,0) for i in [0,50,150] for b in [0,1.,2.] for t in ['S','D']]
    return a+f+[('OU',500,0,0),('OR',500,.6,0)]
def inputs(x):
    path=Path(x.captures)
    manifest=(path/'manifest.json').read_bytes()
    assert hashlib.sha256(manifest).hexdigest()==x.manifest_sha256
    panel=json.loads(manifest)
    pick=set(map(int,x.indices.split(','))) if x.indices else None
    primary=panel.get('primary_offsets', [0,1,2,3])
    if x.all_offsets:primary=range(len(panel['prompts'][0]['query_positions']))
    i=0
    # A duplicate run may import already-priced dense backing ledgers
    # after checking both the index and the full file digest.
    cached={}
    if x.prices:
        for line in (gzip.open(x.prices,'rt') if x.prices.endswith('gz') else open(x.prices)):
            rec=json.loads(line);cached[tuple(rec['id'])]=rec
    for meta in panel['prompts']:
        n=meta['prefill_length']
        for layer in panel['layers']:
            if pick is not None and not pick.intersection(range(i,i+len(primary)*2)):
                i+=len(primary)*2;continue
            f=f'layer_{layer:02d}.npz';sha=meta['layer_file_sha256'][f]
            with J.verified_layer(path/meta['id']/f,meta['layer_file_sha256']) as src:
                qw,kw,vw,pos=[src[t] for t in ('q','k','v','query_positions')]
            assert pos.tolist()==meta['query_positions']
            assert kw.shape==vw.shape==(meta['rows'],2,128) and qw.shape==(len(pos),12,128)
            for key,w in zip(('q','k','v'),(qw,kw,vw)):
                assert w.dtype==np.uint16
                assert hashlib.sha256(w.astype('<u2').tobytes()).hexdigest()==meta['operand_sha256_le_u16'][str(layer)][key]
            for group in range(2):
                if pick is not None and not pick.intersection(range(i,i+len(primary))):
                    i+=len(primary);continue
                k,v=[J.expand_bf16(w[:,group]) for w in (kw,vw)]
                prices=None
                for ix in primary:
                    if pick is None or i in pick:
                        p=int(pos[ix]);assert p>=n
                        id=[meta['id'],layer,group,p]
                        q=J.expand_bf16(qw[ix,group*6:group*6+6])
                        row=dict(i=i,id=id,n=n,sha=sha,offset=int(ix))
                        if tuple(id) in cached:
                            rec=cached[tuple(id)]
                            assert rec['sha']==sha and rec['n']==n
                            row.update({s:rec[s] for s in ('packed_fixed','packed_first')})
                        else:
                            if prices is None:
                                prices=[sum(J.packed(w[:n,group],flag) for w in (kw,vw)) for flag in (False,True)]
                            row.update(packed_fixed=prices[0]+512*(p+1-n),packed_first=prices[1]+512*(p+1-n))
                        yield row,q,k[:p+1],v[:p+1]
                    i+=1

def main():
    import argparse
    arg=argparse.ArgumentParser()
    arg.add_argument('captures')
    arg.add_argument('--manifest-sha256',required=True)
    arg.add_argument('--indices',default='')
    arg.add_argument('--all-offsets',action='store_true')
    arg.add_argument('--format',default='83/73')
    arg.add_argument('--recent',default='0/64')
    arg.add_argument('--direct',default='0/0')
    arg.add_argument('--hot-bits',type=int,default=6)
    arg.add_argument('--audit',action='store_true');arg.add_argument('--trace',action='store_true')
    arg.add_argument('--prices',default='')
    arg.add_argument('--modes',default='')
    arg.add_argument('--prefix-check', choices=('wave','fixed','all'), default='wave')
    x=arg.parse_args()
    prev=None
    for info,q,k,v in inputs(x):
        layer=int(info['id'][1]==27)
        def field(name):
            options = getattr(x, name).split(";")
            if len(options) == 2:
                selection = options[int(info["id"][2])]
            elif len(options) == 1:
                selection = options[0]
            else:
                raise ValueError("use one layer profile or one per KV group")
            return (selection.split("/") * 2)[layer]
        kb,vb=map(int,field('format'))
        direct=int(field('direct'))
        hot=max(0,int(field('recent'))-direct)
        P=info['n']//32-direct
        assert 0<=hot<P and direct>=0
        end=P*32
        ke,ve=[z[:end].reshape(P,32,128) for z in (k,v)]
        tk,tv=k[end:],v[end:]
        ref=None
        def complete():
            nonlocal ref
            from kv_cert_reference import dense_reference_bounds
            if ref is None:ref=dense_reference_bounds(q,k,v)
            return checked_dense(ref)
        if x.audit:
            from kv_cert_reference import dense_reference_bounds,reference_error_bounds
            ref=dense_reference_bounds(q,k,v)
        active=list(spec())
        if x.modes:
            active=[]
            for t in x.modes.split(','):
                mode,i0,b,j=t.split('_')
                active.append((mode,int(i0),float(b) if '.' in b else int(b),int(j)))
        ident=info['id'][:3]
        size=(P-hot)*(512*(kb+vb)+(1664 if vb else 1408))+hot*(512*x.hot_bits+1408)
        # Short suffix is exact. The direct phase may skip existing coarse
        # sidecars. Such records are still counted in construction traffic.
        planned_hot=min(direct,int(field('recent')))
        sealbytes=size+planned_hot*(512*x.hot_bits+1408)+(direct-planned_hot)*(512*(kb+vb)+1664)+640
        common=dict(side=size,header=640,append=512,output=1536,suffix=512*len(tk),tape_write=48*P,
                    initial_folds=(P+31)//32,direct_pages=direct,coarse_pages=hot,regular_pages=P-hot,
                    prefill_write=sealbytes,prefill_read=16384*(P+direct))
        data=None
        try:
            if prev!=ident:
                hdr=seal(ke,ve,kb,vb,hot,x.hot_bits)
                assert size==hdr[-1]
                prev=ident
            data=prepare(q,ke,ve,tk,tv,hdr,info,hot)
        except (ArithmeticError,AssertionError,ValueError) as exc:
            common['rejected']=repr(exc)
        pol={}
        for mode,i0,b,j in active:
            key=f'{mode}_{i0}_{b}_{j}'
            if data is None:
                y,pr=complete()
                bill=size+640+2048+512*len(tk)+96*P+16384*((P+31)//32)+len(k)*512
                r=[bill,0,0,0,(P+31)//32,float(pr.max()),float(pr.max()),'',1,{'dense_completion':len(k)*512,'prepared':False}]
            else:
                r,y=replay(data,hot,mode,margin=i0*1.e-6,beta=b,reserve=j,trace=x.trace,complete=complete,dense_bytes=len(k)*512,prefix_check=x.prefix_check)
                h=r[9]
                independent=size+640+2048+512*len(tk)+48*P*(1+int(r[1]>0)+h['reranks']+h['rebuilds'])+16384*r[1]
                independent+=8192*(common['initial_folds']+r[2]+r[4])+64*(h['cand_read']+h['cand_write'])+h['dense_completion']
                assert r[0]==independent
            if x.audit:
                e=reference_error_bounds(y,ref)[1]
                assert e.max()<=r[6]
                r[9]['independent_max']=float(e.max())
            pol[key]=r
        info.update(dict(format=field('format'),recent=hot,direct=direct,hot_bits=x.hot_bits,
                        dense=min(info['packed_first'],info['packed_fixed'])+2048,common=common,pol=pol))
        print(json.dumps(info,separators=(',',':'),allow_nan=False),flush=True)
if __name__=='__main__':main()
