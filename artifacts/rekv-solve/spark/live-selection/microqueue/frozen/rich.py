import argparse,json,hashlib
from covrich import *
from common import inputs
from kv_cert_reference import dense_reference_bounds, reference_error_bounds

def plan(x,vc,spec,ref=None,trace=False):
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
    pressure=pr;st=base;wi_initial=0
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
            cw=128 if adaptive else 0
        elif adaptive:
            rem=np.setdiff1d(allids,initial)
            near=pred(rem)/ratio(allids)>-.006
            more=rem[np.argsort(-g[near][:,rem],axis=1)[:,:extras]].ravel()
            candidate=np.unique(np.r_[candidate,more])
            # Predictor-only packed shortlist: IEEE upper 24 bits per coefficient plus uint16 ID.
            ca=R.prefixes(A[:,candidate],24);cb=R.prefixes(B[:,candidate],24)
            cw=align(38*len(candidate))
    boost=1.
    while not done:
        assert len(wave) and live[wave].all() and len(np.unique(wave))==len(wave)
        for count,st in enumerate(opened(st,wave),1):
            z,n,au,bu=st[:4]
            if (au>.05*V*z).any():continue
            y=R.J.round_bf16(n/z[:,None])
            ap=np.linalg.norm(y-a,axis=1)
            if (au+bu*ap>.05000000001*V*z).any():continue
            Y,dist,pressure,done=check(st)
            if done:break
        selected=wave[:count]
        live[selected]=False;read+=count
        assert np.all(st[0]>0)
        stages+=1
        if not done:
            if adaptive and not micro:
                z,n,e,wi=compact_checkpoint(st[0],st[1],st[4],U)
                st=(z,n,st[2],st[3],e,st[5]);wi_initial+=wi
            Y,dist,pressure,done=check(st)
        if trace:
            hist.append(dict(ids=selected.tolist(),zratio=(st[0]/z0).tolist(),d=(dist/V).tolist(),pr=pressure.tolist()))
        if done:break
        if not live.any():raise ArithmeticError('dense completion required')
        if micro:
            alive=live[candidate]
            ids=candidate[alive]
            if adaptive:cr=128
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
                rescan+=1;ids=allids[live]
                gain=gg(ids,dist)
                wave=cover(ids,gain,np.minimum((pressure-.05)*st[0]/z0,gain.sum(1)))
                if wave is None:wave=ids
            else:
                ids=allids[live]
                wave=ids[np.argsort(-g[:,ids].sum(0))]
        elif adaptive:
            alive=live[candidate]
            ids=candidate[alive]
            cr+=align(38*len(candidate))
            need=(pressure-.05)*st[0]/z0
            gain=(ca[:,alive]+cb[:,alive]*dist[:,None])/D0[:,None]
            wave=cover(ids,gain,need)
            if wave is None or not len(wave):
                rescan+=1
                ids=allids[live]
                wave=cover(ids,gg(ids,dist),need)
                if wave is None:wave=ids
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
    billed=(int(stages>0)+2*rescan) if micro else (stages if adaptive else int(stages>0))
    charged=common+16384*read+8192*(billed+wi_initial)+cw+cr+rescan*align(144*P)
    bound,err=float(pressure.max()),error(Y)
    assert err<=bound<=.05
    out=[charged,read,billed,cw,cr,rescan,bound,err,hashlib.sha256(live.tobytes()).hexdigest()[:12],stages]
    if ref:out.append(float(reference_error_bounds(Y,ref)[1].max()));assert out[-1]<=bound
    if trace:out.append(hist)
    return out

def specs(small):
    for f,b in ([(0,0),(1,1.5),(.7,.6)] if small else [(0,0),(.3,0),(.7,0),(.7,.6),(1,1.5)]):
        for reserve in ([1,3] if small else [1,2,3,5,8]):
            for n in ([-2] if small else [-1,-2]):
                for pilot in (reserve,-reserve):
                    yield 'zero',f,b,70,pilot,n,0
    methods=['zero','regress','gauss'] if small else ['zero','regress','gauss','drift','snap']
    for name in methods:
        for f,b in ([(0,0),(.7,.6),(1,1.5)] if small else [(0,0),(.3,.6),(.7,0),(.7,.6),(1,1.5),(1.8,.6)]):
            for m in ([70] if small else [0,70,350]):
                yield name,f,b,m,0,0,0
    for join in [-2,-12,-32,-.5,-.75,1,2]:
        yield 'zero',0,0,50,0,0,join

def order(P,H,stride,direct,direct_coarse):
    # Freeze lanes at prefill; never move the assignment on changing aperture.
    coarse=np.arange(P-1,-1,-stride) if stride else (np.arange(P-H,P) if H else np.empty(0,dtype=int))
    hot=np.isin(np.arange(P),coarse)
    bypass=(np.arange(P)>=P-direct)|(hot&direct_coarse)
    return np.flatnonzero(~hot&~bypass),np.flatnonzero(hot&~bypass),np.flatnonzero(bypass),len(coarse)
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--layer',default=27,type=int)
    parser.add_argument('--indices',default='')
    parser.add_argument('--stride',type=int,default=4)
    parser.add_argument('--last',type=int,default=0)
    parser.add_argument('--direct',type=int,default=8)
    parser.add_argument('--direct-coarse',action='store_true')
    parser.add_argument('--reg',default='72')
    parser.add_argument('--coarse',type=int,default=6)
    parser.add_argument('--axis',default='max')
    parser.add_argument('--plain',action='store_true')
    parser.add_argument('--small',action='store_true')
    parser.add_argument('--trace',action='store_true')
    parser.add_argument('--audit',action='store_true')
    parser.add_argument('--rich-only',action='store_true')
    parser.add_argument('--methods',default='')
    args=parser.parse_args()
    indices=list(map(int,args.indices.split(','))) if args.indices else [i for i in range(128) if (i%16>=8)==(args.layer==27)]
    prev=None
    kb,vb=map(int,args.reg)
    for row,q,k,v in inputs(indices):
        ident=row['id'][:3]
        P=row['n']//32
        reg,coarse,direct,H=order(P,args.last,args.stride,args.direct,args.direct_coarse)
        ids=np.r_[reg,coarse]
        def slice(x):
            pages=x[:P*32].reshape(P,32,128)
            return pages[ids],np.r_[pages[direct].reshape(-1,128),x[P*32:]]
        ek,tk=slice(k);ev,tv=slice(v)
        if ident!=prev:
            ix=order(P,args.last,args.stride,0,False)[0]
            full=k[:P*32].reshape(P,32,128)[ix]
            dev=(full-full.mean(axis=1,keepdims=True)).reshape(-1,128)
            Hk=dev.T@dev
            if args.axis=='max':axis=int(np.diag(Hk).argmax())
            elif args.axis=='var':axis=int(np.diag(np.linalg.inv(Hk+np.eye(128)*1e-6)).argmin())
            else:axis=int(args.axis)
            hdr=seal(ek,ev,kb,vb,len(coarse),args.coarse,not args.plain,axis)
            prev=ident
        data=setup(q,ek,ev,tk,tv,hdr);vc=data[4]()
        ref=dense_reference_bounds(q,k,v) if args.audit else None
        pol={}
        modes=set(specs(args.small))|set(specs(True))
        if args.rich_only:modes=set()
        if args.rich_only or not args.small:
            for label in vc[-1]:
                for f,b in [(0,0),(.7,.6),(1.,1.5)]:
                    for m in [0,70,350,700]:
                        modes.add((label,f,b,m,0,0,0))
                    for p in [-1,-3]:
                        modes.add((label,f,b,70,p,-2,0))
        for spec in modes:
            name=('A' if spec[4]>0 else 'F')+'_'+'_'.join(map(str,spec))
            if args.plain and spec[0] in ('regress','gauss'):continue
            if args.methods and name not in args.methods.split(','):continue
            pol[name]=plan(data,vc,spec,ref,args.trace)
        sealcost=(P-H)*((1664 if vb else 1408)+512*(kb+vb))+H*(1408+512*args.coarse)+640
        cfg=[args.reg,args.stride,args.last,args.coarse,args.plain,args.direct,args.direct_coarse]
        row.update(dense=min(row['packed_first'],row['packed_fixed'])+2048,P=P,axis=axis,direct=len(direct),H=H,
                   prefill=sealcost+P*16384,cfg=cfg,lambda_k=hdr[-1],lambda_v=hdr[-2],common=data[-1],pol=pol)
        print(json.dumps(row,separators=(',',':'),sort_keys=True),flush=True)
if __name__=='__main__':main()
