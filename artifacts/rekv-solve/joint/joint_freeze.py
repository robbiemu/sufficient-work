"""Restricted-panel joint K/V page certificate and ordering replay.
The dense arrays of exact per-page contributions in the CPU harness are
offline evidence. A policy sees them only at open(). Every open is billed for
both exact operands. Run from checkout root via python3 -B joint.py CAPTURES.
"""
import argparse,hashlib,json
from pathlib import Path
from types import SimpleNamespace
import sys
import numpy as np
sys.path.insert(0,str(Path.cwd()/'scripts'))
from kv_cert_intervals import (up,down,scores,norm_bounds,sqrt_upper,
  exp_bounds,positive_sum_bounds,_inverse_sqrt_bounds)
from kv_region_tree import round_bf16
from replay_kv_refinekv_rescore import panel,verified_layer,expand_bf16

def serve(path,holdout):
    if holdout:
        b=(Path(path)/"manifest.json").read_bytes()
        assert hashlib.sha256(b).hexdigest()=="e173a00b32ecb06ee1ed2ec8e3e0b67b62d651ec90a8e4edfe2918fdf5d2ffff"
        for meta in json.loads(b)["prompts"]:
            yield Path(path)/meta["id"],dict(meta,length=meta["rows"]),0,range(4)
        return
    args=SimpleNamespace(artifacts=Path('artifacts'),panel='fresh',fresh=Path(path),limit_streams=None)
    for _,_,_,folder,meta,layer,_,query_ids,_,_ in panel(args):
        yield folder,meta,layer,query_ids

def packed(x,first):
    from replay_kv_progressive_key_mass import Cache,Reader,REGIONS
    cache=Cache(adaptive=True,first_dictionary=first)
    cache.append(x)
    r=Reader(cache)
    for j in range(len(x)//128):
        word=r.reveal(j,*r.peek(j),REGIONS)
        assert np.array_equal(word,x[j*128:(j+1)*128])
    assert r.fixed+r.prefix+r.suffix+r.raw==r.exact_bytes
    return r.exact_bytes

def jobs(path,holdout,which):
    ind=0
    for folder,meta,layer,query_ids in serve(path,holdout):
        n=meta['prefill_length']
        f=f"layer_{layer:02d}.npz"
        with verified_layer(folder/f,meta['layer_file_sha256']) as a:
            q,kw,vw,pos=(a[key] for key in ("q","k","v","query_positions"))
        assert pos.tolist()==meta["query_positions"] and kw.shape==vw.shape==(meta['length'],2,128)
        assert q.shape==(len(pos),12,128) and all(x.dtype==np.uint16 for x in (q,kw,vw))
        if holdout:
            for name,w in [('q',q),('k',kw),('v',vw)]:
                assert hashlib.sha256(w.astype('<u2').tobytes()).hexdigest()==meta['operand_sha256_le_u16'][name]
        for g in range(2):
            if which>=0 and which//4!=ind//4:
                ind+=4
                continue
            k,v=expand_bf16(kw[:,g]),expand_bf16(vw[:,g])
            co=[sum(packed(x[:n,g],h) for x in (kw,vw)) for h in (False,True)]
            for j in query_ids:
                p=int(pos[j])
                query=expand_bf16(q[j,6*g:6*g+6])
                row={'id':[meta['id'],layer,g,p],'sha':meta['layer_file_sha256'][f],
                     'dense':512*(p+1),'n':n,'i':ind,
                     'packed_fixed':co[0]+512*(p+1-n),
                     'packed_first':co[1]+512*(p+1-n)}
                ind+=1
                yield row,query,k[:p+1],v[:p+1],n

def norm(x):return norm_bounds(x)[1]
def usum(x):return positive_sum_bounds(x)[1]
def maxabs(x):return np.max(abs(x),axis=(-1,-2))

def codec(x,b,check):
    # All extrema are represented BF16. Store b-bit codes in row bit planes.
    lo=x.min(1,keepdims=True)
    hi=x.max(1,keepdims=True)
    step=(hi-lo)/(2**b-1.)
    code=np.rint((x-lo)/np.where(step==0,1.,step)).astype(np.uint8)
    assert np.all(code<2**b)
    if check:
        tape=np.stack([np.packbits(code>>i&1,axis=2) for i in range(b)])
        assert tape.nbytes==512*b*len(x)
        decoded=sum(np.unpackbits(tape[i],axis=2)<<i for i in range(b))
        assert np.array_equal(code,decoded)
        code=decoded
    return (code*step+lo).astype(np.float32).astype(float)

def sealed_norm(x,error):
    # True entries differ from their evaluated differences by at most error.
    # The fourth power of the operator norm is bounded by ||Gram^2||_F.
    # Products of lengths <=128 have element error <=2^-44 * d * maxabs^2
    # + 2^-900. The Frobenius error of a 32x32 Gram is at most 32x that.
    def slack(x,d):
        return up(32*up(up(d*up(up(maxabs(x)**2)*2.**-44))+2.**-900))
    g=x@x.transpose(0,2,1)
    # g could be asymmetric under different summation orders.
    gg=g@g.transpose(0,2,1)
    go=sqrt_upper(up(norm(gg.reshape(len(x),-1))+slack(g,32)))
    op=up(sqrt_upper(up(go+slack(x,128)))+up(64*error))
    row=up(norm(x).max(1)+up(12*error))
    return row,op

def prefixes(x,bits):
    # Nonnegative binary64 endpoints rounded upward after dropping low bits.
    assert np.isfinite(x).all() and np.all(x>=0)
    mask=np.uint64((1<<(64-bits))-1)
    return ((x.view(np.uint64)+mask)&~mask).view(float)

def seal(k,v,n,kb,vb):
    end=n//32*32
    k,v=[x[:end].reshape(-1,32,128) for x in (k,v)]
    kt,vt=codec(k,kb,True),codec(v,vb,True)
    rk,rv=k-kt,v-vt
    # All exact inputs (or codec returns) <=2^16; single subtract
    # magnitude <=2^17, absolute error <=2^-35.
    assert all(np.max(abs(x))<=2.**16 for x in (k,v,kt,vt))
    err=2.**-35
    km,ko=sealed_norm(rk,err)
    rm,ro=sealed_norm(rv,err)
    vm,vo=sealed_norm(v,0.)
    # Round each residual channel maximum up onto a uniform 16-bit grid
    # using the page row norm upper bound for the grid scale.
    rx=up(abs(rk).max(1)+err)
    unit=up(km/65534)
    code=np.ceil(up(rx/unit[:,None]))
    assert np.max(code)<=65535 and np.min(code)>=0
    box=up(code.astype(np.uint16)*unit[:,None])
    assert np.all(box>=rx)
    # Six 64-bit bounds plus value scale lower and proxy value upper.
    lo=norm_bounds(v)[0].max(1)
    vo_proxy=norm(vt).max(1)
    return kt,vt,km,ko,rm,ro,vm,vo,box,lo,vo_proxy

def measure(q,k,v,b):
    sl,su=scores(q,k.reshape(-1,128))
    l,u=exp_bounds(down(sl-b[:,None]),up(su-b[:,None]))
    assert np.all(np.isfinite(u)) and u.max()<=2.**400
    if k.ndim==3:
        l,u=(x.reshape(6,len(k),32) for x in (l,u))
        N=(u.transpose(1,0,2)@v).transpose(1,0,2)
    else:N=u@v
    return u,N,usum(up(u-l))

def score(q,k,v,n,hdr,kb,vb,noop=False):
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
    m=u.sum(-1)
    mupper=usum(u)
    z0=m.sum(-1)+tail.sum(-1)
    n0=N.sum(1)+NT
    u2=norm(u)
    qn=up(norm(q)*_inverse_sqrt_bounds(128)[1])[:,None]
    d=np.minimum(up(qn*km),scores(abs(q),box)[1])
    d2=up(qn*ko)
    assert np.all(d>0) and np.all(d<=40)
    em1=up(exp_bounds(d,d)[1]-1)
    f=up(em1/d)
    B=up(mupper*em1)
    if not noop:B=np.minimum(B,up(up(u2*f)*d2))
    Av=up(mupper*rm)
    Ak=up(B*vm)
    if not noop:
        Av=np.minimum(Av,up(u2*ro))
        Ak=np.minimum(Ak,up(up(u2*em1)*vo))
    A=prefixes(up(up(Av+Ak)+up(E*vm)),32)
    B=prefixes(up(B+E),32)
    au=usum(A);bu=usum(B)
    # Statistics the online reader can retain. Dupper bounds the sum of
    # all nonnegative weights used in signed updates, counting every initial
    # proxy page twice plus every exact expansion.
    upper=up(up(2*usum(mupper))+usum(tail))
    base=(z0,n0,au,bu,ET,upper)
    # Offline true contributions. Access in each ordering limited to open().
    ke,ve=(x[:end].reshape(-1,32,128) for x in (k,v))
    w,Ne,Ee=measure(q,ke,ve,b)
    me=w.sum(-1); we=usum(w)
    target=(Ne.sum(1)+NT)/(me.sum(-1)+tail.sum(-1))[:,None]
    # Online correction rebuilds kt,vt from exact words, reproducing u,N.
    assert np.array_equal(codec(ke,kb,False),kt) and np.array_equal(codec(ve,vb,False),vt)
    def opened(ids,st):
        z,n,au,bu,ee,du=st
        z=z+(me[:,ids]-m[:,ids]).sum(1)
        n=n+(Ne[:,ids]-N[:,ids]).sum(1)
        au=up(au-positive_sum_bounds(A[:,ids])[0])
        bu=up(bu-positive_sum_bounds(B[:,ids])[0])
        ee=up(ee+usum(Ee[:,ids]))
        du=up(du+usum(we[:,ids]))
        return (z,n,au,bu,ee,du)
    return P,V,U,base,A,B,opened,target

def issue(st,V,U):
    z,n,au,bu,ee,du=st
    assert (z>0).all() and np.isfinite(n).all()
    y=round_bf16(n/z[:,None])
    # 2^-28 bounds the total relative reduction error coefficient on
    # a sum of <= 3*65536 weighted terms with <= 2^20 arithmetic depth.
    # Additive 2^-850 covers accumulated subnormal products and additions
    # even across 128 coordinates. Magnitudes cannot overflow under the
    # operand restrictions. Bound numerator rounding by norm triangle.
    g=up(2.**-28*du)
    radZ=up(up(ee+g)+2.**-850)
    radN=up(up(up(ee+g)*U)+2.**-850)
    yz=y*z[:,None]
    c=norm(np.maximum(up(n-down(yz)),up(up(yz)-n)))
    # Test the strict cap via t<=0.05*V. Conditional on the passing
    # guard, the reported pressure also bounds true normalized output error.
    t=down(down(.05)*V)
    yt=up(norm(y)+t)
    guard=up(up(up(c+radN)+au)+up(up(radZ+bu)*yt))
    pressure=up(guard/down(V*z))
    return y,yt,pressure,guard>down(t*z)

def order_score(ids,active,yt,z,A,B):
    # Compact coefficient loads restricted to active heads.
    h=np.flatnonzero(active)
    assert len(h)
    s=(A[np.ix_(h,ids)]+yt[h,None]*B[np.ix_(h,ids)])/z[h,None]
    return ids[np.lexsort((ids,-s.max(0)))]

def run(data,row,kb,vb,mode,gr,trace=False):
    P,V,U,base,A,B,opened,target=data
    st=base
    order=np.arange(P)
    l=reads=refresh=steps=fallback=0
    history=[]
    peek=[]
    _,yt0,pr0,h0=issue(base,V,U)
    if h0.any():
        order=order_score(order,h0,yt0,base[0],A,B)
        reads+=int(h0.sum()*P)*8
    mask=h0
    original=order.copy()
    restored=0
    def virtual(st):
        z,n,_,_,e,d=base
        return issue((z,n,st[2],st[3],e,d),V,U)
    if mode.startswith('once') and h0.any():
        vstate=base
        reserve=.002 if mode=='once2' else .0
        for j in range(gr):
            r=((j+1)*P+gr-1)//gr
            ids=order[l:r];l=r
            reads+=48*len(ids)
            z,N,au,bu,e,d=vstate
            vstate=(z,N,up(au-positive_sum_bounds(A[:,ids])[0]),
                         up(bu-positive_sum_bounds(B[:,ids])[0]),e,d)
            if virtual(vstate)[2].max()<=.05-reserve:break
        st=opened(order[:l],st);steps+=1
        if issue(st,V,U)[3].any():
            fallback=P-l
            st=opened(order[l:P],st);l=P;steps+=1
    elif h0.any():
        for j in range(gr):
            _,yt,pr,h=issue(st,V,U)
            if not np.any(h):break
            z=st[0]
            if trace and j<3:
                peek.append([l,pr.tolist(),virtual(st)[2].tolist()])
            if mode.startswith('mask'):
                z=base[0]
                yt=yt0
            if mode.startswith('v'):
                _,yt,pr,h=virtual(st)
                z=base[0]
                if mode.startswith('vs'):h=pr>.049
                if not np.any(h):
                    if mode.startswith(('vr','vsr')) and not restored:
                        live=np.zeros(P,dtype=bool)
                        live[order[l:]]=True
                        order[l:]=original[live[original]]
                        restored=1
                        mask=h0
                    h=h0
            if j and mode!='fixed' and refresh<int(mode[-1]) and np.any(h!=mask):
                C=order[l:]
                reads+=8*int(h.sum())*len(C)
                order[l:]=order_score(C,h,yt,z,A,B)
                refresh+=1;mask=h
                if trace:
                    history.append([l,np.flatnonzero(h).tolist(),pr.tolist(),
                                      (st[0]/base[0]).tolist()])
            r=((j+1)*P+gr-1)//gr
            st=opened(order[l:r],st)
            l=r;steps+=1
    y,yt,pr,h=issue(st,V,U)
    assert not h.any()
    observed=float(max(norm(y-target))/V)
    assert observed<=pr.max()
    # Sidecar 1024 B extrema, 256 B channel maxima, 64 B scalars,
    # aligned up to 1408 B, plus row bit planes. Exact fallback for short
    # prefill/recent rows. All policies write and load a charged 32-bit
    # coefficient tape. Ordered page indices and sort scratch stay resident.
    common=(512*(kb+vb)+1408)*P+row['dense']-16384*P
    bill=common+48*P+reads+(16384+48)*l
    # Stress transfer 8 KiB totals both ways once per 32 scanned pages and
    # every exact checkpoint, plus two 32-bit index-array passes per ranking.
    spill=bill+16384*((P+31)//32+steps)+8*P*(int(h0.any())+refresh+restored)
    digest=hashlib.sha256(np.sort(order[:l]).astype('<u2').tobytes()).hexdigest()
    result=dict(opens=l,refresh=refresh,restored=restored,steps=steps,completion=fallback,
        reads=reads,bytes=bill,spill=spill,error=observed,bound=float(pr.max()),ids=digest)
    if trace:
        result["history"]=history
        result["peek"]=peek
    return result,y

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('captures')
    ap.add_argument('--kb',default=8,type=int)
    ap.add_argument('--vb',default=4,type=int)
    ap.add_argument('--gr',default=32,type=int)
    ap.add_argument('--i',default=-1,type=int)
    ap.add_argument('--noop',action='store_true')
    ap.add_argument('--audit',action='store_true')
    ap.add_argument('--holdout',action='store_true')
    args=ap.parse_args()
    kb,vb,gr=args.kb,args.vb,args.gr
    assert (kb,vb,gr) in [(8,4,32),(7,4,128)]
    for row,q,k,v,n in jobs(args.captures,args.holdout,args.i):
        i=row['i']
        if args.i>=0 and i!=args.i:continue
        if args.i>=0 or i%4==0:hdr=seal(k,v,n,kb,vb)
        data=score(q,k,v,n,hdr,kb,vb,args.noop)
        row.update(i=i,format=[kb,vb,gr,not args.noop],pol={})
        modes=('once','once2','fixed','a1','a3','mask3','v3','vr3','vsr3','vr6')
        if args.noop:modes=('fixed','a3')
        if args.audit:
            from kv_cert_reference import dense_reference_bounds,reference_error_bounds
            ref=dense_reference_bounds(q,k,v)
        for m in modes:
            rec,y=run(data,row,kb,vb,m,gr,args.i>=0)
            if args.audit:
                e=reference_error_bounds(y,ref)[1]
                assert e.max()<=rec["bound"]
                rec["reference_upper"]=float(e.max())
            row['pol'][m]=rec
        print(json.dumps(row,separators=(',',':')),flush=True)
if __name__=='__main__':main()
