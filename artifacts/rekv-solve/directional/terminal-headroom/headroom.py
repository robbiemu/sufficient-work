"""Reused expanded development panel only. Run from repository root."""
import argparse
import ctypes as ct
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

sys.path.insert(0,str(Path.cwd()/"artifacts/rekv-solve/directional"))
import reader as R

DEVELOPMENT="edbc9575d53c7d9a2960ac9c90010b26ff8b220b22699379a4770e3f2111793a"
READER="1b9a6ced0bbc46dbe98c0ceb89f73f8eaa60a1908c7f42b62e0f960ce1823379"

def aligned(n):
    return 128*((n+127)//128)

def stage(n):
    return 2*aligned(4*n)

def paired(n, width):
    return 2*aligned(width*n)

def joined(d):
    # The F/V/O decisions depend only on the initial state and opened IDs.
    # Concatenate their successive proposals. Each prefix is evaluated as
    # one wave from base without any intermediate checkpoint rounding.
    base,check,op,target,common,A=d[:6]
    empty=np.zeros(A.shape[1],bool)
    cache={}
    def opened(st,ix,seen):
        ids=ix if st is base else np.r_[st[6],ix]
        key=ids.tobytes()
        if key not in cache:
            t,wide,rank=op(base,ids,empty)
            cache[key]=(t+(ids,),wide,rank,check(t))
        return cache[key][:3]
    def tested(st):
        return check(base) if st is base else cache[st[6].tobytes()][3]
    controls={}
    fr=None
    proxy=(base,tested,opened)+d[3:]
    for mode,m,b,j in R.spec():
        if mode[0] not in 'FVO':
            continue
        key=f'{mode}_{m}_{b}_{j}'
        rec,y=R.replay(proxy,None,mode,m*1e-6,b,j,trace=True,prefix_check='all')
        if rec[1]:
            order=np.array([idx for wave in rec[10] for idx in wave[0]],int)
            _,wide,rank,(_,_,pr,ok)=cache[order.tobytes()]
            assert ok and not wide and not rank
        else:
            order=np.array([],int)
        controls[key]=len(order)
        if key=='FR_0_0_0':
            fr=order
    rec,_=R.replay(d,None,'QU',50*1e-6,0,2,trace=True,prefix_check='all')
    return controls,fr,rec[0]+sum(stage(len(w[0])) for w in rec[10])+1536

def projection(d,ids,typ,b):
    base,check,_,_,_,A,B,V,a,snap,drift,sigm,_,crisk,coher,zdev,_=d
    mm,nn=base[0].copy(),base[1].copy()
    if typ in "SX":
        mm+=snap[0][:,ids].sum(1)
        nn+=snap[1][:,ids].sum(1)
    if typ in "DX":
        mm+=drift[0][:,ids].sum(1)
        nn+=drift[1][:,ids].sum(1)
    dis=check(base)[1] if typ=='U' else R.norm(nn/mm[:,None]-a)
    ratio=(mm/base[0])*np.exp(-b*np.sqrt(sigm[:,ids].sum(1)))
    if typ in "JNRT":
        sd={"J":.3,"N":.7,"R":1.,"T":1.8}[typ]
        dis=(np.sqrt((dis/V)**2+(sd*.9*crisk)**2)+sd*coher*.07)*V
        ratio=np.exp(-b*zdev)
    gain=(A+B*dis[:,None])/(V*(base[0]*ratio)[:,None])
    return gain,dis

def cover(g,need):
    H=need>0
    if H.sum()<=1:
        return R.order(g,need)
    if (g.sum(1)<need).any():
        return np.arange(g.shape[1])
    m=g.shape[1]
    f=1e4
    r=milp(c=np.ones(m),bounds=Bounds(np.zeros(m),np.ones(m)),
           integrality=np.ones(m),constraints=LinearConstraint(f*g[H],f*need[H],np.inf),
           options={'node_limit':100})
    if r.x is None:
        return R.order(g,need)
    ix=np.flatnonzero(r.x>.5)
    # Maximize minimum projected slack at this cost.
    H=need>-.0005
    a=np.vstack((np.column_stack((f*g[H],-np.ones(H.sum()))),np.r_[np.ones(m),0]))
    r=milp(c=np.r_[np.zeros(m),-1],integrality=np.r_[np.ones(m),0],
           bounds=Bounds(np.zeros(m+1),np.r_[np.ones(m),1e8]),
           constraints=LinearConstraint(a,np.r_[f*need[H],-np.inf],
                                        np.r_[np.repeat(np.inf,H.sum()),len(ix)]),
           options={'node_limit':100})
    if r.x is not None:
        ix=np.flatnonzero(r.x[:-1]>.5)
    rev=[]
    left=need-g[:,ix].sum(1)
    while len(ix):
        k=np.argmin((left[:,None]+g[:,ix]).max(0))
        rev.append(ix[k])
        left+=g[:,ix[k]]
        ix=np.delete(ix,k)
    return np.array(rev[::-1],int)

def proposal(g,need):
    ix=cover(g,need)
    left=need-g[:,ix].sum(1)
    scores=g.copy()
    scores[:,ix]=-np.inf
    seq=list(ix)
    for _ in range(g.shape[1]-len(ix)):
        j=np.argmin((left[:,None]-scores).max(0))
        seq.append(j)
        left-=g[:,j]
        scores[:,j]=-np.inf
    return np.array(seq,int)

def projected_stop(g,need,seq):
    hits=np.flatnonzero((need[:,None]-g[:,seq].cumsum(1)).max(0)<=0)
    return int(hits[0]+1) if len(hits) else len(seq)+1

def forecast_table(A,B,V,z,c,G):
    # These records are used only for ordering. Regenerate the original
    # directed coefficients deterministically with the opened raw K,V.
    r=np.zeros((len(c),16),np.uint16)
    raw=np.stack((A[:,c]/(V*z[:,None]),B[:,c]/z[:,None]),axis=1).reshape(12,-1)
    r[:,:12]=raw.T.astype('f2').view('u2')
    r[:,12]=c
    h=r[:,:12].view('f2').astype(float).T.reshape(6,2,-1)
    assert r.nbytes==32*len(c) and np.array_equal(r[:,12],c) and np.isfinite(h).all()
    s=np.zeros((len(c),8),np.uint16)
    s[:,:6]=G[:,c].T.astype('f2').view('u2')
    s[:,6]=c
    tiny=s[:,:6].view('f2').astype(float).T
    assert s.nbytes==16*len(c) and np.array_equal(s[:,6],c) and np.isfinite(tiny).all()
    return h[:,0]*V*z[:,None],h[:,1]*z[:,None],tiny

def fixed_spec():
    for mode,margin,b,j in R.spec():
        if mode[0]=='F' and not j:
            yield f'M{mode}_{margin}_{b}',mode[1],b,margin,None
    for t in 'UJRNTX':
        for mult in [.8,1,1.2]:
            yield f'MC{t}_{mult}',t,0,0,mult

def one(row,d,oracle=None):
    fixed,fr,qbill=joined(d)
    base,check,opened,target,common,A,B,V,a=d[:9]
    P=A.shape[1]
    empty=np.zeros(P,bool)
    y,d0,_,ok=check(base)
    z0=base[0]
    b0=R.norm(y-base[1]/z0[:,None])/V
    G0=(A+B*d0[:,None])/(V*z0[:,None])
    giant=np.flatnonzero(G0.max(0)>.05)
    other=np.flatnonzero(G0.max(0)<=.05)
    G,dR=projection(d,giant,'R',0)
    pred=G[:,other].sum(1)-(.05-b0)
    plan=np.r_[giant,other[R.order(G[:,other],pred)]] if not ok else np.empty(0,int)
    limit=max(1,len(giant),len(plan)-6)
    row.update(common=common+1536+(48*P if len(fr) else 0),
               dense=min(row['packed_fixed'],row['packed_first'])+3584,
               q_bill=qbill,active=False,adaptive={},fixed=fixed)
    for key,*_ in fixed_spec():
        fixed[key]=len(fr)
    if len(plan)<20:
        return row
    prefix=plan[:limit]
    assert np.array_equal(fr[:limit],prefix) and len(fr)>limit
    rem=np.setdiff1d(np.arange(P),plan)
    near=G[:,rem].sum(1)+b0>.046
    expect=d[15]*.05+d[13]*B[:,rem].sum(1)/z0
    active=len(plan)>=50 and near.sum()>=2 and (row['id'][1]==0 or expect[near].max()>.0006)
    top=rem[np.argsort(-G[near][:,rem],axis=1)[:,:6]].ravel()
    c=np.unique(np.r_[plan[limit:],top])
    aa,bb,tiny=forecast_table(A,B,V,z0,c,G)
    row.update(active=bool(active),pilot=prefix.tolist(),candidates=c.tolist())
    st,wi,rank=opened(base,prefix,empty)
    y,dis,pr,ok=check(st)
    assert not wi and not rank and not ok
    seen=empty.copy()
    seen[prefix]=True
    assert not seen[c].any()
    cache={}
    def stop(seq,joined):
        for j in range(1,len(seq)+1):
            ids=c[seq[:j]]
            k=(joined,tuple(ids))
            if k not in cache:
                if joined:
                    t,w,r=opened(base,np.r_[prefix,ids],empty)
                else:
                    t,w,r=opened(st,ids,seen)
                y,dis,pr,ok=check(t)
                cache[k]=None
                if ok:
                    err=float((R.norm(y-target)/V).max())
                    assert err<=pr.max()<=.05 and not w and not r
                    cache[k]=[ids.tolist(),err,float(pr.max())]
            if cache[k] is not None:
                return cache[k]
        # This package is a restricted replay, never silently pricing a miss.
        raise ArithmeticError('candidate exhaustion requires paid broad re-ranking')
    for key,t,b,margin,mult in fixed_spec():
        gv,_=projection(d,prefix,t,b)
        nu=gv[:,~seen].sum(1)+b0-.05+margin*1e-6
        if mult is not None:
            nu+=-b0+R.norm(base[1]/z0[:,None])/V*.00165*mult
        seq=proposal(gv[:,c],nu)
        if key=='MFR_0_0':
            fallback=seq
        fixed[key]=limit+len(stop(seq,True)[0])
    ratio=(st[2]+dis*st[3])/np.maximum(st[2]+dR*st[3],np.finfo(float).tiny)*z0/st[0]
    gains={64:(A[:,c]+B[:,c]*dis[:,None])/(V*st[0][:,None]),
           32:(aa+bb*dis[:,None])/(V*st[0][:,None]),
           16:tiny*ratio[:,None]}
    need=pr-.05
    for width,g in gains.items():
        seq=proposal(g,need)
        ids,err,bound=stop(seq,False)
        switch=projected_stop(g,need,seq)<projected_stop(g,need,fallback)
        row['adaptive'][str(width)]=dict(tail=ids,err=err,bound=bound,switch=bool(switch))
    if oracle:
        init=np.sort(np.array(row['adaptive']['64']['tail']))
        row['oracle']=search(d,st,seen,c,init,oracle)
    return row


def search(d,st,seen,c,init,library):
    # This is the only forecast that can see closed exact page contributions.
    # It is a diagnostic after all online choices have already been recorded.
    _,check,op,target,_,A,B,V,a=d[:9]
    z,n,au,bu=st[:4]
    dd=dict(zip(op.__code__.co_freevars,[x.cell_contents for x in op.__closure__]))
    dm=dd['me'][:,c]-dd['M'][:,c]
    dn=dd['Ne'][:,c,:]-dd['N'][:,c,:]
    x=n/z[:,None]
    zl=z-np.abs(dm).sum(1)
    dr=R.norm(dn-x[:,None,:]*dm[:,:,None]).sum(1)/zl
    assert (bu<zl).all() and (au/(V*zl)<1e2).all()
    ds=np.maximum(0,R.norm(x-a)-dr-1e-6*V)
    credits=(A[:,c]+B[:,c]*ds[:,None]+.05*V*dm)/(V*z[:,None])
    need=(au+bu*ds)/(V*z)-.0500001
    acc=np.empty((1+len(c),6,131),float)
    for l,(v,b) in enumerate([(z,dm),(au,A[:,c]),(bu,B[:,c])]):
        acc[0,:,l]=v
        acc[1:,:,l]=b.T
    acc[0,:,3:]=n
    acc[1:,:,3:]=dn.transpose(1,0,2)
    def verify(ids):
        st1,wi,rr1=op(st,ids,seen)
        y,ds,pr,ok=check(st1)
        if not ok:
            return False
        assert not wi and not rr1 and (R.norm(y-target)/V).max()<=pr.max()<=.05
        return True
    best=init
    assert verify(best) and len(c)<63
    cb=ct.CFUNCTYPE(ct.c_int,ct.c_int64,ct.c_int)
    errors=[]
    @cb
    def validate(mask,num):
        nonlocal best
        try:
            ix=c[np.flatnonzero(mask&(1<<np.arange(len(c))))]
            if verify(ix):
                best=ix
                return 1
        except Exception as ex:
            errors.append(ex)
        return 0
    lib=ct.CDLL(str(Path(library).resolve()))
    v=ct.c_void_p
    lib.run.argtypes=[ct.c_int,ct.c_int,v,v,ct.c_double,v,v,cb,v]
    bytes_=lambda u:u.ctypes.data
    credits=np.ascontiguousarray(credits.T)
    counters=np.empty(3,dtype='i8')
    count=lib.run(len(c),len(init),bytes_(acc),bytes_(a),V,bytes_(credits),
                  bytes_(need),validate,bytes_(counters))
    if errors:
        raise errors[0]
    assert len(best)==count and verify(best)
    return dict(tail=best.tolist(),counts=counters.tolist(),
                cheaper_subsets=sum(math.comb(len(c),j) for j in range(len(init))))

def main():
    x=argparse.ArgumentParser(description=__doc__)
    x.add_argument('captures')
    x.add_argument('--oracle',default='',help='compiled oracle shared library')
    x.add_argument('--indices',default='')
    args=x.parse_args()
    args.manifest_sha256=DEVELOPMENT
    args.all_offsets=False
    args.prices=''
    assert hashlib.sha256(Path(R.__file__).read_bytes()).hexdigest()==READER
    prev=None
    for row,q,k,v in R.inputs(args):
        layer=int(row['id'][1]==27)
        hot=62*layer
        p=row['n']//32-2*layer
        end=32*p
        ke,ve=[z[:end].reshape(p,32,128) for z in (k,v)]
        if prev!=row['id'][:3]:
            h=R.seal(ke,ve,8-layer,3,hot,6)
            prev=row['id'][:3]
        d=R.prepare(q,ke,ve,k[end:],v[end:],h,row,hot)
        print(json.dumps(one(row,d,args.oracle),allow_nan=False,separators=(',',':')),flush=True)
if __name__=='__main__':
    main()
