"""Double split using independent exact absolute mantissa fields."""
from types import SimpleNamespace
from hashlib import sha256
import keys as src
from keys import *
import absolute
from kv_cert_intervals import box_scores

def upper_op(mat,c):
    # The verified scaling and Gram construction assumes exactly scaled operands.
    return midpoint.operator_upper(SimpleNamespace(values=mat,n=len(mat),vcenter=np.zeros((len(c),128)),c=c))[0]

def value(d,T,check):
    word=(d.cache.values[:d.n].astype('f4').view('u4')>>16).astype('u2')
    s=absolute.seal_absolute(word,3,T)
    if check:absolute.check(s,word)
    high,l,h=s.peek()
    dev=s.reveal()
    assert np.all(l<=dev) and np.all(dev<=h)
    assert np.array_equal(np.where(dev==0,high,high+dev).view('u8'),d.cache.values[:d.n].view('u8'))
    v=pages(high,d.n)
    dv=pages(dev,d.n)
    devrad=norm_bounds(pages(np.maximum(abs(l),abs(h)),d.n))[1]
    valcap=np.minimum(up(norm_bounds(v)[1]+devrad),d.vhi)
    return SimpleNamespace(mat=v,dev=dv,devrad=devrad,valcap=valcap,
        op=upper_op(dev,d.c),prefix=s.prefix_bytes,low=s.low_bytes,plain=s.plain_bytes)

def key(d,T,check):
    n=d.n;c=d.cache
    if T==5:
        s,high,l,h,dev=c.split,c.high,c.rlo,c.rhi,c.delta
    else:
        s=absolute.seal_absolute(c.words[:n],3,T)
        high,l,h=s.peek();dev=s.reveal()
    if check:absolute.check(s,c.words[:n])
    pivot=scores(d.q,c.keys[n:d.N])[1].max(1,keepdims=True)
    ql,qh=scores(d.q,high)
    ql,qh=down(ql-pivot),up(qh-pivot)
    _,_,tl,th=compact.tape12(ql,qh)
    point=(np.maximum(tl,th-.1)+th)*.5
    # This choice is only a proxy: the interval encloses the true weights.
    p=blocks(exp_bounds(point,point)[0],n)
    (el,_),(_,eh)=box_scores(d.q,l,h)
    wl,wh=exp_bounds(down(ql+el),up(qh+eh))
    lo,hi=blocks(wl,n),blocks(wh,n)
    rl,rh=scores(d.q,dev)
    al,ah=exp_bounds(down(tl+rl),up(th+rh))
    al,ah=blocks(al,n),blocks(ah,n)
    p2=.5*al+.5*ah
    return SimpleNamespace(p=p,p2=p2,lo=lo,hi=hi,lo2=al,hi2=ah,
         prefix=s.prefix_bytes,low=s.low_bytes,plain=s.plain_bytes)

def down16(x):
    code=encode_up(x)
    return np.where(code>0,decode(np.maximum(code.astype(int)-1,0)),0.)

def coeff(d,k,v,opened):
    p,lo,hi=(k.p2,k.lo2,k.hi2) if opened else (k.p,k.lo,k.hi)
    err=np.maximum(up(p-lo),up(hi-p))
    kc=np.minimum(positive_sum_bounds(up(err*v.valcap))[1],up(d.op*norm_bounds(err)[1]))
    ac=np.minimum(positive_sum_bounds(up(p*v.devrad))[1],up(v.op*norm_bounds(p)[1]))
    zlo=positive_sum_bounds(lo)[0]
    zhi=positive_sum_bounds(hi)[1]
    pl,ph=positive_sum_bounds(p)
    delta=np.maximum(up(ph-zlo),up(zhi-pl))
    u=lambda x:decode(encode_up(x))
    return np.stack([down16(zlo),u(delta),u(up(kc/d.vhi)),u(up(ac/d.vhi))])

def prepare(d,k,v):
    x=SimpleNamespace(k=k,v=v)
    x.dense=int(2*d.directory+k.plain.sum()+v.plain.sum()+512*(d.N-d.n))
    # Prefix records, two scalar operator caps, scale, 4 coefficients x 6 x 2,
    # and the existing projected key score tape. Low sums are unused.
    x.scan=int(2*d.directory+k.prefix.sum()+v.prefix.sum()+512*(d.N-d.n)+16+
               2*aligned(8*d.p)+48*d.p+24*d.p+9*d.n)
    tape=24+9*d.c
    kr=128+k.low+tape
    # K correction requires high V anyway, covering its header if opening full.
    full=kr+v.prefix+v.low+53+16
    K=kr+v.prefix+53+16+48  # store replacement coefficients
    V=128+v.low+tape+53
    x.cost=np.stack([np.zeros(d.p,int),K,V,full])
    a=coeff(d,k,v,False)
    b=coeff(d,k,v,True)
    z=a.copy();z[3]=0
    w=b.copy();w[3]=0
    x.planes=np.stack((a,b,z,w))
    x.prefix=100*(d.directory*2+int(k.prefix.sum()+v.prefix.sum())+512*(d.N-d.n))/x.dense
    return x

def floor(d,x):
    from scipy.optimize import linprog
    from scipy.sparse import hstack,vstack,eye
    # Charge even re-ranked, delayed actions only their direct costs.
    # Optimistic bound ignoring the norm term, rank and precision reserve.
    unit=centered.UNIT
    zl,delta,b,a=map(centered.fixed,x.planes.transpose(1,0,2,3))
    w=200*(b+a)-9*zl
    den=9*d.suffix[0]-w[3].sum(-1)
    assert (den>0).all()
    ws=unit*(w[:3]-w[3])//den[None,:,None]
    base=x.cost[3]
    saving=(base-x.cost[:3]).ravel()
    W=np.hstack(list(ws))
    A=vstack([np.asarray(W/unit,dtype=float),hstack([eye(d.p)]*3)])
    res=linprog(-saving/8192,A,np.ones(d.p+6),bounds=(0,1),method='highs-ipm')
    if not res.success:res=linprog(-saving/8192,A,np.ones(d.p+6),bounds=(0,1),method='highs')
    assert res.success,res.message
    price=np.array([max(0,int(-y*8192*unit)) for y in res.ineqlin.marginals[:6]],dtype=object)
    local=(saving.astype(object)*unit**2-price@W).reshape(3,-1)
    saved=(unit*sum(price)+np.maximum(0,local.max(0)).sum())//unit**2
    F=int(x.scan+base.sum()-saved)
    n=list(map(float,res.x.reshape(3,-1).sum(-1)))
    return dict(B=F,pct=100*F/x.dense,counts=[*n,d.p-sum(n)],price=price.tolist())

def run(args):
    for ident,d in inputs(args):
        d.op=upper_op(d.cache.values[:d.n],d.c)
        # Screening sweeps fixed codec offsets without using validation.
        vals={t:value(d,t,args.codec) for t in (4,5)}
        result={}
        for tk in (2,3,4,5):
            k=key(d,tk,args.codec)
            for tv,v in vals.items():
                x=prepare(d,k,v)
                result[f'{tk}{tv}']=dict(scan=x.scan,dense=x.dense,prefix=x.prefix,lp=floor(d,x))
        print(json.dumps(dict(**ident,result=result)),flush=True)

if __name__=='__main__':run(args())
