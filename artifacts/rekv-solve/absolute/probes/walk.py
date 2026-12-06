"""Directed BF16 outputs from paid, independent lossless-plane actions."""
from split import *
from centered import rounded_residual

def prepare_terms(d,x):
    k,v=x.k,x.v
    p=k.p.transpose(1,0,2)
    f=k.p2.transpose(1,0,2)
    whole=pages(d.cache.values,d.n)
    assert 2.**-16<d.vlo<=d.vhi<2.**16 and d.N<=32768
    assert norm_bounds(v.mat)[1].max()<4*d.vhi and norm_bounds(v.dev)[1].max()<4*d.vhi
    base=p@v.mat
    direct=f@whole
    x.num=d.suffix_num+base.sum(0)
    x.mass=exact_sum(k.p)
    x.diff_mass=exact_sum(k.p2)-x.mass
    x.start=d.suffix[0]+x.mass.sum(-1)
    x.inc={(0,1):f@v.mat-base,(0,2):p@v.dev,(0,3):direct-base,
           (1,3):f@v.dev,(2,3):direct-p@whole}
    # Upgrade K->KV rereads K and the high-score tape to recover changed
    # weights and reads the V low record and bases. V->KV reloads all V.
    x.extra=128+k.low+24+9*d.c+128+v.low+53
    assert np.all(x.cost[1]+x.extra>=x.cost[3])
    # Exact integer identities on every channel of two token pages at all
    # six heads. Scale weights and values by units of 2^-1074.
    def units(a):
        return np.where(a>=0,1,-1).astype(object)*centered.fixed(abs(a))
    for page in sorted({0,d.p-1}):
        pp,ff,hh,ll,vv=map(units,(p[page],f[page],v.mat[page],v.dev[page],whole[page]))
        assert np.array_equal(vv,hh+ll)
        assert np.array_equal(pp@vv,pp@hh+pp@ll)
        assert np.array_equal(ff@vv-pp@hh,pp@ll+(ff-pp)@vv)
        assert np.array_equal(ff@vv-pp@hh,(ff-pp)@hh+ff@ll)

class Reader:
    def __init__(self,d,x,mode):
        self.d=d;self.x=x;self.mode=mode
        self.charge=dict(scan=x.scan,rank=0,direct=0,upgrade=0)
        self.p=np.zeros(d.p,int)
        self.total=exact_sum(x.planes[0])
        self.mass=x.start.copy()
        self.num=x.num.copy()
        self.steps=self.ranks=self.candidates=0
        self.upgrades=0
        self.e0=self.eta()
        self.fore=rounded(self.total)

    def eta(self):
        z=rounded(self.mass)
        self.y=round_bf16(self.num/z[:,None])
        self.yn=norm_bounds(self.y)[1]
        return up(self.yn/self.d.vhi)

    def result(self):
        d,x=self.d,self.x
        e=self.eta()
        l,delta,b,a=self.total
        denom=rounded(l+d.suffix[0],down)
        t=up(rounded(b+a,up)+up(e*rounded(delta,up)))
        guard=up(t/denom)
        if np.any(guard>down(.045)):return
        z=rounded(self.mass)
        # Absolute arithmetic error on each of N/V and Z.
        scale=rounded(x.start+self.mass,up)
        arith=up(up(2.**-24*scale)+2.**-980)
        suffix_gap=rounded(d.suffix[1]-d.suffix[0],up)
        res=up(rounded_residual(self.num,z,self.y)/d.vhi)
        num_err=up(up(up(arith+suffix_gap)*up(1.+e))+res)
        bound=up(up(up(up(t+num_err)/denom)*d.vhi)/d.vlo)
        actual=np.linalg.norm(self.y-d.dense,axis=1)/d.vlo
        assert np.all(actual<=bound)
        self.candidates+=1
        if np.any(bound>down(.05)):return
        if d.reference is not None:
            audit=reference_error_bounds(self.y,d.reference)[1]
            assert np.all(audit<=bound)
        B=sum(self.charge.values())
        return dict(B=int(B),pct=100*B/x.dense,ledger=self.charge,rank=self.ranks,
            counts=np.bincount(self.p,minlength=4).tolist(),upgrades=self.upgrades,
            max_bound=bound.max(),max_actual=actual.max(),steps=self.steps,
            candidates=self.candidates,output=sha256(self.y.astype('<f4').tobytes()).hexdigest(),
            status=sha256(self.p.astype('u1').tobytes()).hexdigest())

    def step(self,ids,to):
        d,x=self.d,self.x
        before=self.p[ids].copy()
        self.steps+=1
        for old,new in x.inc:
            J=ids[(before==old)&(to==new)]
            if not len(J):continue
            if old==0:
                self.charge['direct']+=int(x.cost[new,J].sum())
                # Forecast after this decision using public fields only.
                _,de,b,a=x.planes[0][:,:,J].sum(-1)
                if new&1:
                    self.fore[0]+=de
                    self.fore[1]-=de
                    self.fore[2]-=b
                if new&2:self.fore[3]-=a
            else:
                self.upgrades+=len(J)
                self.charge['upgrade']+=int((x.extra[J] if old==1 else x.cost[3,J]).sum())
            if new&1 and not old&1:
                self.mass+=x.diff_mass[:,J].sum(-1)
            self.total-=exact_sum(x.planes[old][:,:,J])
            self.total+=exact_sum(x.planes[new][:,:,J])
            self.num+=x.inc[old,new][J].sum(0)
            self.p[J]=new
        assert np.array_equal(self.p[ids],to)

    def rank(self):
        d,x=self.d,self.x
        mode=self.mode
        ids=np.flatnonzero(self.p==0)
        self.charge['rank']+=d.p+64*len(ids)
        self.ranks+=1
        if mode=='observed':
            e=self.eta()
            l,delta,b,a=rounded(self.total)
        else:
            e=self.e0
            l,delta,b,a=self.fore
        den=rounded(d.suffix[0])+l
        pressure=(b+a+delta*e)/den
        weight=(pressure if mode in ('weighted','forecast','observed') else 1.)/den
        _,rad,err,val=x.planes[0][:,:,ids]
        K=err+(e[:,None]+.045)*rad
        scores=np.stack([((charge*weight[:,None]).max(0))/x.cost[act,ids]
                  for act,charge in enumerate((K,val,K+val),1)])
        if mode in ('key','value','full'):
            best=np.full(len(ids),('key','value','full').index(mode))
        else:best=np.argmax(scores,axis=0)
        order=np.argsort(-scores[best,np.arange(len(ids))],kind='stable')
        return ids[order],1+best[order]

def policy(d,x,mode):
    r=Reader(d,x,mode)
    ans=r.result()
    if ans:return ans
    ids,actions=r.rank();initial=ids.copy()
    while len(ids):
        r.step(ids[:8],actions[:8])
        ans=r.result()
        if ans:return ans
        ids,actions=ids[8:],actions[8:]
        if r.steps==1 and mode in ('observed','forecast'):
            ids,actions=r.rank()
    r.charge['rank']+=5*d.p
    ids=initial[r.p[initial]!=3]
    for j in range(0,len(ids),8):
        group=ids[j:j+8]
        r.step(group,np.full(len(group),3))
        ans=r.result()
        if ans:return ans
    raise ArithmeticError('checked fallback required')

def run(options):
    modes=('full','key','value','cost','weighted','forecast','observed')
    for j,(ident,d) in enumerate(inputs(options)):
        if j in (0,6):
            d.reference=dense_reference_bounds(d.q,d.cache.keys[:d.N],d.cache.values[:d.N])
        d.op=upper_op(d.cache.values[:d.n],d.c)
        v=value(d,5,True)
        results={}
        for t in (3,4):
            k=key(d,t,True)
            x=prepare(d,k,v)
            prepare_terms(d,x)
            rows={m:policy(d,x,m) for m in modes}
            results[str(t)+'5']=dict(scan=x.scan,dense=x.dense,plans=rows)
        print(json.dumps(dict(**ident,results=results,audit=d.reference is not None),allow_nan=False),flush=True)

if __name__=='__main__':run(args())
