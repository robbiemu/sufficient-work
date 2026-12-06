"""A mixed-output-dependent gain certificate with a priced shared-page floor."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from compact import (adjust_report,aligned,blocks,compact,groups,plain_cost,read12)
from directed import (D,HEADS,decode,encode_up,exact_sum,norm_bounds,pages,rounded)
from distortion import DistortionReader,value_radius
from kv_cert_intervals import distance_upper,down,up
from replay_kv_decoder_certificates import bound_retained,reduction_slack,rounded_residual

MODES=('blind','fixed','zero-first','small-first','large-first','weighted-first',
       'proxy','zero','small','large','observed','observed+','mass','oracle')
FIXED=tuple(m for m in MODES if m not in ('blind','observed','observed+','mass','oracle'))

def prepare(data):
    """All rank forecasts use only low sums, radii, suffix and high scores."""
    d,cache=data,data.cache
    if not hasattr(cache,'anchor'):
        cache.anchor=cache.values[:d.n].mean(0).astype('f4').astype(float)
        cache.anchor_norm=norm_bounds(cache.anchor)[1]
        dist=distance_upper(cache.values[:d.n],cache.anchor)
        cache.max_dev=np.maximum.reduceat(dist,np.arange(0,d.n,32))
        cache.center_cap=up(distance_upper(cache.vcenter,cache.anchor)+cache.verr).max()
    d.anchor=cache.anchor
    d.max_dev=max(cache.max_dev.max(),distance_upper(cache.values[d.n:d.N],cache.anchor).max())
    d.eta_cap=up(d.max_dev/d.vhi)
    v=np.maximum(1./16,up(cache.max_dev/d.vhi))
    rho=up(value_radius(cache)/d.vhi)
    al,ah,m=d.coeff
    d.b=decode(encode_up(up(up(ah*rho)+up(m*v))))
    # The following rank-only forecast uses no hidden low words or raw prompt V.
    hl,hh=read12(*d.tape12,d.n)
    point=(np.maximum(hl,hh-.1)+hh)*.5
    delta=d.q@cache.sum_delta.T/np.sqrt(D)/d.c
    w=blocks(np.exp(point+delta.repeat(32,1)[:,:d.n]),d.n)
    su=rounded(d.suffix)
    d.T=su[0]+np.maximum(w.sum(-1),ah).sum(1)
    sn=(d.suffix_num-su[0,:,None]*d.anchor)/d.vhi
    d.proxy=np.sqrt(np.square(sn).sum(-1)+((w*w).sum(-1)*v**2).sum(-1))/d.T
    d.gain_share=np.clip((d.T-su[0]-ah.sum(1))/m.sum(1),0.,1.)
    assert np.isfinite(d.proxy).all()
    d.slack=reduction_slack(d.N+4*d.p+8,d.p,D)

class CenterReader(DistortionReader):
    def __init__(self,data,mode):
        super().__init__(data,data.b)
        self.ledger['norms']=aligned(8*data.p)+520
        self.mode=mode

    def eta(self):
        """Upper ||Y_mix-anchor||/Vhi, with no reads of closed centers."""
        d=self.data
        if self.mode=='blind':
            return np.full(HEADS,d.eta_cap)
        opened_lo,opened_hi=rounded(self.opened[0],down),rounded(self.opened[1],up)
        gap=up(opened_hi-opened_lo)
        slack,floor=d.slack
        num_error=up(up(d.vhi*up(gap+up(slack*opened_hi)))+floor)
        # ||N_open - Z_open anchor|| from lower row weights and both mass endpoints.
        observed=rounded_residual(self.num,opened_lo,d.anchor)
        err=up(num_error+up(gap*d.cache.anchor_norm))
        closed=up(rounded(self.remaining[1],up)*d.cache.center_cap)
        z=rounded(self.remaining[0]+self.opened[0],down)
        val=up(up(up(up(observed+err)+closed)/z)/d.vhi)
        return np.minimum(d.eta_cap,val)

    def bounds(self):
        al,ah,m=self.remaining
        zl=al+self.opened[0]
        zh=ah+self.opened[1]
        t=zl+m
        left=up(np.array(self.remaining_d/t,dtype=float))
        right=up(np.array(m/t,dtype=float))
        r=up(left+up(self.eta()*right))
        # The threshold substitution proof applies at r<=min charged v/V.
        return rounded(zl,down),rounded(zh,up),np.where(r<=1/16,r,np.inf)

    def priority(self,eta,T,weighted):
        ids=np.flatnonzero(self.closed)
        d=self.data
        v=(d.b[:,ids]+eta[:,None]*d.coeff[2][:,ids])/T[:,None]
        if weighted:
            v*=((self.d+self.m*eta)/T)[:,None]
        self.ledger['coeff_read']+=36*len(ids)
        self.ledger['sort']+=d.p+16*len(ids)
        self.rankings+=1
        return ids[np.argsort(-v.max(0),kind='stable')]

    def initial(self):
        d=self.data
        eta={'zero-first':np.zeros(6),'small-first':np.full(6,.1),
             'large-first':np.full(6,.5)}.get(self.mode,d.proxy)
        return self.priority(eta,d.T,self.mode=='weighted-first')

    def refresh(self):
        d=self.data
        mode=self.mode
        T=d.T
        obs=np.linalg.norm(self.num/rounded(self.opened[0])[:,None]-d.anchor,axis=1)/d.vhi
        if mode=='mass':
            T=self.z+d.gain_share*self.m
        if mode=='oracle':
            eta=np.linalg.norm(d.dense-d.anchor,axis=1)/d.vhi
            T=d.mass[0].sum(1)+rounded(d.suffix[0])
        elif mode in ('observed','mass'):
            eta=obs
        elif mode=='observed+':
            eta=self.eta()
        else:
            eta={'proxy':d.proxy,'zero':np.zeros(6),'small':np.full(6,.1),'large':np.full(6,.5)}[mode]
        return self.priority(eta,T,True)

    def report(self,*candidate):
        ans=super().report(*candidate)
        d=self.data
        # Shared anchor, center cap, eta cap, T, proxy, gain_share and norm(anchor).
        state=512+8*3+8*HEADS*3
        ans['totals']+=state
        ans['state']+=state
        ans['spill_each_batch']+=2*state*self.batches
        ans['eta']=self.eta().tolist()
        return adjust_report(d,ans,'radius')

def run(d,mode,at=4):
    r=CenterReader(d,mode)
    order=r.initial()
    used=opened=0
    trajectory=[]
    for j in range(33):
        if r.can_stop():
            result=r.candidate()
            if np.all(result[1]<=down(.05)):
                report=r.report(*result)
                report['trajectory']=sha256(np.array(trajectory,dtype='<u4').tobytes()).hexdigest()
                return report
        if j==32:
            break
        if j==at and mode not in ('blind','fixed') and not mode.endswith('-first'):
            order=r.refresh()
            used=0
        k=d.p-(d.p*(31-j))//32
        batch=order[used:used+k-opened]
        if len(batch):
            r.expand(batch)
            trajectory.extend(map(int,batch))
        used+=k-opened
        opened=k
    raise ArithmeticError('checked fallback needed')

def fixed(x):
    """Exact units of 2^-1074 for nonnegative finite binary64 endpoints."""
    x=np.asarray(x,dtype=np.float64)
    assert np.isfinite(x).all() and (x>=0).all()
    bits=x.view(np.uint64)
    ex=(bits>>52)&2047
    m=(bits&((1<<52)-1))|((ex!=0).astype(np.uint64)<<52)
    return m.astype(object)<<(np.maximum(ex,1)-1).astype(object)

def dense_eta_low(d):
    mass=d.suffix+exact_sum(d.mass)
    lo=rounded(mass[0],down)
    upper=rounded(mass[1],up)
    b=bound_retained(d.suffix_num+d.nums.sum(0),rounded(mass[0]),lo,upper,d.vhi,*d.slack)
    component=np.maximum(0.,down(np.abs(b.output-d.anchor)))
    normlo=norm_bounds(component)[0]
    return np.maximum(0.,down(down(normlo-up(b.residual_upper/lo))/d.vhi))

UNIT=2**56

def floor_cost(d):
    m,al,z,b=map(fixed,(d.coeff[2],d.coeff[0],d.mass[0],d.b))
    L=d.suffix[0]+z.sum(1)
    eta=np.maximum(0.,down(dense_eta_low(d)-up(.045)))
    weights=[]
    for h,e in enumerate(eta):
        p,q=float(e).as_integer_ratio()
        # t=9/200. Mixed denominator lower mass is L-sum(z_open_lower-a_lower).
        num=(200*b[h]+9*(z[h]-al[h]-m[h]))*q+200*p*m[h]
        weights.append(UNIT*num//(9*L[h]*q))
    return eta,np.stack(weights)

def price_floor(d,prices=None):
    eta,weights=floor_cost(d)
    if prices is None:
        from scipy.optimize import linprog
        result=linprog(-np.ones(d.p),A_ub=np.asarray(weights/UNIT,dtype=float),
                       b_ub=np.ones(6),bounds=(0,1),method='highs')
        assert result.success,result.message
        prices=[max(0,int(-v*UNIT)) for v in result.ineqlin.marginals]
    # The following is an exact dual proof that does not trust the optimizer.
    assert len(prices)==6 and all(type(p) is int and p>=0 for p in prices)
    dot=np.asarray(prices,dtype=object)@weights
    cap=(UNIT*sum(prices)+sum(max(0,UNIT**2-x) for x in dot))//UNIT**2
    checkpoint=next(j for j in range(33) if (32-j)*d.p//32<=cap)
    return dict(prices=prices,closed=int(cap),checkpoint=checkpoint,eta=eta.tolist())

def replay(args):
    witnesses=list(map(json.loads,args.witness.open())) if args.witness else None
    for i,(ident,d,_) in enumerate(groups(args)):
        compact(d)
        prepare(d)
        witness=witnesses[i] if witnesses else None
        floor=price_floor(d,witness['floor']['prices'] if witness else None)
        modes={mode:run(d,mode,args.at) for mode in args.modes}
        assert all(floor['checkpoint']<=s['batches'] for s in modes.values())
        row=dict(**ident,plain=plain_cost(d),packed=d.packed,bf16=d.bf16,n=d.n,pages=d.p,
                 sidecar=d.sidecar+2*aligned(8*d.p)+520,at=args.at,
                 eta_cap=d.eta_cap,eta_proxy=d.proxy.tolist(),
                 eta_dense=(np.linalg.norm(d.dense-d.anchor,axis=1)/d.vhi).tolist(),
                 audit=d.reference is not None,floor=floor,methods=modes)
        if witness:
            assert row==witness
        print(json.dumps(row,allow_nan=False),flush=True)
    assert not witnesses or i+1==len(witnesses)

def summarize(rows):
    names=list(rows[0]['methods'])
    strata={}
    for s in rows:
        case=(s['id'][0].split('-')[0],8 if s['n']<10000 else 32)
        for key in ('joint',str(case)):
            strata.setdefault(key,[]).append(s)
    for name,S in strata.items():
        den=np.array([s['plain'] for s in S])
        modes={m:np.array([s['methods'][m]['bytes'] for s in S]) for m in names}
        env=np.stack([x for m,x in modes.items() if m in FIXED]).min(0)
        floor=np.array([s['floor']['checkpoint'] for s in S])
        static_ticks=np.array([min(s['methods'][m]['batches'] for m in names if m in FIXED) for s in S])
        for m,x in modes.items():
            stats=lambda q:[float(f'{a:.4f}') for a in (q.mean(),np.median(q),np.quantile(q,.95,method='inverted_cdf'),q.max())]
            rec=[s['methods'][m] for s in S]
            ticks=np.array([a['batches'] for a in rec])
            result=dict(group=name,mode=m,N=len(S),traffic=stats(x*100/den),max_bound=max(max(a['bounds']) for a in rec),
                below=int((x<den).sum()),vs_fixed=round(np.mean(100*(modes['fixed']-x)/den),5),
                vs_proxy=round(np.mean(100*(modes['proxy']-x)/den),5),beats_envelope=int((x<env).sum()),
                floor_hits=int((ticks==floor).sum()),static_floor_hits=int(sum(static_ticks==floor)),
                mean_gap=float(np.mean(ticks-floor)),retries=sum(a['candidates']-1 for a in rec))
            print(json.dumps(result))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    root=Path('/private/tmp/sufficient-work-kv-lean.6bJu7q')
    p.add_argument('--artifacts',type=Path,default=root/'artifacts')
    p.add_argument('--fresh',type=Path,default=Path('/private/tmp/sufficient-work-rekv-fresh-01a2277a'))
    p.add_argument('--heldout',type=Path)
    p.add_argument('--early',action='store_true')
    p.add_argument('--audit',action='store_true')
    p.add_argument('--witness',type=Path)
    p.add_argument('--report',type=Path)
    p.add_argument('--at',type=int,default=4)
    p.add_argument('--modes',choices=MODES,nargs='+',default=MODES)
    p.set_defaults(panel='fresh',limit_streams=None,variant=['a35'],codec=False)
    args=p.parse_args()
    if args.report:
        summarize(list(map(json.loads,args.report.open())))
    else:
        replay(args)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('verification requires assertions')
    main()
