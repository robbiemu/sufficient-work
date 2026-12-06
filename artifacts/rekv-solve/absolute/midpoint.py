"""Signed midpoint estimates on the independent residual layout."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

import centered
import compact
import extension
from directed import (rounded,exact_sum,encode_up,decode,scores,exp_bounds,up,down,low,blocks,pages,
                      aligned,norm_bounds,positive_sum_bounds,sum_bounds,distance_upper)
from centered import rounded_residual

def operator_upper(cache):
    """Verify a PSD majorant independent of the Cholesky/eigenvalue proposal."""
    v=pages(cache.values,cache.n)
    c=cache.vcenter
    peak=np.maximum(np.abs(v).max((1,2)),np.abs(c).max(1))
    scale=np.ldexp(np.ones_like(peak),np.frexp(np.where(peak>0,peak,1.))[1])
    assert np.isfinite(scale).all() and np.all(scale>0) and np.all(peak<=scale)
    mask=np.arange(32)[None,:]<cache.c[:,None]
    x=np.where(mask[...,None],v/scale[:,None,None]-c[:,None]/scale[:,None,None],0.)
    assert np.max(np.abs(x))<=2
    gram=x@x.transpose(0,2,1)
    largest=np.linalg.eigvalsh(gram)[:,-1]
    lam=largest+np.maximum(1.,largest)*2.**-28
    assert (lam>=0).all() and (lam<32768).all()
    diag=lam[:,None,None]*np.eye(32)
    root=np.linalg.cholesky(diag-gram)
    assert np.isfinite(root).all() and np.abs(root).max()<=256
    residual=gram+root@root.transpose(0,2,1)-diag
    # Every scaled BF16 and FP32 input is exact. Subtraction and all binary64
    # products have absolute Gram error <2^-34. For the Cholesky product allow
    # 32 terms of magnitude <=256^2, 64 unit roundoffs, plus two residual adds.
    # 2^-23 exceeds the total per-entry discrepancy, including subnormals.
    err=up(np.abs(residual).max((1,2))+2.**-23)
    inflated=up(lam+up(32*err))
    spectral=up(up(np.sqrt(inflated))*scale)
    # Separate Frobenius/row sum comparator, also outward.
    cap=up(np.abs(gram)+2.**-34)
    trace=norm_bounds(cap.reshape(len(c),-1))[1]
    row_sum=positive_sum_bounds(cap)[1].max(1)
    simple=up(up(np.sqrt(np.minimum(trace,row_sum)))*scale)
    return np.minimum(simple,spectral),simple

def endpoints(d):
    """Tighten a <= z <= a+m from prefix intervals and the exact centered sum."""
    cache=d.cache;n=d.n
    pivot=scores(d.q,cache.keys[n:d.N])[1].max(1,keepdims=True)
    highlo,highhi=scores(d.q,cache.high)
    hl,hh=down(highlo-pivot),up(highhi-pivot)
    sl,sh=scores(d.q,cache.sum_delta)
    ml=down(down(sum_bounds(blocks(hl,n))[0]+sl)/d.c)
    mh=up(up(sum_bounds(blocks(hh,n))[1]+sh)/d.c)
    rl,rh=scores(d.q,(cache.rlo+cache.rhi)*.5)
    rad=scores(np.abs(d.q),(cache.rhi-cache.rlo)*.5)[1]
    l=down(down(hl+rl)-rad)
    h=up(up(hh+rh)+rad)
    wl,wh=exp_bounds(l,h)
    wl,wh=blocks(wl,n),blocks(wh,n)
    # R(x)=exp(x)-1-x, minimized at the point nearest zero.
    l=down(l-mh.repeat(32,1)[:,:n]);h=up(h-ml.repeat(32,1)[:,:n])
    closest=np.maximum(l,np.minimum(h,0.))
    rlo=low(down(exp_bounds(closest,closest)[0]-1.)-closest)
    lower_gain=low(positive_sum_bounds(blocks(rlo,n))[0]*exp_bounds(ml,mh)[0])
    al,ah,m=d.coeff
    zl=np.maximum(positive_sum_bounds(wl)[0],low(al+lower_gain))
    zh=np.minimum(positive_sum_bounds(wh)[1],up(ah+m))
    assert np.all(zl<=zh)
    # The exact weighted-value association admits three independent caps.
    valid=np.arange(32)[None,:]<d.c[:,None]
    alpha=((wl+wh)*.5).sum(-1)/d.c
    maxdiff=np.where(valid,np.maximum(up(alpha[...,None]-wl),up(wh-alpha[...,None])),0.)
    n1=positive_sum_bounds(maxdiff)[1]
    u2=positive_sum_bounds(up(wh*wh))[1]
    l2=low(low(zl*zl)/d.c)
    spread=np.minimum(norm_bounds(maxdiff)[1],up(np.sqrt(np.maximum(0.,up(u2-l2)))))
    return zl,zh,n1,spread,alpha

def proxy_planes(l,h):
    upper=encode_up(h)
    word=encode_up(l)
    lo=np.where(word>0,decode(np.maximum(0,word.astype(int)-1)),0.)
    hi=decode(upper)
    assert np.all(lo<=l) and np.all(h<=hi)
    proxy=.5*lo+.5*hi
    delta=np.maximum(up(proxy-lo),up(hi-proxy))
    return np.stack((word,upper)),np.stack((lo,proxy,delta))

def setup(d):
    centered.prepare(d)
    cache=d.cache
    if not hasattr(cache,'spectral'):
        cache.spectral,cache.simple=operator_upper(cache)
        cache.dist=distance_upper(cache.vcenter,cache.anchor)
    d.eta_cap=max(d.eta_cap,float(up(cache.dist.max()/d.vhi)))
    d.ordinary=d.coeff.copy()
    d.ordinary_b=d.b.copy()
    d.endpoints=endpoints(d)

def prepare(d,family):
    c=d.cache
    al,ah,m=d.ordinary
    zl,zh,n1,spread,alpha=d.endpoints
    if family=='radius-raw':
        mid_l,mid_h=al,up(ah+m)
    else:
        mid_l,mid_h=zl,zh
    d.planes,d.coeff=proxy_planes(mid_l,mid_h)
    low_mass,proxy,delta=d.coeff
    rho=c.rho
    xi=up(zh*rho)
    if family in ('simple','spectral'):
        op=c.spectral if family=='spectral' else c.simple
        one=up(up(rho*n1)+up(up(alpha*d.c)*c.verr))
        two=up(up(op*spread)+up(zh*c.verr))
        xi=np.minimum(xi,np.minimum(one,two))
    d.b=decode(encode_up(up(up(up(delta*c.dist)+xi)/d.vhi)))
    d.initial=exact_sum(d.coeff)
    su=rounded(d.suffix[0])
    d.gain_share=np.clip((d.T-su-proxy.sum(1))/delta.sum(1),-1.,1.)
    d.width_median=float(np.median(delta/proxy))
    d.assoc_median=float(np.median(xi/up(zh*rho)))
    d.family=family

class MidReader(extension.Alternatives):
    def __init__(self,d,mode):
        super().__init__(d,mode)
        fields=3 if d.family in ('simple','spectral') else 1
        # Read ||vcenter-u||, plus the operator and centroid error when used.
        self.ledger['moment_headers']=fields*aligned(8*d.p)

    def eta(self):
        d=self.data
        if self.mode=='blind':return np.full(6,d.eta_cap)
        ol,oh=rounded(self.opened[0],down),rounded(self.opened[1],up)
        gap=up(oh-ol)
        slack,floor=d.slack
        num_error=up(up(d.vhi*up(gap+up(slack*oh)))+floor)
        observed=rounded_residual(self.num,ol,d.anchor)
        err=up(num_error+up(gap*d.cache.anchor_norm))
        closed=up(rounded(self.remaining[1],up)*d.cache.center_cap)
        z=rounded(self.remaining[1]+self.opened[0],down)
        v=up(up(up(up(observed+err)+closed)/z)/d.vhi)
        return np.minimum(d.eta_cap,v)

    def bounds(self):
        low,p,delta=self.remaining
        denominator=low+self.opened[0]
        left=up(np.array(self.remaining_d/denominator,dtype=float))
        right=up(np.array(delta/denominator,dtype=float))
        risk=up(left+up(self.eta()*right))
        return rounded(self.opened[0]+p,down),rounded(self.opened[1]+p,up),risk

    def candidate(self):
        self.ledger['coeff_read']+=12*int(self.closed.sum())
        return super().candidate()

centered.CenterReader=MidReader

def pressure(d):
    b,z,l,delta=map(centered.fixed,(d.b,d.mass[0],d.coeff[0],d.coeff[2]))
    L=d.suffix[0]+z.sum(1)
    eta=np.maximum(0.,down(centered.dense_eta_low(d)-up(.045)))
    w=[]
    for h,e in enumerate(eta):
        p,q=float(e).as_integer_ratio()
        num=(200*b[h]+9*(z[h]-l[h]))*q+200*p*delta[h]
        w.append(centered.UNIT*num//(9*L[h]*q))
    return eta,np.stack(w)

centered.floor_cost=pressure

def replay(args):
    witnesses=list(map(json.loads,args.witness.open())) if args.witness else None
    seen=0
    for ident,d,_ in compact.groups(args):
        compact.compact(d)
        setup(d)
        for family in args.family:
            prepare(d,family)
            witness=witnesses[seen] if witnesses else None
            floor=centered.price_floor(d,witness['floor']['prices'] if witness else None)
            methods={m:centered.run(d,m,4) for m in args.mode}
            extra=(2 if family in ('spectral','simple') else 1)*aligned(8*d.p)
            row=dict(**ident,family=family,plain=compact.plain_cost(d),packed=d.packed,bf16=d.bf16,n=d.n,pages=d.p,
                     sidecar=d.sidecar+2*aligned(8*d.p)+520+extra,at=4,floor=floor,methods=methods,
                     eta_cap=d.eta_cap,eta_proxy=d.proxy.tolist(),width=d.width_median,association=d.assoc_median,
                     audit=d.reference is not None)
            assert all(floor['checkpoint']<=r['batches'] for r in methods.values())
            extension.add_values(row,d)
            if witness: assert row==witness
            print(json.dumps(row,allow_nan=False),flush=True)
            seen+=1
    assert not witnesses or seen==len(witnesses)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--early',action='store_true')
    p.add_argument('--audit',action='store_true')
    p.add_argument('--codec',action='store_true')
    p.add_argument('--fresh',type=Path,default=Path('/private/tmp/sufficient-work-rekv-fresh-01a2277a'))
    p.add_argument('--heldout',type=Path)
    p.add_argument('--artifacts',type=Path,default=Path('/private/tmp/sufficient-work-kv-lean.6bJu7q/artifacts'))
    p.add_argument('--family',nargs='+',choices=['spectral','simple','radius-raw','radius'],default=['spectral'])
    p.add_argument('--mode',nargs='+',default=extension.METHODS)
    p.add_argument('--witness',type=Path)
    p.set_defaults(panel='fresh',limit_streams=None,variant=['a35'])
    replay(p.parse_args())

if __name__=='__main__':
    if not __debug__:raise RuntimeError('verification requires assertions')
    main()
