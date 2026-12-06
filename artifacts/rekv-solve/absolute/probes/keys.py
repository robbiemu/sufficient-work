"""Partial expansion of shared absolute low words for signed midpoint."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

import centered,compact,midpoint,extension,drift,frozen
from directed import *
from replay_kv_refinekv_rescore import panel

def args():
    p=ArgumentParser()
    p.add_argument('--fresh',type=Path,default=Path('/private/tmp/sufficient-work-rekv-fresh-01a2277a'))
    p.add_argument('--artifacts',type=Path,default=Path('/private/tmp/sufficient-work-kv-lean.6bJu7q/artifacts'))
    p.add_argument('--expanded',type=Path)
    p.add_argument('--early',action='store_true')
    p.add_argument('--audit',action='store_true')
    p.add_argument('--codec',action='store_true')
    p.add_argument('--plans',nargs='+')
    p.set_defaults(panel='fresh',limit_streams=None)
    return p.parse_args()

def inputs(args):
    if args.expanded:
        for key,sha,d in frozen.inputs(args.expanded):
            yield dict(id=key,manifest=frozen.MANIFEST,layer=sha),d
        return
    for _,_,_,folder,meta,layer,_,slots,audits,digest in panel(args):
        if args.early and ('5956' in meta['id'] or 'seed-13' in meta['id']):continue
        n=meta['prefill_length'];name=f'layer_{layer:02d}.npz'
        with verified_layer(folder/name,meta['layer_file_sha256']) as z:
            q,k,v,pos=(z[key] for key in ('q','k','v','query_positions'))
        assert pos.tolist()==meta['query_positions'] and q.shape==(len(pos),12,128)
        assert k.shape==v.shape==(meta['length'],2,128) and all(x.dtype==np.uint16 for x in (q,k,v))
        for g in range(2):
            cache=compact.AbsoluteCache(k[:,g],v[:,g],n,3,5,check=args.codec)
            for j in slots[:1] if args.early else slots:
                p=int(pos[j])
                query=expand_bf16(q[j,6*g:6*g+6])
                d=Group(cache,query,p+1,args.audit and (j,g) in audits)
                d.sidecar-=128*d.p
                ident=dict(id=[meta['id'],layer,g,p],manifest=digest,layer=meta['layer_file_sha256'][name])
                yield ident,compact.compact(d)

def assoc(d,wl,wh,zl,zh):
    c=d.cache
    valid=np.arange(32)[None,:]<d.c[:,None]
    alpha=((wl+wh)*.5).sum(-1)/d.c
    maxdiff=np.where(valid,np.maximum(up(alpha[...,None]-wl),up(wh-alpha[...,None])),0.)
    n1=positive_sum_bounds(maxdiff)[1]
    u2=positive_sum_bounds(up(wh*wh))[1]
    l2=low(low(zl*zl)/d.c)
    spread=np.minimum(norm_bounds(maxdiff)[1],up(np.sqrt(np.maximum(0.,up(u2-l2)))))
    one=up(up(c.rho*n1)+up(up(alpha*d.c)*c.verr))
    two=up(up(c.spectral*spread)+up(zh*c.verr))
    xi=np.minimum(up(zh*c.rho),np.minimum(one,two))
    return decode(encode_up(up(xi/d.vhi)))

def fp32(x,hi):
    """Directed 32-bit high halves of binary64, retaining its exponent range."""
    bits=x.astype('f8').view('u8')
    prefix=((bits+((1<<32)-1 if hi else 0))>>32).astype('<u4')
    y=(prefix.astype('u8')<<32).view('f8')
    assert np.isfinite(y).all() and np.all(y>=x if hi else y<=x)
    return y

def setup(d):
    midpoint.setup(d)
    midpoint.prepare(d,'spectral')
    cache=d.cache
    d.vbytes=extension.packed_values(cache)
    d.kbytes=128+cache.split.low_bytes+24+9*d.c
    d.densebytes=int(compact.plain_cost(d)+d.directory+d.vbytes.sum()-256*d.n)
    d.scan=int(2*d.directory+cache.split.prefix_bytes.sum()+512*(d.N-d.n)+536+128*d.p
               +5*aligned(8*d.p)+36*d.p+24*d.p+9*d.n)
    d.assoc=assoc(d,d.lo,d.hi,*d.mass)
    d.kmass=np.stack((fp32(d.mass[0],False),fp32(d.mass[1],True)))
    # Forecast from visible high score + average missing low. No raw prompt V.
    l,h=compact.read12(*d.tape12,d.n)
    x=(np.maximum(l,h-.1)+h)*.5
    mean=d.q@cache.sum_delta.T/np.sqrt(D)/d.c
    w=blocks(np.exp(x+mean.repeat(32,1)[:,:d.n]),d.n)
    z=w.sum(-1)
    d.fore_z=decode(encode_up(z))
    d.fore_a=assoc(d,w,w,z,z)
    w=blocks(np.exp(x),d.n)
    z=w.sum(-1)
    d.high_a=assoc(d,w,w,z,z)

def lp(d,keys=True):
    from scipy.optimize import linprog
    from scipy.sparse import hstack,vstack,eye
    t=.045
    e=np.maximum(0.,centered.dense_eta_low(d)-t)
    budget=t*(d.mass[0].sum(-1)+rounded(d.suffix[0]))
    cost=(d.b+d.coeff[2]*e[:,None]+t*(d.mass[0]-d.coeff[0]))/budget[:,None]
    partial=(d.assoc+t*(d.mass[0]-d.kmass[0]))/budget[:,None]
    cost=np.minimum(1e4,cost)
    partial=np.minimum(1e4,partial)
    full=d.kbytes+d.vbytes+41
    # Partial reads scalar headers 24, writes 60B, terminal 48 mass + center.
    K=d.kbytes+41+24+60+568
    if keys:
        W=vstack([np.c_[cost,partial],hstack([eye(d.p),eye(d.p)])])
        b=np.ones(6+d.p)
        obj=np.r_[544-full,K-full]
    else:
        W,b,obj=cost,np.ones(6),544-full
    a=linprog(obj/8192,W,b,bounds=(0,1),method='highs-ipm')
    assert a.success,a
    held=a.x[:d.p].sum()
    only=a.x[d.p:].sum() if keys else 0
    return [round(float((8192*a.fun+full.sum()+d.scan+54*d.p)*100/d.densebytes),3),round(held),round(only)]

if __name__=='__main__':
    for ident,d in inputs(args()):
        setup(d)
        rel=(d.fore_a-d.assoc)/d.assoc
        print(ident['id'],lp(d,False),lp(d,True),np.round(np.quantile(abs(rel),[.5,.95]),3),flush=True)
