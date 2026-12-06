"""Compact projection tapes and absolute-bit residuals for matched reader comparisons."""
from hashlib import sha256
import numpy as np
import absolute
from directed import PAGE, D, Group, up, down, scores, exp_bounds, positive_sum_bounds, blocks, pages, counts, verified_layer, expand_bf16, aligned, centroid, norm_bounds
EDGE=np.r_[0.,np.cumsum(np.repeat(np.exp2(np.arange(12)-10),2048>>np.arange(12))),np.inf]
assert len(EDGE)==4097 and EDGE[-2]==24

def tape12(hl,hh):
    heads,n=hl.shape
    peak=np.maximum.reduceat(hh,np.arange(0,n,PAGE),axis=1)
    cap=peak.astype('f4')
    cap=np.where(cap.astype(float)<peak,np.nextafter(cap,np.float32(np.inf)),cap)
    assert np.isfinite(cap).all()
    offset=cap.astype(float).repeat(PAGE,1)[:,:n]-(hl+hh)*.5
    codes=np.clip(np.searchsorted(EDGE,offset,side='right')-1,0,4095)
    # Row-major pairs of 12-bit integers in three bytes.
    pair=(codes.T[:,0::2]|(codes.T[:,1::2]<<12)).astype('<u4').copy(order='C')
    data=pair.view('u1').reshape(n,heads//2,4)[:,:,:3].copy().tobytes()
    cap=cap.astype('<f4').T.copy().tobytes()
    lo,hi=read12(cap,data,n)
    assert np.all(lo<=hl) and np.all(hh<=hi)
    return cap,data,lo,hi

def read12(cap,data,n):
    p=(n+PAGE-1)//PAGE
    caps=np.frombuffer(cap,'<f4').reshape(p,6).T.astype(float)
    assert len(data)==9*n and len(cap)==24*p
    top=caps.repeat(PAGE,axis=1)[:,:n]
    raw=np.zeros((n,3,4),dtype='u1')
    raw[:,:,:3]=np.frombuffer(data,'u1').reshape(n,3,3)
    pair=raw.view('<u4').reshape(n,3)
    idx=np.stack((pair&4095,pair>>12),axis=2).reshape(n,6).T
    slack=2.**-16
    l=down(down(top-EDGE[idx+1])-slack)
    h=np.minimum(top,up(up(top-EDGE[idx])+slack))
    return l,h

class AbsoluteCache:
    def __init__(self,kw,vw,n,average=3,T=5,check=False):
        self.n=n
        self.words=kw
        self.keys,self.values=expand_bf16(kw),expand_bf16(vw)
        self.split=absolute.seal_absolute(kw[:n],average,T)
        if check:
            self.backing,self.sumbytes=absolute.check(self.split,kw[:n])
        self.high,self.rlo,self.rhi=self.split.peek()
        self.delta=self.split.reveal()
        original=np.where(self.delta==0,self.high,self.high+self.delta)
        assert np.array_equal(original.view('u8'),self.keys[:n].view('u8'))
        assert np.all(self.rlo<=self.delta) and np.all(self.delta<=self.rhi)
        self.sum_delta=self.split.sum_delta()
        assert np.array_equal(self.sum_delta,pages(self.delta,n).sum(1))
        self.c=counts(n)
        self.p=len(self.c)
        self.vcenter,self.verr=centroid(pages(self.values,n),self.c)
        vl,vh=norm_bounds(self.values[:n])
        self.scale=vl.max(),vh.max()

def compact(d):
    cache=d.cache
    q,n=d.q,d.n
    pivot=scores(q,cache.keys[n:d.N])[1].max(1,keepdims=True)
    hl,hh=scores(q,cache.high)
    caps,payload,tl,th=tape12(down(hl-pivot),up(hh-pivot))
    d.tape12=(caps,payload)
    rl,rh=scores(q,cache.delta)
    wl,wh=exp_bounds(down(tl+rl),up(th+rh))
    d.lo,d.hi=blocks(wl,n),blocks(wh,n)
    d.nums=d.lo.transpose(1,0,2)@pages(cache.values,n)
    d.mass=np.stack((positive_sum_bounds(d.lo)[0],positive_sum_bounds(d.hi)[1]))
    assert np.isfinite(d.mass).all() and np.isfinite(d.nums).all()
    return d

def plain_cost(d):
    """Same 7 exponent bins, 3-bit tag plus 8-bit ordinary or 16-bit escape."""
    if isinstance(d.cache,AbsoluteCache):
        plain=d.cache.split.plain_bytes
    else:
        base=d.cache.split.base.repeat(PAGE,0)[:d.n].astype('i2')
        step=((d.cache.words[:d.n]>>7)&255).astype('i2')-base
        esc=pages((step<0)|(step>6),d.n).sum((1,2))
        plain=128+aligned(176*d.c+esc)
    return d.directory+int(plain.sum())+256*d.n+512*(d.N-d.n)

def adjust_report(d,r,family='radius'):
    """Use the actual field sizes; selection and issuance never depend on charges."""
    l=r['ledger']
    p=d.p
    opened,rows=r['opened'],r['rows']
    if isinstance(d.cache,AbsoluteCache):
        l['sidecar']-=128*p
    if hasattr(d,'tape12'):
        size=sum(map(len,d.tape12))
        r['state']-=l['tape_write']-size
        l['tape_write']=size
        l['tape_read']=24*opened+9*rows
    if family=='one':
        # D is identical to A, so no additional distortion field or radius needed.
        l['value_radius']=0
        l['coeff_write']-=12*p
        l['coeff_read']-=12*(p+opened+(p//2 if r['rankings']>1 else 0))
        r['state']-=12*p+272*6
        r['totals']-=272*6
        r['spill_each_batch']-=2*272*6*r['batches']
    r['bytes']=sum(l.values())
    return r
