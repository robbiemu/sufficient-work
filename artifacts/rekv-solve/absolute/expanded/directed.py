"""Split BF16 keys, project compact high parts, and expose low parts only on expansion.

CPU replay charges logical transfers. Offline verification materializes all actions
and enforces the information restriction in Reader. No timings are inferred.
"""
from dataclasses import dataclass
import hashlib
import numpy as np
from kv_cert_intervals import distance_upper, down, exp_bounds, norm_bounds, positive_sum_bounds, scores, sum_bounds, up
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_refinekv_rescore import centroid, dense64, exact_sum, pages, rounded
from kv_region_tree import round_bf16
from replay_kv_decoder_certificates import bound_retained, reduction_slack
from replay_kv_refinekv_rescore import expand_bf16, verified_layer
PAGE, D, HEADS = 32, 128, 6

def low(x):
    return np.maximum(0.,down(x))

def aligned(x):
    return ((x+127)//128)*128

def blocks(s,n):
    return pages(s.T,n).transpose(2,0,1)

def counts(n):
    return np.minimum(PAGE,n-np.arange(0,n,PAGE))

def encode_up(x):
    """Unsigned 16-bit floating plane with 7 fraction bits. Minimum 2^-127."""
    assert np.all(np.isfinite(x)) and np.all(x>=0)
    frac,exp=np.frexp(np.maximum(x,2.**-127))
    j=(exp+126)*128+np.ceil(frac*256).astype(int)-128
    assert np.all(j>=0) and np.all(j<65536)
    word=j.astype('u2')
    assert np.all(decode(word)>=x)
    return word

def decode(word):
    return np.ldexp((128+(word.astype(int)&127)).astype(float),
                    (word.astype(int)>>7)-134)

def unpack_coeff(planes):
    ah,m=decode(planes)
    # Two predecessor steps enclose the tiny interval from the directed centroid.
    al=np.where(planes[0]>=2,decode(np.maximum(0,planes[0].astype(int)-2)),0.)
    return np.array([al,ah,m])

def encode_tape(hl,hh,n):
    """Per-head page maximum plus distances in units of 2^-10."""
    cap=np.maximum.reduceat(hh,np.arange(0,n,PAGE),axis=1)
    center=(hl+hh)*.5
    offset=np.rint((cap.repeat(PAGE,1)[:,:n]-center)*1024.)
    code=np.clip(offset,0,65535).astype('u2')
    tape=cap,code
    tl,th=decode_tape(tape)
    assert np.all(tl<=hl) and np.all(hh<=th)
    return tape

def decode_tape(tape):
    cap,code=tape
    top=cap.repeat(PAGE,1)[:,:code.shape[1]]
    off=code.astype(float)*2.**-10
    slack=2.**-11+2.**-16
    return (np.where(code==65535,-np.inf,down(down(top-off)-slack)),
            np.minimum(top,up(up(top-off)+slack)))

def make_planes(q,high,rlo,rhi,sum_delta,c,pivot):
    """All issuance coefficients depend only on the prefix and exact low sums."""
    n=int(c.sum())
    hl,hh=scores(q,high)
    hl,hh=down(hl-pivot),up(hh-pivot)
    tape=encode_tape(hl,hh,n)
    dl,dh=scores(q,sum_delta)
    ml=down(down(sum_bounds(blocks(hl,n))[0]+dl)/c)
    mh=up(up(sum_bounds(blocks(hh,n))[1]+dh)/c)
    el,eh=exp_bounds(ml,mh)
    al,ah=low(c*el),up(c*eh)
    # Residual endpoints are dyadic with a common per-entry unit.
    center=(rlo+rhi)*.5
    radius=(rhi-rlo)*.5
    sl,sh=scores(q,center)
    ru=scores(np.abs(q),radius)[1]
    left=down(down(down(hl+sl)-ru)-mh.repeat(PAGE,1)[:,:n])
    right=up(up(up(hh+sh)+ru)-ml.repeat(PAGE,1)[:,:n])
    def remainder(x):
        return np.maximum(0.,up(up(exp_bounds(x,x)[1]-1.)-x))
    rr=np.maximum(remainder(left),remainder(right))
    m=up(eh*positive_sum_bounds(blocks(rr,n))[1])
    planes=encode_up(np.stack([ah,m]))
    aa,_,_=unpack_coeff(planes)
    assert np.all(aa<=al)
    return planes,tape

class Group:
    """Offline actions. Reader accesses open masses and vectors only at expansion."""
    def __init__(self,cache,q,N,audit=False):
        self.cache=cache
        self.N=N
        n,c=cache.n,cache.c
        assert n<N<=len(cache.keys) and N<2**25
        self.n,self.c,self.p=n,c,cache.p
        self.q=q
        slo,shi=scores(q,cache.keys[n:N])
        pivot=shi.max(1,keepdims=True)
        sl,sh=exp_bounds(down(slo-pivot),up(shi-pivot))
        cvl,cvh=norm_bounds(cache.values[n:N])
        self.vlo=max(cache.scale[0],cvl.max())
        self.vhi=max(cache.scale[1],cvh.max())
        self.suffix=exact_sum(np.stack((sl,sh)))
        self.suffix_num=sl@cache.values[n:N]
        self.planes,self.tape=make_planes(q,cache.high,cache.rlo,cache.rhi,cache.sum_delta,c,pivot)
        self.coeff=unpack_coeff(self.planes)
        self.initial=exact_sum(self.coeff)
        # Precompute all possible actions for repeated policy comparisons.
        tl,th=decode_tape(self.tape)
        rl,rh=scores(q,cache.delta)
        wl,wh=exp_bounds(down(tl+rl),up(th+rh))
        self.lo,self.hi=blocks(wl,n),blocks(wh,n)
        self.nums=self.lo.transpose(1,0,2)@pages(cache.values,n)
        self.mass=np.stack((positive_sum_bounds(self.lo)[0],positive_sum_bounds(self.hi)[1]))
        assert np.isfinite(self.mass).all() and np.isfinite(self.nums).all()
        self.dense=dense64(q,cache.keys[:N],cache.values[:N])
        self.reference=dense_reference_bounds(q,cache.keys[:N],cache.values[:N]) if audit else None
        raw=(q@cache.keys[:n].T)/np.sqrt(128.)-pivot
        true=blocks(np.exp(raw),n).sum(-1)
        exacta=c*np.exp(blocks(raw,n).sum(-1)/c)
        self.ratio=np.median(self.coeff[2][true>exacta]/(true-exacta)[true>exacta])
        assert np.all((true-exacta)<=self.coeff[2]*(1.+1.e-8))
        self.bf16=512*N
        self.directory=aligned(8*self.p+8)
        self.packed=int(self.directory+cache.split.prefix_bytes.sum()+cache.split.low_bytes.sum()+256*n+512*(N-n))
        self.sidecar=16+(256+520)*self.p

class Reader:
    def __init__(self,data):
        self.data=data
        self.closed=np.ones(data.p,dtype=bool)
        self.remaining=data.initial.copy()
        self.opened=data.suffix.copy()
        self.num=data.suffix_num.copy()
        self.ledger=dict(directory=data.directory,prefix=int(data.cache.split.prefix_bytes.sum()),
                         sidecar=16+256*data.p,tape_write=12*data.n+48*data.p,
                         coeff_write=24*data.p,raw_suffix=512*(data.N-data.n),
                         tail=0,bases=0,values=0,tape_read=0,coeff_read=0,
                         sort=0,index=0,centers=0)
        self.rankings=self.batches=self.candidates=0

    @property
    def z(self):
        return rounded(self.remaining[1]+self.opened[0])

    @property
    def a(self):
        return rounded(self.remaining[1])

    @property
    def m(self):
        return rounded(self.remaining[2])

    def rank(self,weighted=False):
        ids=np.flatnonzero(self.closed)
        z,m=self.z,self.m
        _,aa,mm=self.data.coeff[:,:,ids]
        per=mm/(z+m)[:,None]+aa/z[:,None]
        if weighted:
            per*=(m/(z+m)+self.a/z)[:,None]
        self.ledger['coeff_read']+=24*len(ids)
        self.ledger['sort']+=self.data.p+16*len(ids)
        self.rankings+=1
        return ids[np.argsort(-per.max(0),kind='stable')]

    def expand(self,ids):
        d=self.data
        assert len(ids)>0 and len(ids)==len(np.unique(ids)) and self.closed[ids].all()
        rows=int(d.c[ids].sum())
        self.ledger['tail']+=int(d.cache.split.low_bytes[ids].sum())
        self.ledger['bases']+=128*len(ids)
        self.ledger['values']+=256*rows
        self.ledger['tape_read']+=12*rows+48*len(ids)
        self.ledger['coeff_read']+=24*len(ids)
        self.ledger['index']+=5*len(ids)
        self.batches+=1
        self.closed[ids]=False
        self.remaining-=exact_sum(d.coeff[:,:,ids])
        self.opened+=exact_sum(d.mass[:,:,ids])
        self.num+=d.nums[ids].sum(0)

    def bounds(self):
        al,ah,mh=self.remaining
        zl=al+self.opened[0]
        zh=ah+self.opened[1]
        # CPython int/int division directly rounds exact rational endpoints.
        frac=up(np.array(mh/(zl+mh),dtype=float))
        dist=up(np.array(ah/zl,dtype=float))
        risk=up(2.*up(frac+dist))
        return rounded(zl,down), rounded(zh,up), risk

    def can_stop(self):
        return bool(np.all(self.bounds()[2]<=down(.045)))

    def candidate(self):
        """Issue an actual BF16 vector, covering every nominal weight discrepancy."""
        d=self.data
        ids=np.flatnonzero(self.closed)
        self.ledger['centers']+=520*len(ids)
        self.ledger['coeff_read']+=12*len(ids)
        self.ledger['index']+=d.p
        self.candidates+=1
        zl,zh,risk=self.bounds()
        a=d.coeff[1][:,ids]
        nominal=rounded(self.opened[0]+self.remaining[1])
        num=self.num+a@d.cache.vcenter[ids]
        mean_error=positive_sum_bounds(up(a*d.cache.verr[ids]))[1]
        cap=up(d.vhi+d.cache.verr[ids].max(initial=0.))
        b=bound_retained(num,nominal,zl,zh,cap,*reduction_slack(d.N+4*d.p+8,d.p,D))
        y=round_bf16(b.output)
        reserve=up(up(up(b.residual_upper+mean_error)/zl)+distance_upper(b.output,y))
        bound=up(up(up(risk*d.vhi)+reserve)/d.vlo)
        actual=np.linalg.norm(y-d.dense,axis=1)/d.vlo
        assert np.all(actual<=bound+1.e-12)
        if d.reference is not None:
            audit=reference_error_bounds(y,d.reference)[1]
            assert np.all(audit<=bound)
        return y,bound,actual

    def report(self,y,bound,actual):
        assert np.all(bound<=down(.05))
        opened=int((~self.closed).sum())
        d=self.data
        # Exact accumulator width 272 B as in the source fixed-order reader.
        totals=HEADS*(5*272+8*D)
        return dict(opened=opened,rows=int(d.c[~self.closed].sum()),
                    bytes=sum(self.ledger.values()),ledger=self.ledger,
                    state=d.directory+totals+24*d.p+12*d.n+48*d.p+25*d.p,
                    totals=totals,spill_each_batch=2*totals*self.batches,
                    rankings=self.rankings,batches=self.batches,candidates=self.candidates,
                    output_sha256=hashlib.sha256(y.astype('<f4').tobytes()).hexdigest(),
                    mask=np.packbits(self.closed).tobytes().hex(),
                    bounds=bound.tolist(),actual=actual.tolist())
