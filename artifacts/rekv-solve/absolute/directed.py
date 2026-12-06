"""Split BF16 keys, project compact high parts, and expose low parts only on expansion.

CPU replay charges logical transfers. Offline verification materializes all actions
and enforces the information restriction in Reader. No timings are inferred.
"""
import argparse
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import (
    distance_upper, down, exp_bounds, norm_bounds, positive_sum_bounds, scores, sum_bounds, up,
)
from kv_cert_reference import dense_reference_bounds, reference_error_bounds
from kv_refinekv_rescore import centroid, dense64, exact_sum, pages, rounded
from kv_region_tree import round_bf16
from replay_kv_decoder_certificates import bound_retained, reduction_slack
from replay_kv_refinekv_rescore import expand_bf16, panel, verified_layer

PAGE, D, HEADS = 32, 128, 6

def low(x):
    return np.maximum(0.,down(x))

def aligned(x):
    return ((x+127)//128)*128

def blocks(s,n):
    return pages(s.T,n).transpose(2,0,1)

def counts(n):
    return np.minimum(PAGE,n-np.arange(0,n,PAGE))

def layout(base):
    cost=(2*base[:,:,None].astype(int)+np.arange(5)).reshape(len(base),-1)
    inverse=cost.argsort(1,kind='stable').argsort(1)
    return (inverse.reshape(-1,128,5)<384).sum(2)

def residual_tables():
    # In units of 2^(base-134), seven contiguous normal BF16 exponents.
    out=np.zeros((6,128),dtype=np.int16)
    inv=np.full((6,2048),-1,dtype=np.int16)
    for b in range(6):
        r=np.arange(-(1<<b)//2,(1<<b)//2) if b else np.array([0])
        table=np.unique(r[:,None]*(1<<np.arange(7))[None,:])
        assert len(table)==(1<<(b+2) if b else 1)
        inv[b,table+1024]=np.arange(len(table))
        out[b,:len(table)]=table
    return out,inv

TABLE, INVERSE=residual_tables()

@dataclass
class Split:
    base:np.ndarray
    high:np.ndarray
    escaped:np.ndarray
    residual:np.ndarray
    residual_sum:np.ndarray
    prefix_bytes:np.ndarray
    low_bytes:np.ndarray

    def settings(self):
        n=len(self.high)
        start=self.base.astype(int).repeat(PAGE,0)[:n]
        width=layout(self.base).repeat(PAGE,0)[:n]
        return start,width

    def peek(self):
        # 3 exponent bits (code 7 is escape), 1 sign, and 7-b top mantissa bits.
        base,b=self.settings()
        i=self.high >> (8-b)
        sign=(self.high >> (7-b)) & 1
        top=(self.high & ((1<<(7-b))-1)) << b
        half=(1<<b)//2
        ulp=np.ldexp((i!=7).astype(float),base+i-134)
        part=np.where(sign!=0,-(128+top+half)+(b>0),128+top+half)*ulp
        part[i==7]=expand_bf16(self.escaped)
        return part,-half*ulp,np.maximum(half-1,0)*ulp

    def reveal(self):
        base,b=self.settings()
        return np.ldexp(TABLE[b,self.residual].astype(float),base-134)

def seal(word):
    n=len(word)
    c=counts(n)
    exponent=((word>>7)&255).astype(np.int16)
    assert np.all(exponent<255)
    by_page=pages(exponent,n,0)
    peak=by_page.max(1)
    # Prefer the high seven bins, moving the window only for strictly fewer escapes.
    base=np.maximum(1,peak-6)
    best_hits=np.zeros_like(peak)
    for shift in range(4):
        candidate=np.maximum(1,peak-6-shift)
        hits=((by_page>=candidate[:,None,:]) & (by_page<=candidate[:,None,:]+6)).sum(1)
        better=hits>best_hits
        base[better]=candidate[better]
        best_hits=np.maximum(best_hits,hits)
    widths=layout(base)
    b=widths.repeat(PAGE,0)[:n]
    step=exponent-base.repeat(PAGE,0)[:n]
    esc=(step<0)|(step>6)
    step[esc]=7
    sign=word>>15
    mant=word&127
    half=(1<<b)//2
    r=mant & ((1<<b)-1)
    delta=np.where((b==0)|esc,0,np.where(sign==0,r-half,half-1-r))*(1<<step)
    code=INVERSE[b,delta+1024]
    assert np.all(code>=0) and np.all(code<np.where(b==0,1,1<<(b+2)))
    sums=pages(delta,n).sum(1)
    assert np.all(sums>=-32768) and np.all(sums<=32767)
    top=(step<<(8-b))|(sign<<(7-b))|(mant>>b)
    assert np.all(top<1<<(11-b))
    escape_count=pages(esc,n).sum((1,2))
    prefix=128+aligned(128*c+2*escape_count)
    tail=aligned((c*(384+2*(widths>0).sum(1))+7)//8)
    return Split(base.astype('u1'), top.astype('u2'),word[esc].copy(),
                 code.astype('u1'),sums.astype('i2'),prefix,tail)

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

class Cache:
    def __init__(self,kw,vw,n):
        self.n=n
        self.words=kw
        self.keys,self.values=expand_bf16(kw),expand_bf16(vw)
        self.split=seal(kw[:n])
        self.high,self.rlo,self.rhi=self.split.peek()
        self.delta=self.split.reveal()
        # Check every original K word including the sign of an escaped zero.
        original=np.where(self.delta==0,self.high,self.high+self.delta)
        assert np.array_equal(original.view('u8'),self.keys[:n].view('u8'))
        assert np.all(self.rlo<=self.delta) and np.all(self.delta<=self.rhi)
        self.sum_delta=np.ldexp(self.split.residual_sum.astype(float), self.split.base.astype(int)-134)
        assert np.array_equal(self.sum_delta,pages(self.delta,n).sum(1))
        self.c=counts(n)
        self.p=len(self.c)
        self.vcenter,self.verr=centroid(pages(self.values,n),self.c)
        vl,vh=norm_bounds(self.values[:n])
        self.scale=vl.max(),vh.max()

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

def run(d,mode):
    r=Reader(d)
    order=r.rank()
    used=opened=0
    for j in range(33):
        if r.can_stop():
            result=r.candidate()
            if np.all(result[1]<=down(.05)):
                return r.report(*result)
        if j==32:
            break
        if mode!='fixed' and j==16:
            order=r.rank(weighted=(mode=='weighted'))
            used=0
        target=d.p-d.p*(31-j)//32
        if target>opened:
            count=target-opened
            r.expand(order[used:used+count])
            used+=count
            opened=target
    raise ArithmeticError('precision fallback required')

def heldout(path):
    payload=(path/'manifest.json').read_bytes()
    digest=hashlib.sha256(payload).hexdigest()
    assert digest=='e173a00b32ecb06ee1ed2ec8e3e0b67b62d651ec90a8e4edfe2918fdf5d2ffff'
    for meta in json.loads(payload)['prompts']:
        meta['length']=meta['rows']
        yield None,None,None,path/meta['id'],meta,0,None,range(4),[(0,0)],digest

def groups(args):
    cases=heldout(args.heldout) if getattr(args,'heldout',None) else panel(args)
    for _,_,_,folder,meta,layer,_,slots,audits,digest in cases:
        if args.early and ('5956' in meta['id'] or 'seed-13' in meta['id']):
            continue
        n=meta['prefill_length']
        name=f'layer_{layer:02d}.npz'
        with verified_layer(folder/name,meta['layer_file_sha256']) as z:
            q,k,v,pos=(z[key] for key in ('q','k','v','query_positions'))
        assert pos.tolist()==meta['query_positions'] and q.shape==(len(pos),12,128)
        assert k.shape==v.shape==(meta['length'],2,128) and all(x.dtype==np.uint16 for x in (q,k,v))
        for g in range(2):
            cache=Cache(k[:,g],v[:,g],n)
            for j in slots[:1] if args.early else slots:
                p=int(pos[j])
                query=expand_bf16(q[j,6*g:6*g+6])
                d=Group(cache,query,p+1,args.audit and (j,g) in audits)
                identity=dict(id=[meta['id'],layer,g,p],manifest=digest,layer=meta['layer_file_sha256'][name])
                yield identity,d

def report(rows):
    for split in ('pg19','ruler',''):
        subset=[s for s in rows if s['id'][0].startswith(split)]
        if not subset:
            continue
        for tag in subset[0]['methods']:
            packed=np.array([s['packed'] for s in subset])
            dense=np.array([s['bf16'] for s in subset])
            base=np.array([s['methods']['fixed']['bytes'] for s in subset])
            method=[s['methods'][tag] for s in subset]
            bill=np.array([m['bytes'] for m in method])
            def stats(x):
                return [round(float(v),5) for v in (np.mean(x),np.median(x),np.quantile(x,.95,method='inverted_cdf'))]
            print(json.dumps(dict(split=split,mode=tag,N=len(subset),packed=stats(100.*bill/packed),
                   bf16=stats(100.*bill/dense),paired_pp=float((100.*(base-bill)/packed).mean()),
                   paired_bytes=float((base-bill).mean()),wins=int((base>bill).sum()),losses=int((base<bill).sum()),
                   below_packed=int((packed>bill).sum()),audit=sum(s['audit'] for s in subset),
                   max_bound=max(max(m['bounds']) for m in method),
                   max_error=max(max(m['actual']) for m in method),
                   retries=sum(m['candidates']-1 for m in method))))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fresh',type=Path)
    p.add_argument('--heldout',type=Path)
    p.add_argument('--artifacts',type=Path,default=Path('artifacts'))
    p.add_argument('--report',type=Path)
    p.add_argument('--audit',action='store_true')
    p.add_argument('--early',action='store_true')
    p.set_defaults(panel='fresh',limit_streams=None)
    args=p.parse_args()
    if args.report:
        with open(args.report) as f: report(list(map(json.loads,f)))
        return
    for ident,d in groups(args):
        methods={mode:run(d,mode) for mode in ('fixed','pure','weighted')}
        print(json.dumps(dict(**ident,bf16=d.bf16,packed=d.packed,sidecar=d.sidecar,n=d.n,pages=d.p,
                              gain_ratio=d.ratio,audit=d.reference is not None,methods=methods),allow_nan=False),flush=True)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('verification requires assertions')
    main()
