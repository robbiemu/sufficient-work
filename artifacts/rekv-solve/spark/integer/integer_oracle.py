"""CPU oracle for sealed 128-row tile-affine ReKV with signed integer dots.

Usage: python3 -B integer_oracle.py DIRECTORY [--bits 9 10] [--audit]
Import dependencies are the grouped reader and directed interval module.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

import fused_guard_fast as common
from kv_cert_intervals import up, down, norm_bounds, exp_bounds

F = np.float32
W = 32512
S = F(common.SCALE)
ES = F(common.LOG2_E)
PASS = F(common.lower32(.05))
L = F(1+2.**-11)
RF = F(1+2.**-14)
C = F(1+2.**-9)
RET = F(2.**-8*(1+2.**-7))
Partials = common.Partials


def validate(x,power=55):
    if not np.all(np.isfinite(x) & (abs(x) <= 2.**16) & (x*2.**power == np.rint(x*2.**power))):
        raise ValueError('outside finite magnitude/lattice restrictions')


def codec(x, bits):
    half = 1 << (bits-1)
    lo, hi = x.min(1), x.max(1)
    mu = common.round_bf16((lo+hi)*.5 + (hi-lo)*(.5/(2*half-1)))
    scale = common.round_bf16(np.maximum((mu-lo)/half, (hi-mu)/(half-1)))
    # Snap very small header words to the admitted dyadic grid.
    mu, scale = (np.rint(t*2.**34)*2.**-34 for t in (mu, scale))
    validate(mu,34)
    validate(scale,34)
    if np.any(half*scale > 2.**17):
        raise ValueError('outside slope domain')
    code = np.clip(np.rint((x-mu[:,None,:])/np.where(scale,scale,1)[:,None,:]),
                   -half, half-1).astype(np.int16)
    exact = mu[:,None,:]+scale[:,None,:]*code
    return mu, scale, code, exact


def geom(x):
    pages = x.reshape(-1,32,128)
    return common.row_norm_upper(pages), common.spectral_upper(pages)


class Capture:
    def __init__(self, path, bits=10, panel=None):
        self.path = Path(path)
        if panel is None:
            with np.load(path, allow_pickle=False) as d:
                self.q, self.k, self.v = [np.ascontiguousarray(d[key]) for key in ('q','k','v')]
                self.sealed = int(d['sealed'].item())
            self.digest = sha256(self.path.read_bytes()).hexdigest()
        else:
            self.q,self.k,self.v,self.sealed,self.digest=panel
        self.rows, self.bits = len(self.k), bits
        if not (128 <= self.sealed <= self.rows <= 65536 and bits in (8,9,10)
                and self.q.shape == (6,128) and self.k.shape == self.v.shape == (self.rows,128)
                and all(x.dtype==np.uint16 for x in (self.q,self.k,self.v))):
            raise ValueError('unsupported shape, dtype or sealed length')
        self.q64, self.k64, self.v64 = [common.widen(x) for x in (self.q,self.k,self.v)]
        for x in (self.q64,self.k64,self.v64):
            validate(x)
        self.tile_rows, self.pages_per_tile = 128, 4
        self.tiles = (self.rows+127)//128
        self.sealed_tiles = P = self.sealed//128
        self.total_pages, self.pages, self.end = self.tiles*4, P*4, P*128
        k, v = [np.pad(x,((0,self.tiles*128-self.rows),(0,0))).reshape(-1,128,128)
                for x in (self.k64,self.v64)]
        km, ks, kc, kp = codec(k[:P], bits)
        vm, vs, vc, vp = codec(v[:P], 16-bits)
        self.km, self.ks, self.vm, self.vs = map(common.bf16_words,(km,ks,vm,vs))
        self.radix = B = 1 << (bits-8)
        self.key_high = (kc//B).astype(np.int8)
        self.shared = (vc*B+(kc & (B-1))).astype(np.int8)
        assert np.array_equal(self.key_high.astype(np.int16)*B+(self.shared&(B-1)),kc)
        assert np.array_equal(self.shared//B,vc)
        ke = common.row_norm_upper(k.reshape(-1,32,128))
        kn = ke.copy()
        kn[:self.pages] = np.maximum(common.row_norm_upper(kp.reshape(-1,32,128)),
                                     np.repeat(norm_bounds(km)[1],4))
        vr, vo = geom(v)
        more = np.array([*geom(k[:P]-kp), *geom(v[:P]-vp), *geom(kc.astype(float))])
        more[:4] *= 1.+2.**-48
        more = np.pad(more,((0,0),(0,self.total_pages-self.pages)))
        self.metadata = common.upper32(np.stack([kn,ke,vr,vo,*more]))
        # Every page has at most 32 rows. Clamp the operator certificate
        # by the elementary sqrt(32)*M(X)<=8*M(X) alternative.
        for i in (3,5,7,9):
            self.metadata[i] = np.minimum(self.metadata[i],8.*self.metadata[i-1])
        if np.any(self.metadata > 2.**26):
            raise ValueError('unsupported geometry')
        self.vscale = float(common.lower32(norm_bounds(self.v64)[0].max()))
        self.uscale = float(common.upper32(max(vr.max(),common.row_norm_upper(vp).max())))
        cap = 1 << (15-bits)
        if self.uscale and (self.vscale < 2.**-34 or self.uscale > 2.**22 or
                np.any(up(norm_bounds(vm)[1]+cap*norm_bounds(vs)[1])>128*self.uscale)):
            raise ValueError('unsupported value scale')
        self.tol = float(common.upper32(up(.05*self.vscale))) if self.uscale else 0.

    def ledger(self):
        return dict(file=self.path.name, input_sha256=self.digest,
            rows=self.rows,sealed_input_rows=self.sealed,sealed_tiles=self.sealed_tiles,
            tiles=self.tiles,packed_pages=self.pages,pages_per_tile=4,key_bits=self.bits,
            value_bits=16-self.bits,raw_suffix_rows=self.rows-self.end,
            dense_kv_bytes=self.k.nbytes+self.v.nbytes,
            packed_payload_bytes=self.key_high.nbytes+self.shared.nbytes,
            affine_bytes=self.km.nbytes*4,seal_header_bytes=self.metadata.nbytes,
            raw_suffix_bytes=(self.rows-self.end)*512,partial_output_bytes=6*self.tiles*133*4,
            vmax_lower=self.vscale,proxy_and_exact_value_row_norm_upper=self.uscale)


def norm(x, pad=2.**-110):
    return np.sqrt(np.sum(x*x,axis=-1)+F(pad))


def tree(x):
    while x.shape[-1] > 1:
        x = x[...,::2] + x[...,1::2]
    return x[...,0]


def fma(a,b,c):
    return common.fma_f32(np.asarray(c,dtype=float),np.asarray(a,dtype=float)*b)


def split(x):
    high = (x+128)//256
    low = x-256*high
    assert np.all((-128<=low)&(low<=127)&(-128<=high)&(high<=127))
    return high.astype(np.int8),low.astype(np.int8)


def intdot(x,y):
    """Signed int8 planes, using exact FP64 integer sums for quick CPU comparison."""
    hi,lo = split(x)
    a = np.concatenate([hi,lo],axis=0).transpose(1,0,2).astype(float)
    d = (a@y.astype(float)).transpose(1,0,2).astype(np.int32)
    return 256*d[:6]+d[6:]


def zoom(x,hi,check=False):
    u = np.clip(np.exp2(((x-hi)*ES).astype(float)).astype(F),0.,1.)
    if check:
        dx = x.astype(float)-hi.astype(float)
        take = dx > -81
        l,h = exp_bounds(down(dx[take]),up(dx[take]))
        b = u[take].astype(float)
        delta = np.maximum(up(h-b),up(b-l))
        assert np.all(delta<=down(2.**-15*b+2.**-110))
        assert np.all(u[~take]<2.**-111)
    return u


def guard(g,qf,rf,b,e,raw):
    kn,ke,vr,vo,rk,sk,rv,sv,rc,sc = g
    if raw:
        kn,rk,sk,rv,sv,rc,sc = ke,F(0),F(0),F(0),F(0),F(0),F(0)
    qf = qf[:,None,None]
    rf = rf[:,:,None]
    sr = F(2.**-20)*qf*kn
    d = RF*(qf*rk + rf*rc + sr + F(2.**-80))
    D = RF*(qf*sk + rf*sc + F(32**.5)*sr + F(2.**-80))
    h = np.minimum(d,1.)
    f = 1.+h*(.5+.25*h)
    H = h*f
    b,e = [a.reshape(6,-1,4,32) for a in (b,e)]
    m,r,p = b.sum(3),norm(b,2.**-119),b.max(3)
    E = (1.+H)*(F(1.+2.**-13)*abs(b-e).sum(3)+F(2.**-13)*m+F(2.**-65))
    B = np.minimum(m*H,r*f*D)
    AV = np.minimum(m*rv,r*sv)
    AK = np.minimum(np.minimum(B*vr,vo*H*r),vo*f*p*D)
    def fold(x):
        return np.where(d>1.,np.inf,L*(x+F(2.**-55))).sum(2)
    return fold(AV+AK+E*vr),fold(B+E)


def compressed(a, check=False):
    q = a.q64.astype(F)
    km,ks,vm,vs = [common.widen(w).astype(F)[None,:,:] for w in (a.km,a.ks,a.vm,a.vs)]
    slope = q[:,None,:]*ks
    scale = np.maximum(abs(slope).max(2,keepdims=True)*F(1./W),F(2.**-80))
    I = np.clip(np.rint(slope/scale),-W,W).astype(np.int32)
    residual = fma(-scale,I.astype(F),slope)
    qf,rf = [RF*norm(x)*S for x in (q,residual)]
    bias = tree(q[:,None,:]*km)
    lo = a.shared & (a.radix-1)
    dot = a.radix*intdot(I,a.key_high.transpose(0,2,1))
    if a.radix>1:
        dot += intdot(I,lo.transpose(0,2,1))
    score = fma(scale,dot.astype(F),bias[:,:,None])*S
    mx = score.max(2)
    e = zoom(score,mx[:,:,None],check)*F(W)
    b = np.clip(np.rint(e),0,W)
    z = b.sum(2)
    d = intdot(b.astype(np.int32),a.shared//a.radix)
    num = fma(d.astype(F),vs,z[:,:,None]*vm)
    g = a.metadata[:,:a.pages].reshape(10,-1,4)
    aa,bb = guard(g,qf,rf,b,e,False)
    # A no-read simulation of a raw tile. Keep its current statistic and
    # bound its arithmetic as if its weights were the unquantized proxy.
    fa,fb = guard(g,qf,rf,e,e,True)
    return Partials(mx,z,num,L*norm(num),aa,bb), (fa,fb)


def raw(a,t,check=False):
    start = 128*t
    rows = min(a.rows-start,128)
    q = a.q64.astype(F)
    k,v = [np.pad(x[start:start+rows].astype(F),((0,128-rows),(0,0)))
           for x in (a.k64,a.v64)]
    score = tree(q[:,None,:]*k[None,:,:])*S
    score[:,rows:] = -np.inf
    mx = score.max(1)
    b = F(W)*zoom(score,mx[:,None],check)
    num = (b[:,:,None]*v[None,:,:]).sum(axis=1)
    qf = RF*norm(q)*S
    g = a.metadata[:,t*4:(t+1)*4].reshape(10,1,4)
    aa,bb = guard(g,qf,np.zeros((6,1),F),b[:,None,:],b[:,None,:],True)
    return Partials(mx,b.sum(1),num,L*norm(num),aa[:,0],bb[:,0])


def initial(a,check=False):
    p,predicted = compressed(a,check)
    for t in range(a.sealed_tiles,a.tiles):
        r = raw(a,t,check)
        p = Partials(*(np.concatenate((x,y[:,None]),1) for x,y in zip(p,r)))
    return p,predicted


def summary(a,p,check=False):
    w = zoom(p.mx,p.mx.max(1,keepdims=True),check)
    z = (w*p.z).sum(1)
    n = (w[:,:,None]*p.n).sum(1)
    L1 = C*(w*p.n_norm).sum(1)
    c = F(1.+2.**-7)*L1/z + F(a.tol)
    aa,bb = (C*(w*np.where(np.isfinite(x),x,F(0))).sum(1) for x in (p.aa,p.bb))
    A = aa+F(2.**-10)*F(a.uscale)*z+RET*L1+F(2.**-87)
    B = bb+F(2.**-10)*z+F(2.**-95)
    if a.uscale:
        pressure = L*((A+c*B)/(F(a.vscale)*z))
        pressure = np.where(np.all(np.isfinite(p.aa)&np.isfinite(p.bb),1),pressure,F(1.e30))
    else:
        pressure = np.zeros(6,F)
    y = common.round_bf16(n/z[:,None])
    return y,pressure,w,z,c


MODES = ('feedback','mass','frozen','delete','forecast','reserve','pilot',
         'feedback_gain','gain','pilot_gain')

def priority(a,p,current,mode,forecast):
    _,pr,w,z,c = current
    if mode=='mass':
        return (w*p.z/z[:,None]).max(0)[:a.sealed_tiles]
    cutoff = PASS-F(.001) if mode=='reserve' else PASS
    active = pr>cutoff
    if not np.any(active):
        active[np.argmax(pr)]=True
    valid = np.isfinite(p.aa)&np.isfinite(p.bb)
    val = np.where(valid,p.aa,0.)+c[:,None]*np.where(valid,p.bb,0.)
    if mode.endswith('gain'):
        val[:,:a.sealed_tiles] -= forecast[0]+c[:,None]*forecast[1]
    val = np.where(valid,w*val/z[:,None],F(1.e30))
    if mode.endswith('gain'):
        cap = np.maximum(pr-cutoff,F(.0001))*F(a.vscale)
        gain = np.minimum(np.maximum(val,0.),cap[:,None])[active].sum(0)
        # Break exact ties on the uncapped priority.
        index = np.lexsort((np.arange(a.sealed_tiles),
                            -val[active].max(0)[:a.sealed_tiles],-gain[:a.sealed_tiles]))
        return -np.argsort(index).astype(float)
    return val[active].max(0)[:a.sealed_tiles]


def copy(p):
    return Partials(*(x.copy() for x in p))


def compare(a,steps=16,audit=False,checks=True):
    start,fc = initial(a,checks)
    state = summary(a,start,checks)
    ys = {}
    store = {}
    check_zoom = set()
    def finish(y,pr,picks,path,virtual):
        h = sha256(common.bf16_words(y).astype('<u2').tobytes()).hexdigest()
        ys[h]=y
        return dict(opened=picks,exact_bytes=65536*len(picks),
                    pass_all=bool(np.all(pr<=PASS)),max_pressure=float(max(pr)),
                    after_read=path,predicted_max_pressure=virtual,sha256_output=h)
    def arm(mode):
        p,sim = copy(start),copy(start)
        st = simstate = state
        picks,path,virtual=[],[],[]
        fixed = priority(a,p,st,mode,fc)
        for i in range(min(a.sealed_tiles,steps)):
            if np.all(st[1]<=PASS):
                break
            if mode in ('frozen','mass'):
                rank=fixed.copy()
            elif mode.startswith('feedback'):
                rank=priority(a,p,st,mode,fc)
            else:
                rank=priority(a,sim,simstate,mode,fc)
            rank[picks]=-np.inf
            best=int(rank.argmax())
            picks.append(best)
            # The shared memo is offline only. All arms pay for their own reads.
            if best not in store:
                store[best]=raw(a,best,checks)
            for x,y in zip(p,store[best]):
                x[:,best]=y
            key=tuple(sorted(picks))
            st=summary(a,p,checks and key not in check_zoom)
            check_zoom.add(key)
            path.append(float(max(st[1])))
            if mode in ('frozen','mass','feedback','feedback_gain'):
                continue
            if i==0 and mode.startswith('pilot'):
                sim=copy(p)
            else:
                sim.aa[:,best]=0. if mode=='delete' else fc[0][:,best]
                sim.bb[:,best]=0. if mode=='delete' else fc[1][:,best]
            simstate=summary(a,sim)
            virtual.append(float(max(simstate[1])))
        return finish(st[0],st[1],picks,path,virtual)
    before=finish(state[0],state[1],[],[],[])
    arms={m:arm(m) for m in MODES}
    if audit:
        upper = audit(ys) if callable(audit) else common.strict_audit(a,ys)
        for x in [before,*arms.values()]:
            b=upper[x['sha256_output']]
            if x['pass_all']:
                assert max(b)<=x['max_pressure'] and max(b)<=.05
            x['directed_dense_max_error']=max(b)
    return dict(**a.ledger(),max_steps=steps,initial=before,arms=arms)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('source',type=Path)
    ap.add_argument('--bits',type=int,choices=(8,9,10),nargs='+',default=[9,10])
    ap.add_argument('--steps',type=int,default=16)
    ap.add_argument('--audit',action='store_true')
    args=ap.parse_args()
    for p in sorted(args.source.glob('*.npz')) if args.source.is_dir() else [args.source]:
        for kb in args.bits:
            result=compare(Capture(p,kb),args.steps,args.audit)
            print(json.dumps(result,allow_nan=False),flush=True)

if __name__=='__main__':
    main()
