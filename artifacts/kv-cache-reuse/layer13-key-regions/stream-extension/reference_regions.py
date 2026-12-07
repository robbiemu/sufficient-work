"""Paid synopsis, whole packed K records, and the original centered V fields."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import zlib

import numpy as np

TILE, DIM, HEADS = 128, 128, 6
CODE_ERROR = .02
REGION_BUDGET = .015


def align(n):
    return (int(n) + 127) // 128 * 128


def widths_for(first, q0, avg, adaptive=False):
    if not adaptive:
        return np.full(DIM, avg)
    spread = np.maximum(np.ptp(first, axis=0), 2.**-30)
    amplitude = np.max(np.abs(q0), axis=0)
    salience = spread * np.maximum(amplitude, max(amplitude) / 16)
    widths = np.full(DIM, 2)
    for _ in range(DIM*(avg-2)):
        score = np.where(widths < 12, np.ldexp(salience, -widths), -1)
        widths[np.argmax(score)] += 1
    return widths


def half_up(x):
    first = np.asarray(x, dtype="<f2")
    after = np.where(first.astype(float) < x, np.nextafter(first, np.float16(np.inf)), first)
    assert np.all(np.isfinite(after)) and np.all(after.astype(float) >= x)
    return after.astype("<f2")


@dataclass
class Synopsis:
    widths: np.ndarray
    stream: bytearray

    def __init__(self, widths):
        self.widths = np.asarray(widths, dtype=np.int64)
        self.active = np.arange(12)[None] < self.widths[:, None]
        self.code_bytes = TILE*int(self.widths.sum())//8
        self.record_bytes = align(self.code_bytes + 2*DIM + DIM + 2*2*TILE)
        self.header = (b"KPROXY01" + np.asarray(self.widths, dtype="u1").tobytes()).ljust(256,b"\0")
        self.stream = bytearray()

    @property
    def size(self):
        return len(self.header) + len(self.stream)

    def encode(self, K):
        import hybrid_engine as e
        low = K.min(0)
        delta = np.maximum(K.max(0)-low, 2.**-30)
        max_code = (1<<self.widths)-1
        exp = np.ceil(np.log2(delta/max_code)).astype(int)
        assert np.all((exp >= -128) & (exp <= 127))
        step = np.exp2(exp)
        code = np.clip(np.rint((K-low[None])/step[None]), 0, max_code[None]).astype(np.int16)
        point = low[None] + np.ldexp(code.astype(float), exp[None])
        abs_error = np.where(K==point, 0., e.ci.up(np.abs(K-point)))
        cap = half_up(e.nrm(abs_error))
        weighted_cap = half_up(e.nrm(e.ci.up(np.ldexp(abs_error, -exp[None]))))
        bits = ((code[:,:,None] >> np.arange(12)[None,None,:]) & 1)[:,self.active]
        payload = np.packbits(bits,axis=1,bitorder="little").tobytes()
        body = (e.words(low).tobytes() + exp.astype("i1").tobytes()
                + cap.tobytes() + weighted_cap.tobytes() + payload)
        return body.ljust(self.record_bytes, b"\0"), point, cap, weighted_cap

    def append(self, keys):
        for K in keys.reshape(-1,TILE,DIM):
            body, point, cap, weighted_cap = self.encode(K)
            at = len(self.stream)//self.record_bytes
            self.stream.extend(body)
            check = self.decode(at)
            assert np.array_equal(point,check[0]) and np.array_equal(cap,check[2])
            assert np.array_equal(weighted_cap,check[3])

    def decode(self, tile):
        import hybrid_engine as e
        at = tile*self.record_bytes
        low = e.decode(np.frombuffer(self.stream,"<u2",DIM,at))
        exp = np.frombuffer(self.stream,"i1",DIM,at+2*DIM).astype(int)
        cap = np.frombuffer(self.stream,"<f2",TILE,at+3*DIM).astype(float)
        wcap = np.frombuffer(self.stream,"<f2",TILE,at+3*DIM+2*TILE).astype(float)
        payload = np.frombuffer(self.stream,"u1",self.code_bytes,at+3*DIM+4*TILE)
        data = np.unpackbits(payload.reshape(TILE,-1),axis=1,bitorder="little")
        planes = np.zeros((TILE,DIM,12),dtype=np.int16)
        planes[:,self.active] = data
        code = np.bitwise_or.reduce(planes << np.arange(12)[None,None,:],axis=2)
        return low[None] + np.ldexp(code.astype(float), exp[None]), exp, cap, wcap


def weights(e, lo, hi, shift):
    return e.ci.exp_bounds(e.ci.down(lo-shift[:,None]),e.ci.up(hi-shift[:,None]))


def mass_fields(e, lw, uw, mid, energy):
    ci, prod = e.ci, e.prod
    L = ci.positive_sum_bounds(lw)[0]
    U = e.ps(uw)
    M = mid.sum(axis=2)
    qlo = ci.positive_sum_bounds(np.maximum(0.,ci.down(lw*energy[None])))[0]
    # The Euclidean norm of the true centered weight vector is at most the norm
    # around any real constant. The arbitrary finite midpoint mean serves as it.
    pivot = M[:,:,None]/TILE
    dev = np.maximum(ci.up(uw-pivot),ci.up(pivot-lw))
    rho = e.nrm(dev)
    return L, M, U, qlo, rho


def proposal(q, synopsis, shift, energy, tail_scale, tail_z, tail_q, tail_out, center, sigma, gamma, candidates):
    import hybrid_engine as e
    ci, prod = e.ci, e.prod
    pages = len(energy)
    arrays = np.zeros((5,HEADS,pages),dtype=float)
    _, inv = ci._inverse_sqrt_bounds(DIM)
    qnorm = e.nrm(q)
    for at in candidates:
        point, exp, raw, scaled = synopsis.decode(at)
        pla, pha = ci.scores(q,point)
        weight_q = ci.up(np.ldexp(np.abs(q),exp[None]))
        ubox = prod(qnorm[:,None],raw[None])
        sbox = prod(e.nrm(weight_q)[:,None],scaled[None])
        gap = prod(np.minimum(ubox,sbox),inv)
        lw, uw = weights(e,ci.down(pla-gap),ci.up(pha+gap),shift)
        mid = .5*lw+.5*uw
        arrays[:,:,at] = np.stack(mass_fields(e,lw[:,None],uw[:,None],mid[:,None],energy[at:at+1]))[:,:,0]
    L,M,U,Q,R = arrays
    rmass = np.maximum(ci.up(U-M),ci.up(M-L))
    scale_z = ci.down(tail_z+ci.positive_sum_bounds(L)[0])
    scale_q = ci.down(tail_q+ci.positive_sum_bounds(Q)[0])
    scale = np.maximum(tail_scale,np.maximum(0.,ci.down(e.rootlo(scale_z)*e.rootlo(scale_q))))
    dist = ci.distance_upper(center[None],tail_out[:,None])
    err = e.add(e.add(prod(R,sigma[None]),prod(U,gamma[None])),prod(rmass,dist))
    # A priority heuristic. The final certificate checks the emitted vector.
    rank = (err/scale[:,None]).max(0)
    order = candidates[np.argsort(rank[candidates],kind="stable")]
    accepted = np.all(np.cumsum(err[:,order],axis=1) <= REGION_BUDGET*scale[:,None],axis=0)
    closed = np.zeros(pages,dtype=bool)
    closed[order[accepted]]=True
    return arrays, closed


def packed_spool(code):
    lengths = []
    for tile in code.transpose(1,0,2):
        payload = tile.astype("<i2",copy=False).view("u1").reshape(-1,2).T.tobytes()
        encoded = zlib.compress(payload,level=1)
        assert zlib.decompress(encoded) == payload
        lengths.append(align(min(len(payload),len(encoded)+2)))
    return np.asarray(lengths,dtype=np.int64)


def run(q, tail_k, tail_v, fields, vmax, synopsis, key_store, coded_v, widths, route_order=None, route_fraction=1.):
    import check_mass_formats as fmt
    import coded_projection as cp
    import hybrid_engine as e

    ci, prod, add, ps = e.ci, e.prod, e.add, e.ps
    cwords, gamma_raw, sigma_raw, energy_raw = fields
    center,sigma,gamma,energy=e.decode(cwords),sigma_raw.astype(float),gamma_raw.astype(float),energy_raw.astype(float)
    pages, pool = len(center),len(center)*TILE
    n = pool + len(tail_k)
    tau_l,tau_u=ci.scores(q,tail_k)
    shift=tau_u.max(1)
    tail_lo,tail_hi=weights(e,tau_l,tau_u,shift)
    tail_z=ci.positive_sum_bounds(tail_lo)[0]
    low,high=ci.norm_bounds(tail_v)
    vmax=max(vmax,float(high.max()))
    tail_q=ci.positive_sum_bounds(np.maximum(0.,ci.down(tail_lo*ci.down(low*low)[None])))[0]
    tail_scale=np.maximum(0.,ci.down(e.rootlo(tail_z)*e.rootlo(tail_q)))
    tail_out=(tail_lo @ tail_v)/tail_lo.sum(1)[:,None]

    if route_order is None:
        candidates=np.arange(pages)
    else:
        assert np.array_equal(np.sort(route_order),np.arange(pages))
        candidates=route_order[:int(np.ceil(route_fraction*pages))]
    board, closed=proposal(q,synopsis,shift,energy,tail_scale,tail_z,tail_q,tail_out,center,sigma,gamma,candidates)
    opened=~closed
    L,M,U,Q,R=board
    directory=fmt.DeflateReader(key_store)
    records=np.diff(directory.entries.astype(np.uint64)>>np.uint64(16)).astype(np.int64)
    ask = {
        "key_read": directory.fixed+int(records[opened].sum())+256*len(tail_k),
        "synopsis_read": len(synopsis.header)+len(candidates)*synopsis.record_bytes,
        "router_order": 2*align(2*pages) if route_order is not None else 0,
        "static_read": align(256*pages)+2*align(4*pages)+align(4*pool)+128,
        "regional_aggregates": 3*align(HEADS*5*8*pages),
        "regional_priority_and_mask": 2*align(2*pages)+2*align((pages+7)//8),
        "spool_directory": 2*align(8*(int(opened.sum())+1)),
        "histogram":2*align(HEADS*257*8),
        "tile_priority":2*align(2*int(opened.sum())),
        "exponents":2*align(2*HEADS*int(opened.sum())),
        "spectral_reread":align(4*pages),
        "center_reread":2*align(256*pages),
    }
    keys = []
    for index in np.flatnonzero(opened):
        high, sizes=directory.peek(index)
        actual=directory.reveal(index,high,sizes,fmt.packed.REGIONS)
        keys.append(e.decode(actual))
        del high,sizes,actual
    assert directory.fixed+directory.prefix+directory.suffix+directory.raw+256*len(tail_k)==ask["key_read"]
    del directory
    k=np.concatenate(keys) if keys else np.empty((0,DIM))
    op_lo,op_hi=weights(e,*ci.scores(q,k),shift) if len(k) else (np.empty((HEADS,0)),np.empty((HEADS,0)))
    op_lo,op_hi=op_lo.reshape(HEADS,-1,TILE),op_hi.reshape(HEADS,-1,TILE)
    active=int(opened.sum())
    if active:
        L[:,opened],M[:,opened],U[:,opened],Q[:,opened],_=mass_fields(e,op_lo,op_hi,op_lo,energy[opened])
    zlo=np.maximum(0.,ci.down(tail_z+ci.positive_sum_bounds(L)[0]))
    qlo=np.maximum(0.,ci.down(tail_q+ci.positive_sum_bounds(Q)[0]))
    scale=np.maximum(0.,ci.down(e.rootlo(zlo)*e.rootlo(qlo)))
    if np.any(scale<=0.) or not np.all(np.isfinite(board)):
        raise ArithmeticError("nonpositive regional scale or unrepresentable endpoints")
    assert np.all(M >= 0.)
    z=M.sum(1)+tail_lo.sum(1)
    num0=M@center+tail_lo@tail_v
    rmass=np.maximum(ci.up(U-M),ci.up(M-L))
    fixed_closed=ps(add(prod(sigma[None,closed],R[:,closed]),prod(gamma[None,closed],U[:,closed])))
    tail_gap=ps(np.maximum(0.,ci.up(tail_hi-tail_lo)))

    # The alpha, quantized residual, priority bins and paid-V correction are
    # the existing static scheme, applied only to records supplying exact K.
    alpha=M[:,opened,None]/TILE
    op_deviation=op_lo-alpha
    if active:
        exponent=np.maximum(-1074,np.frexp(np.max(np.abs(op_deviation),axis=2))[1]-15).astype("<i2")
        unit=np.ldexp(np.ones_like(exponent,dtype=float),exponent)
        code=np.clip(np.rint(op_deviation/unit[:,:,None]),-32767,32767).astype("<i2")
        quant=code.astype(float)*unit[:,:,None]
        err0=ci.up(ci.up(op_deviation)-quant)
        err1=ci.up(quant-ci.down(op_deviation))
        num_error=e.nrm(np.maximum(err0,err1))
        width_error=e.nrm(np.maximum(0.,ci.up(op_hi-op_lo)))
        fixed_open=ps(add(prod(sigma[None,opened],add(num_error,width_error)),prod(gamma[None,opened],M[:,opened])))
        spool=packed_spool(code)
    else:
        code=np.empty((HEADS,0,TILE),dtype="<i2")
        quant=np.empty_like(code,dtype=float)
        unit=np.empty((HEADS,0),dtype=float)
        fixed_open=np.zeros(HEADS)
        spool=np.empty(0,dtype=np.int64)
    ask["spool_write"]=int(spool.sum())

    region_hint=ps(prod(rmass,ci.distance_upper(center[None],tail_out[:,None])))
    tail_hint=prod(tail_gap,add(vmax,e.nrm(tail_out)))
    fixed_no_gap=add(fixed_open,fixed_closed)
    fixed_selection=add(add(fixed_no_gap,region_hint),tail_hint)
    seed=e.rootlo(np.maximum(0.,ci.down(tail_z*tail_q)))
    if active:
        keep,cut,_=e.opening_plan(code,unit,sigma[opened],scale,seed,fixed_selection)
    else:
        keep,cut=np.zeros((0,TILE),dtype=bool),0
    where=np.flatnonzero(opened)
    mask=np.zeros((pages,TILE),dtype=bool)
    mask[where]=keep
    ask["spool_read"]=int(spool[keep.any(1)].sum())
    ask["value_read"]=cp.bytes_for_mask(widths,mask.ravel())+256*len(tail_v)
    paid=coded_v[:pool][mask.ravel()]
    mapped=np.flatnonzero(mask.ravel())//TILE
    r=quant.reshape(HEADS,-1)[:,keep.ravel()]
    num=num0+r@(paid-center[mapped])
    x=num/z[:,None]

    unpaid=ps(prod(prod(e.nrm(np.where(keep[None],0,code).astype(float)),unit),sigma[None,opened]))
    gap_actual=ps(prod(rmass,ci.distance_upper(center[None],x[:,None])))
    tail_actual=prod(tail_gap,add(vmax,e.nrm(x)))
    # Each accumulation order uses at most 4n+4D+2048 binary64 operations
    # along a dependency chain. Apply their norm-l1 majorant and a floor for
    # underflow, then the same emitted-quotient residual as the static reader.
    cmax=float(e.nrm(center).max())
    xnorm=e.nrm(x)
    nominal_mass=add(ps(M),ps(tail_lo))
    abs_correction=ps(np.abs(r)) if r.shape[1] else np.zeros(HEADS)
    mag_n=add(prod(nominal_mass,max(vmax,cmax)),prod(abs_correction,add(vmax,cmax)))
    mag_z=prod(nominal_mass,xnorm)
    rnd=add(prod(ci._slack(4*n+4*DIM+2048),add(mag_n,mag_z)),
            prod(2.**-620,max(1.,vmax,cmax,float(xnorm.max()))))
    residual=e.rounded_residual(num,z,x)
    total=add(add(fixed_no_gap,unpaid),add(add(gap_actual,tail_actual),add(rnd,residual)))
    coded_bound=ci.up(total/scale)
    bound=add(CODE_ERROR,prod(ci.up(1+CODE_ERROR),coded_bound))
    closed_upper=ps(U[:,closed])
    open_lower=np.maximum(0.,ci.down(tail_z+ci.positive_sum_bounds(L[:,opened])[0]))
    mass_divisor=np.maximum(0.,ci.down(open_lower+closed_upper))
    mass_upper=np.zeros_like(closed_upper)
    with np.errstate(divide="ignore",invalid="ignore"):
        np.divide(closed_upper,mass_divisor,out=mass_upper,where=closed_upper>0.)
    mass_upper=np.where(closed_upper>0.,np.minimum(1.,ci.up(mass_upper)),0.)
    return {
        "out":x, "bound":bound, "bill":ask, "closed":closed, "kept":int(mask.sum()),
        "missed_mass_upper":mass_upper,
        "closed_shifted_mass_upper":closed_upper,
        "open_shifted_mass_lower":open_lower,
        "key_avoided":int(records[closed].sum()), "candidates":len(candidates), "cut":cut,
        "following_order":np.argsort((M/z[:,None]).max(0),kind="stable"),
        "mask_sha256":hashlib.sha256(np.packbits(mask.ravel(),bitorder="little").tobytes()).hexdigest(),
    }
