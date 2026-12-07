"""Stream opened key tiles, and enforce ordinary missed mass before V selection."""
from __future__ import annotations

import hashlib
import struct
import zlib

import numpy as np

import reference_regions as reference
from reference_regions import (
    TILE, DIM, HEADS, CODE_ERROR, Synopsis, align, mass_fields, weights, widths_for,
)

REGION_BUDGET = .010
MASS_LIMIT = .025
BOUND_BYTES = HEADS*5*8


def bound_region(e, lo, mid, hi, qlo, rho, gamma, sigma, center, hint):
    ci, add, prod, ps = e.ci, e.add, e.prod, e.ps
    radius=np.maximum(ci.up(hi-mid),ci.up(mid-lo))
    centered=add(prod(rho,sigma[None]),prod(hi,gamma[None]))
    hint_charge=prod(radius,ci.distance_upper(center[None],hint[:,None]))
    return centered, radius, hint_charge


def proposal(e,q,synopsis,candidates,shift,energy,tail_scale,tail_z,tail_q,tail_out,center,sigma,gamma):
    ci, prod = e.ci, e.prod
    # Tile-addressable records hold exactly five six-head fields.
    stream=bytearray(BOUND_BYTES*len(candidates))
    records=np.frombuffer(stream,dtype="<f8").reshape(len(candidates),5,HEADS)
    _, inv=ci._inverse_sqrt_bounds(DIM)
    qnorm=e.nrm(q)
    for i, at in enumerate(candidates):
        point, exp, raw, scaled=synopsis.decode(at)
        pla, pha=ci.scores(q,point)
        query_scale=ci.up(np.ldexp(np.abs(q),exp[None]))
        gap=prod(np.minimum(prod(qnorm[:,None],raw[None]),
                            prod(e.nrm(query_scale)[:,None],scaled[None])),inv)
        low,up=weights(e,ci.down(pla-gap),ci.up(pha+gap),shift)
        mid=.5*low+.5*up
        records[i]=np.stack(mass_fields(e,low[:,None],up[:,None],mid[:,None],energy[at:at+1]))[:,:,0]
    L,M,U,Q,R=records.transpose(1,2,0)
    scale_z=ci.down(tail_z+ci.positive_sum_bounds(L)[0])
    scale_q=ci.down(tail_q+ci.positive_sum_bounds(Q)[0])
    scale=np.maximum(tail_scale,np.maximum(0.,ci.down(e.rootlo(scale_z)*e.rootlo(scale_q))))
    first,_,second=bound_region(e,L,M,U,Q,R,gamma[candidates],sigma[candidates],center[candidates],tail_out)
    err=e.add(first,second)
    order=np.argsort((err/scale[:,None]).max(0),kind="stable")
    accepted=np.all(np.cumsum(err[:,order],axis=1)<=REGION_BUDGET*scale[:,None],axis=0)
    chosen=np.zeros(len(candidates),dtype=bool)
    chosen[order[accepted]]=True
    return records, chosen


def mass_upper(e,lo,hi):
    ci=e.ci
    div=np.maximum(0.,ci.down(lo+hi))
    upper=np.zeros_like(lo)
    with np.errstate(divide="ignore",invalid="ignore"):
        np.divide(hi,div,out=upper,where=hi>0.)
    return np.where(hi>0.,np.minimum(1.,ci.up(upper)),0.)


def record_out(code):
    plain=code.astype("<i2",copy=False).view("u1").reshape(-1,2).T.tobytes()
    packed=zlib.compress(plain,level=1)
    if align(len(packed)+2)>=len(plain):
        return plain
    return (struct.pack("<H",len(packed))+packed).ljust(align(len(packed)+2),b"\0")


def record_in(blob):
    if len(blob) != 2*HEADS*TILE:
        size=struct.unpack("<H",blob[:2])[0]
        blob=zlib.decompress(blob[2:2+size])
    return np.frombuffer(blob,"u1").reshape(2,-1).T.copy().view("<i2").reshape(HEADS,TILE)


def tile_curve(e,code,units,sigma,active_scale):
    bins=e.bins(code[:,None,:],units[:,None],np.asarray([sigma]),active_scale)[0]
    hist=np.asarray([np.bincount(bins,weights=c.astype(float)**2,minlength=e.BINS)
                     for c in code])
    cumulative=e.ci.sqrt_upper(np.cumsum(hist,axis=1))
    curve=e.prod(e.prod(cumulative,units[:,None]),sigma)
    return bins,curve


def run(q,tail_k,tail_v,fields,vmax,synopsis,key_store,coded_v,widths,
        route_order=None,route_fraction=1.):
    import check_mass_formats as fmt
    import coded_projection as cp
    import hybrid_engine as e

    ci, prod, add, ps=e.ci,e.prod,e.add,e.ps
    cwords,gamma_raw,sigma_raw,energy_raw=fields
    center=e.decode(cwords)
    gamma,sigma,energy=gamma_raw.astype(float),sigma_raw.astype(float),energy_raw.astype(float)
    pages,pool=len(center),len(center)*TILE
    n=pool+len(tail_k)
    tau_l,tau_u=ci.scores(q,tail_k)
    shift=tau_u.max(1)
    tail_lo,tail_hi=weights(e,tau_l,tau_u,shift)
    tail_z=ci.positive_sum_bounds(tail_lo)[0]
    low,high=ci.norm_bounds(tail_v)
    vmax=max(vmax,float(high.max()))
    tail_q=ci.positive_sum_bounds(np.maximum(0.,ci.down(tail_lo*ci.down(low*low)[None])))[0]
    tail_scale=np.maximum(0.,ci.down(e.rootlo(tail_z)*e.rootlo(tail_q)))
    tail_out=(tail_lo @ tail_v)/tail_lo.sum(1)[:,None]
    tail_gap=ps(np.maximum(0.,ci.up(tail_hi-tail_lo)))

    if route_order is None:
        candidates=np.arange(pages)
    else:
        assert np.array_equal(np.sort(route_order),np.arange(pages))
        candidates=route_order[:int(np.ceil(route_fraction*pages))]
    summary, chosen=proposal(e,q,synopsis,candidates,shift,energy,tail_scale,tail_z,tail_q,
                             tail_out,center,sigma,gamma)
    closed=np.zeros(pages,dtype=bool)
    closed[candidates[chosen]]=True
    directory=fmt.DeflateReader(key_store)
    physical_keys=np.diff(directory.entries.astype(np.uint64)>>np.uint64(16)).astype(np.int64)

    # The only exact-page tape apart from the residual spool is the nominal mass
    # field. It supports the final numerator, denominator, and next route order.
    nominal=np.frombuffer(bytearray(HEADS*pages*8),dtype="<f8").reshape(HEADS,pages)
    priorities=np.frombuffer(bytearray(pages*2),dtype="<u2")
    priorities[:]=65535
    entries={}
    curves=np.zeros((HEADS,e.BINS))
    exact_z=tail_z.copy()
    exact_q=tail_q.copy()
    exact_error=np.zeros(HEADS)
    exact_hint=np.zeros(HEADS)
    exact_mass_gap=np.zeros(HEADS)
    active_scale=np.where(tail_scale>0,tail_scale,1.)

    def open_tile(t):
        nonlocal exact_z,exact_q,exact_error,exact_hint,exact_mass_gap,curves
        upper, sizes=directory.peek(t)
        actual=directory.reveal(t,upper,sizes,fmt.packed.REGIONS)
        w,h=weights(e,*ci.scores(q,e.decode(actual)),shift)
        L,M,U,Q,_=mass_fields(e,w[:,None],h[:,None],w[:,None],energy[t:t+1])
        L,M,U,Q=(a[:,0] for a in (L,M,U,Q))
        nominal[:,t]=M
        exact_z=np.maximum(0.,ci.down(exact_z+L))
        exact_q=np.maximum(0.,ci.down(exact_q+Q))
        m_gap=np.maximum(ci.up(M-L),ci.up(U-M))
        exact_mass_gap=add(exact_mass_gap,m_gap)
        exact_hint=add(exact_hint,prod(m_gap,ci.distance_upper(center[t],tail_out)))

        a=M[:,None]/TILE
        target=w-a
        exp=np.maximum(-1074,np.frexp(np.max(np.abs(target),axis=1))[1]-15).astype("<i2")
        units=np.ldexp(np.ones(HEADS),exp)
        code=np.clip(np.rint(target/units[:,None]),-32767,32767).astype("<i2")
        quant=code.astype(float)*units[:,None]
        quant_gap=e.nrm(np.maximum(ci.up(ci.up(target)-quant),ci.up(quant-ci.down(target))))
        weight_gap=e.nrm(np.maximum(0.,ci.up(h-w)))
        exact_error=add(exact_error,add(prod(sigma[t],add(quant_gap,weight_gap)),prod(gamma[t],M)))
        bins,curve=tile_curve(e,code,units,sigma[t],active_scale)
        priorities[t]=int(bins.max())
        curves=add(curves,curve)
        entries[t]=(record_out(code),exp.tobytes())

    for t in np.flatnonzero(~closed):
        open_tile(t)
    before_mass=mass_upper(e,exact_z,ps(summary[chosen,2,:].T))
    mass_reopened=0
    if np.any(before_mass > MASS_LIMIT):
        # The unresolved certificate takes the complete exact-key route before
        # choosing value records. Previously opened records are kept in the spool.
        for t in np.flatnonzero(closed):
            open_tile(t)
            mass_reopened+=1
        closed[:]=False
        chosen[:]=False
    sorted_closed=candidates[chosen]
    cL,cM,cU,cQ,cR=summary[chosen].transpose(1,2,0)
    nominal[:,sorted_closed]=cM
    c_base,c_gap,c_hint=bound_region(e,cL,cM,cU,cQ,cR,gamma[sorted_closed],
                                      sigma[sorted_closed],center[sorted_closed],tail_out)
    issued_mass=mass_upper(e,exact_z,ps(cU))
    assert np.all(issued_mass<=MASS_LIMIT)
    zlo=np.maximum(0.,ci.down(exact_z+ci.positive_sum_bounds(cL)[0]))
    qlo=np.maximum(0.,ci.down(exact_q+ci.positive_sum_bounds(cQ)[0]))
    scale=np.maximum(0.,ci.down(e.rootlo(zlo)*e.rootlo(qlo)))
    if np.any(scale<=0.) or not np.all(np.isfinite(scale)):
        raise ArithmeticError("nonpositive regional scale or unrepresentable endpoints")
    z=nominal.sum(1)+tail_lo.sum(1)
    num0=nominal@center+tail_lo@tail_v
    fixed_no_gap=add(exact_error,ps(c_base))
    fixed_selection=add(add(fixed_no_gap,add(exact_hint,ps(c_hint))),prod(tail_gap,add(vmax,e.nrm(tail_out))))
    allowance=np.maximum(0.,ci.down((e.TARGET-.001)*scale))
    legal=np.flatnonzero(np.all(add(curves,fixed_selection[:,None])<=allowance[:,None],axis=0))
    cut=(int(legal[-1])+1) if len(legal) else 0
    unpaid=curves[:,cut-1] if cut else np.zeros(HEADS)

    active=len(entries)
    assert active==int((~closed).sum())
    key_bytes=directory.fixed+directory.prefix+directory.suffix+directory.raw+256*len(tail_k)
    assert key_bytes==directory.fixed+int(physical_keys[~closed].sum())+256*len(tail_k)
    del directory

    mask=np.zeros((pages,TILE),dtype=bool)
    terms=[]
    spool_read=0
    for index in np.flatnonzero((~closed)&(priorities>=cut)):
        blob,power=entries[index]
        code=record_in(blob)
        exp=np.frombuffer(power,"<i2")
        units=np.ldexp(np.ones(HEADS),exp)
        bucket=e.bins(code[:,None,:],units[:,None],sigma[index:index+1],active_scale)[0]
        keep=bucket>=cut
        assert keep.any()
        mask[index]=keep
        terms.append(code[:,keep].astype(float)*units[:,None])
        spool_read+=len(blob)
    paid=coded_v[:pool][mask.ravel()]
    mapped=np.flatnonzero(mask.ravel())//TILE
    r=np.concatenate(terms,axis=1) if terms else np.empty((HEADS,0),dtype=float)
    num=num0+r@(paid-center[mapped])
    x=num/z[:,None]

    cmax=float(e.nrm(center).max())
    xnorm=e.nrm(x)
    opened_gap=prod(exact_mass_gap,add(cmax,xnorm))
    closed_gap=ps(prod(c_gap,ci.distance_upper(center[None,sorted_closed],x[:,None])))
    tail_actual=prod(tail_gap,add(vmax,xnorm))
    nominal_mass=add(ps(nominal),ps(tail_lo))
    abs_correction=ps(np.abs(r))
    mag_n=add(prod(nominal_mass,max(vmax,cmax)),prod(abs_correction,add(vmax,cmax)))
    mag_z=prod(nominal_mass,xnorm)
    rnd=add(prod(ci._slack(4*n+4*DIM+2048),add(mag_n,mag_z)),
            prod(2.**-620,max(1.,vmax,cmax,float(xnorm.max()))))
    arithmetic=add(rnd,e.rounded_residual(num,z,x))
    total=add(add(fixed_no_gap,unpaid),add(add(opened_gap,closed_gap),add(tail_actual,arithmetic)))
    bound=add(CODE_ERROR,prod(ci.up(1+CODE_ERROR),ci.up(total/scale)))

    bill={
        "key_read":key_bytes,
        "synopsis_read":len(synopsis.header)+len(candidates)*synopsis.record_bytes,
        "static_read":align(256*pages)+2*align(4*pages)+align(4*pool)+128,
        "regional_aggregates":3*align(BOUND_BYTES*len(candidates)),
        "nominal_mass_tape":2*align(HEADS*8*pages),
        "regional_priority_and_mask":2*align(8*len(candidates))+2*align((pages+7)//8),
        "route_sort_tape":2*align(8*pages) if route_order is not None else 0,
        "router_order":2*align(2*pages) if route_order is not None else 0,
        "streaming_accumulators":2*align(HEADS*8*5),
        "spool_directory":2*align(8*(active+1)),
        "histogram":2*align(HEADS*257*8),
        "tile_priority":2*align(2*pages),
        "exponents":2*align(2*HEADS*active),
        "spectral_reread":align(4*pages),
        "center_reread":2*align(256*pages),
        "spool_write":sum(len(blob) for blob,_ in entries.values()),
        "spool_read":spool_read,
        "value_read":cp.bytes_for_mask(widths,mask.ravel())+256*len(tail_v),
    }
    return {
        "out":x,"bound":bound,"bill":bill,"closed":closed,"kept":int(mask.sum()),
        "missed_mass_upper":issued_mass,"attempt_mass_upper":before_mass,
        "mass_reopened_pages":mass_reopened,
        "closed_shifted_mass_upper":ps(cU),"open_shifted_mass_lower":exact_z,
        "key_avoided":int(physical_keys[closed].sum()),"candidates":len(candidates),"cut":cut,
        "following_order":np.argsort((nominal/z[:,None]).max(0),kind="stable"),
        "mask_sha256":hashlib.sha256(np.packbits(mask.ravel(),bitorder="little").tobytes()).hexdigest(),
    }
