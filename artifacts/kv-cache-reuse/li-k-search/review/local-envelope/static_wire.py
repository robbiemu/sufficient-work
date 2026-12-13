"""Construct and decode both static layouts using original bit fields and signed corners."""
from fractions import Fraction
from math import isqrt
import struct

import numpy as np

from common import (BLOCK, DIM, LINE, Port, decode, digest, grid, ids_hash, integer_dot,
                    native_word, pack, pad, sqnorms, unpack)


def ceilroot(x):
    return isqrt(x-1)+1 if x else 0


def partition(k):
    axes = []
    def divide(ids):
        groups = len(ids)//BLOCK
        if groups == 1:
            return ids
        xs = k[ids]
        sums = xs.sum(axis=0).astype(object)
        assert int(np.abs(xs).max()) * len(xs) < 2**63-1
        variance = len(xs) * sqnorms(xs,0) - sums*sums
        dim = max(range(DIM), key=lambda d: variance[d])
        axes.append(dim)
        order = np.array(sorted(ids.tolist(), key=lambda i: (int(k[i,dim]), i)), dtype=np.uint32)
        boundary = (groups//2)*BLOCK
        return np.concatenate([divide(order[:boundary]), divide(order[boundary:])])
    return divide(np.arange(len(k),dtype=np.uint32)), axes


def radius(res):
    true = list(map(ceilroot, map(int,sqnorms(res))))
    step = 1
    while max(true) > 65535*step:
        step *= 2
    stored = np.array([(a+step-1)//step for a in true], dtype="<u2")
    assert all(int(c)*step >= a and (not a or (int(c)-1)*step<a) for a,c in zip(true,stored))
    return step.bit_length()-1,stored


def center(xs,e):
    mean = [round(Fraction(int(s), len(xs))) for s in xs.sum(axis=0)]
    out = []
    for v in mean:
        shift = max(0, abs(v).bit_length()-8)
        rounded = round(Fraction(v,1<<shift)) << shift
        out.append(native_word(rounded << (133+e)))
    return np.array(out, dtype="<u2")


def wire_set(words):
    eg=grid(words)
    k=decode(words,eg)
    count=len(k)
    blocks = count//BLOCK
    natural=np.arange(count,dtype=np.uint32)
    tree,axes=partition(k)
    for name,ids,taxes in (("time",natural,[]),("cluster",tree,axes)):
        assert np.array_equal(np.sort(ids),natural)
        for bits in (0,2,4):
            fields={"header":pad(struct.pack("<4sIhBB",b"LE01",count,eg,bits,int(name=="cluster")))}
            if name=="cluster":
                fields["ids"]=pad(ids.astype("<u4").tobytes())
            ends,centers,rads,shifts,codes = [],[],[],[],[]
            for g in range(blocks):
                r=ids[g*BLOCK:(g+1)*BLOCK]
                original,xs = words[r],k[r]
                mn,mx=xs.min(axis=0),xs.max(axis=0)
                col=np.arange(DIM)
                ends.append(np.stack([original[np.argmin(xs,axis=0),col],original[np.argmax(xs,axis=0),col]]).astype("<u2").tobytes())
                if bits:
                    L=(1<<bits)-1
                    s=mx-mn
                    # Nearest represented grid point, midpoint goes to the larger index.
                    numerator=L*(xs-mn)
                    denom=np.maximum(s,1)
                    f,rem=np.divmod(numerator,denom)
                    c=f+(2*rem>=denom)
                    assert np.all((c>=0)&(c<=L))
                    residual=numerator-c*s
                    assert np.all(2*np.abs(residual)<=s)
                    shift,radii=radius(residual)
                    codes.append(pack(c,bits))
                    rads.append(radii.tobytes())
                else:
                    cw=center(xs,eg)
                    centers.append(cw.tobytes())
                    shift,radii=radius(xs-decode(cw,eg))
                    rads.append(int(max(radii)).to_bytes(2,"little"))
                shifts.append(shift)
            fields["endpoints"]=pad(b"".join(ends))
            if not bits:
                fields["centers"]=pad(b"".join(centers))
            fields["radius_shifts"]=pad(bytes(shifts))
            fields["radii"]=pad(b"".join(rads))
            if bits:
                fields["row_codes"]=pad(b"".join(codes))
            yield f"{name}-{bits}",fields,ids_hash(ids),taxes
            if bits:
                slim={k:v for k,v in fields.items() if k not in ("radii","radius_shifts")}
                yield f"{name}-{bits}-cell",slim,ids_hash(ids),taxes


def subject_digest(fields):
    return digest(b"".join(k.encode()+b"\0"+v for k,v in fields.items()))


def decode_bounds(fields, q, tail_e, all_words=None):
    """The query consumes a single joined wire port. Dense row witnesses are observer-only."""
    wire=b"".join(fields.values())
    port=Port(wire)
    tag,n,eg,bits,tree=struct.unpack_from("<4sIhBB",port.read(0,LINE))
    assert tag==b"LE01" and bits in (0,2,4)
    blocks=n//BLOCK
    offset=LINE
    def take(size):
        nonlocal offset
        physical=(size+LINE-1)//LINE*LINE
        data=port.read(offset,physical)
        assert not any(data[size:])
        offset+=physical
        return data[:size]
    slots=np.frombuffer(take(4*n),"<u4") if tree else np.arange(n)
    assert np.array_equal(np.sort(slots),np.arange(n))
    ends=decode(np.frombuffer(take(blocks*2*ROW_BYTES),"<u2").reshape(blocks,2,DIM),eg)
    if not bits:
        centers=decode(np.frombuffer(take(blocks*ROW_BYTES),"<u2").reshape(blocks,DIM),eg)
    has_radius="radii" in fields
    if has_radius:
        exps=np.frombuffer(take(blocks),"u1")
        nr=n if bits else blocks
        rr=np.frombuffer(take(2*nr),"<u2").astype(np.int64).reshape(blocks,-1)
        rs=rr*(1<<exps[:,None].astype(np.int64))
    if bits:
        codes=unpack(take(n*DIM*bits//8),bits,n).reshape(blocks,BLOCK,DIM)
    assert offset==len(wire)==port.charged
    upper=np.empty((n,len(q)),dtype=np.int64)
    qnorm=np.array([ceilroot(sum(int(t)*int(t) for t in h)) for h in q],dtype=np.int64)
    qp,qn=np.maximum(q,0),np.minimum(q,0)
    for g,(mn,mx) in enumerate(ends):
        if bits:
            L=(1<<bits)-1
            c=codes[g].astype(np.int64)
            span=mx-mn
            rec=L*mn + c*span
            bot=np.maximum(2*L*mn,2*rec-span)
            top=np.minimum(2*L*mx,2*rec+span)
            box=-(-(integer_dot(top,qp)+integer_dot(bot,qn))//(2*L))
            if has_radius:
                dot=integer_dot(rec,q)
                ball=-(-(dot+rs[g,:,None]*qnorm)//L)
        else:
            box=integer_dot(mx[None],qp)+integer_dot(mn[None],qn)
            ball=integer_dot(centers[g][None],q)+int(rs[g,0])*qnorm
        members=slots[g*BLOCK:(g+1)*BLOCK]
        upper[members]=np.minimum(ball,box) if has_radius else box
        if all_words is not None:
            x=decode(all_words[members],eg)
            assert np.all(x>=mn) and np.all(x<=mx)
            if bits:
                assert np.all(2*L*x>=bot) and np.all(2*L*x<=top)
                if has_radius:
                    assert all(z<=int(r)**2 for z,r in zip(sqnorms(L*x-rec),rs[g]))
            else:
                assert all(z<=int(rs[g,0])**2 for z in sqnorms(x-centers[g]))
    e=min(eg,tail_e)
    assert int(abs(upper).max()) << (eg-e) < 2**63-1
    # A mathematically zero array can be rescaled even when the scale itself exceeds int64.
    scaled=upper.copy() if not np.any(upper) else upper*(1<<(eg-e))
    return scaled,e,port


ROW_BYTES=DIM*2
