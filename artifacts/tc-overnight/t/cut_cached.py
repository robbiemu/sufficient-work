"""Five repeated-use strict cutoff comparators.

Input rows are integer pairs (a,b) at a common scale. Each method returns
an integer answer mask in original candidate order. The raw rows stay in
the common input bank. The small logical packets exclude that bank.
"""
from fractions import Fraction as F
from itertools import accumulate
from operator import xor

from theory.cut_order import build, verify
from theory.query_sweep import trits

METHODS = ("direct", "transitions", "trits", "sorted", "numeric")
GRID = tuple(F(i,256) for i in range(257))


def direct(rows):
    """Assume the immutable affine bank has already been acquired and checked."""
    def evaluate(t):
        p,q=t.numerator,t.denominator
        return sum(1<<i for i,(a,b) in enumerate(rows) if a*q+b*p>0)
    return evaluate


def transition(a,b):
    # For a nonconstant row, the change is at equality for a negative slope,
    # strictly after equality for a positive slope.
    if b==0:
        return None
    r=F(-a,b)
    return (r.numerator,r.denominator,b<0)


def verify_threshold(z,a,b):
    num,den,equal=z
    return den>0 and equal==(b<0) and num*b+a*den==0


def transitions(rows):
    """Test each nonconstant row against its numeric crossing point."""
    start=0
    rec=[]
    for i,(a,b) in enumerate(rows):
        if not b:
            start |= int(a>0)<<i
        else:
            z=transition(a,b)
            assert verify_threshold(z,a,b)
            rec.append((*z,i))

    def evaluate(t):
        p,q=t.numerator,t.denominator
        out=start
        for x,y,negative,i in rec:
            positive = (y*p < x*q) if negative else (y*p > x*q)
            if positive:
                out|=1<<i
        return out
    return evaluate


def guarded(rows):
    """Store the three outcomes as a constant bitset and ambiguous-ID list."""
    tri=trits(rows,F(1))
    mask=sum((1<<i) for i,k in enumerate(tri) if k==1)
    idx=[i for i,k in enumerate(tri) if k<0]
    assert len(idx)==tri.count(-1)
    for i,(a,b) in enumerate(rows):
        assert ((a>0 and a+b>0) if tri[i]==1 else
                (a<=0 and a+b<=0) if tri[i]==0 else ((a>0)!=(a+b>0)))

    def evaluate(t):
        p,q=t.numerator,t.denominator
        out=mask
        for i in idx:
            a,b=rows[i]
            if a*q+b*p>0:
                out|=1<<i
        return out
    return evaluate


def sorted_packet(rows):
    """The ordering and flips carry no real crossing values."""
    order,flips=build(rows)
    assert verify(rows,(order,flips))
    invert=sum(1<<i for i,c in zip(order,flips,strict=True) if c)
    # Invert contains exactly the same n bits as flips, permuted into ID order.
    # Keep the two layouts in this implementation to reduce dispatch time.
    def evaluate(t):
        p,q=t.numerator,t.denominator
        lo,hi=0,len(order)
        while lo<hi:
            mid=(lo+hi)//2
            a,b=rows[order[mid]]
            if (a*q+b*p>0)^flips[mid]:
                lo=mid+1
            else:
                hi=mid
        return invert^sum(1<<i for i in order[:lo])
    return evaluate


def events(rows):
    """Only crossings where [0,1] has two decisions need storage."""
    arr=[]
    for i,(a,b) in enumerate(rows):
        if (a>0)!=(a+b>0):
            arr.append((F(-a,b),b>0,i))
    return sorted(arr)


def numeric(rows):
    """Integer crossing tests followed by the precomputed answer at that prefix."""
    seq=events(rows)
    initial=sum(1<<i for i,(a,b) in enumerate(rows) if a>0)
    masks=tuple(accumulate((1<<i for _,_,i in seq),xor,initial=initial))
    keys=tuple((v.numerator,v.denominator,after) for v,after,_ in seq)
    # Verify ordering, ownership and each bit delta.
    assert len(keys)+1==len(masks)
    changed=set()
    for j,(t,after,i) in enumerate(seq):
        assert not j or seq[j-1]<=seq[j]
        assert i not in changed
        changed.add(i)
        a,b=rows[i]
        assert (a>0)!=(a+b>0) and (after==(b>0))
        assert verify_threshold((keys[j][0],keys[j][1],not keys[j][2]),a,b)
        assert masks[j]^masks[j+1]==1<<i
    for i,(a,b) in enumerate(rows):
        assert (i in changed)==((a>0)!=(a+b>0))
        assert bool(masks[0]&(1<<i))==(a>0)
    assert masks[-1]==sum(1<<i for i,(a,b) in enumerate(rows) if a+b>0)

    def evaluate(t):
        lo,hi=0,len(keys)
        p,q=t.numerator,t.denominator
        while lo<hi:
            mid=(lo+hi)//2
            x,y,after=keys[mid]
            taken = (p*y > x*q) if after else (p*y >= x*q)
            if taken:
                lo=mid+1
            else:
                hi=mid
        return masks[lo]
    return evaluate


BUILDERS=dict(zip(METHODS,(direct,transitions,guarded,sorted_packet,numeric),strict=True))


def costs(rows,t,packet):
    """Shadow search with the timed pivot convention, plus exact lookup counts."""
    order,flips=packet
    p,q=t.numerator,t.denominator
    opened=0
    lo,hi=0,len(order)
    while lo<hi:
        j=(lo+hi)//2
        a,b=rows[order[j]]
        opened+=1
        if (a*q+b*p>0)^flips[j]:
            lo=j+1
        else:
            hi=j
    assert opened<=len(rows).bit_length()
    return opened


def compare(rows):
    """Verify every open interval and boundary, plus the registered grid."""
    if not rows or any(type(x) is not int for row in rows for x in row):
        raise ValueError("integer rows required")
    rows=tuple(rows)
    seq=events(rows)
    cuts=sorted({F(0),F(1)} | {v for v,_,_ in seq})
    cells=sorted(set(cuts)|{(v+w)/2 for v,w in zip(cuts,cuts[1:])})
    packet=build(rows)
    runners=[fn(rows) for fn in BUILDERS.values()]
    for t in set(cells) | set(GRID):
        answers=[run(t) for run in runners]
        if len(set(answers))!=1:
            raise ArithmeticError("disagreement on "+str(t))
    probes=[costs(rows,t,packet) for t in GRID]
    n=len(rows)
    # Separate logical mask payload from Python object sizes.
    scale_bits=sum(abs(x.numerator).bit_length()+1+x.denominator.bit_length()+1 for x,_,_ in seq)
    return dict(cells=len(cells),boundaries_including_endpoints=len(cuts),switches=len(seq),
                verified_requests=len(set(cells)|set(GRID)),grid=len(GRID),
                all_worst=max(costs(rows,t,packet) for t in cells),grid_worst=max(probes),
                grid_sorted=sum(probes),grid_guarded=len(seq)*len(GRID),grid_direct=n*len(GRID),
                numeric_payload_width_sum=scale_bits,numeric_mask_bits=n*(len(seq)+1),
                permutation_bits=n*((n-1).bit_length()+1),
                orientation_cache_bits=n,trit_index_bits=n+len(seq)*(n-1).bit_length())
