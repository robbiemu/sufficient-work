"""Exhaust a two-column public loss model, including both ends of every packet."""

from bisect import bisect_right
from fractions import Fraction as F
from itertools import product
import counts
import packet


def cube_example():
    n = 4
    shifts = (-1,1,3)
    all_sizes = []
    for distinct in (False,True):
        seen = set()
        for s in shifts:
            new = {tuple(x+s for x in xs) for xs in product(range(n),repeat=2)
                   if not distinct or len(set(xs)) == 2}
            expected = (12 if distinct else 16) if not seen else (10 if distinct else 12)
            assert len(new - seen) == expected
            seen.update(new)
        for v in seen:
            first = next(s for s in shifts if max(v)-n+1 <= s)
            assert first <= min(v)
        all_sizes.append(len(seen))
    return all_sizes


def makesmall(g):
    # Exact products are 16*(common + private) separately on each column.
    # Each common input takes 0 or 1. Private inputs take -1, 0 or 1.
    # Public decoded products are (9,6) for /7 and (8,8) for /8.
    fields = {(0,16,-16,16,9,8): g,(0,16,-16,16,6,8): g}
    zlo,zhi,hlo,hhi = -64,32,-96,96
    k = 2*8**2-9**2-6**2
    return fields,zlo,zhi,hlo,hhi,k,g*2*8**2


def every_vector(n,c,g):
    for s in range(c+1):
        for r in product(range(n),repeat=g):
            if s == 0 or max(r) == n-1:
                yield s,r


def codewords(data,g,den,choices):
    fields,zlo,zhi,hlo,hhi,k,q8sq = data
    n,c = 1+(hhi-hlo)//32,(zhi-zlo)//32
    bounds = [(i,j,*packet.baseline_bounds(fields,den,i,j)) for i,j in choices]
    decoder,encoder = [],{}
    start = 0
    for s,r in every_vector(n,c,g):
        deltas = tuple(k+zlo+hlo+32*(s+x) for x in r)
        delta = sum(deltas)
        top = g*hlo+32*sum(r)
        bottom = top-g*32*min(r)
        if s == 0:
            bottom,top = g*hlo,g*hhi
        lows,highs = [],[]
        for i,j,l,u in bounds:
            private = [(j-i)*z for z in (bottom,top)]
            lows.append(l-den*(i*delta+max(private)))
            highs.append(u-den*(i*delta+min(private)))
        lo,hi = max(lows), min(highs)
        assert lo <= hi
        residue = (q8sq-delta) % 256
        first = counts.ceil_div(lo-den**2*residue,den**2*256)
        last = (hi-den**2*residue)//(den**2*256)
        if first <= last:
            decoder.append((start,deltas,first,residue))
            encoder[deltas] = (start,first,residue,last)
            start += last-first+1
    return encoder,decoder,start


def full_packet(g):
    data = makesmall(g)
    choices = list(product(range(5),repeat=2))
    cap = packet.conditional_capacity(data,g,4,choices,2)
    encoder,decoder,used = codewords(data,g,4,choices)
    assert used <= cap
    starts = [row[0] for row in decoder]
    decoded = 0
    for q in product(range(2),repeat=2):
        for p in product((-1,0,1),repeat=2*g):
            pairs = []
            for i in range(g):
                y = [16*(q[c]+p[2*i+c]) for c in (0,1)]
                pairs.append(((y[0]-9)**2+(y[1]-6)**2,
                              (y[0]-8)**2+(y[1]-8)**2))
            gains = tuple(b-a for a,b in pairs)
            base = sum(a for a,_ in pairs)
            begin,first,residue,last = encoder[gains]
            index,rem = divmod(base-residue,256)
            assert rem == 0 and first <= index <= last
            word = begin + index-first
            assert 0 <= word < cap
            off,returned,origin,phase = decoder[bisect_right(starts,word)-1]
            initial = phase+256*(origin+word-off)
            for mask in range(1 << g):
                actual = sum(pair[mask>>i & 1] for i,pair in enumerate(pairs))
                read = initial+sum(z for i,z in enumerate(returned) if mask>>i & 1)
                assert actual == read
            decoded += 1
    return used,cap,decoded


def uniform():
    e = F(1,2048)
    p = 32*896
    r,v7,v8 = p*(1+e)/254,p*(1+e)**2/14,p*(1+e)/8
    h = p*(1+e)*(F(1,8)+e)
    def scalar(span,precision):
        return 1+int(span*(1 << precision))
    def width(a,b,baseline_precision,delta_precision):
        return counts.bits((scalar(a,baseline_precision)*scalar(b,delta_precision)**76)**2)
    public = (4096*76*(2*r*v7+r*r),8192*r*h)
    standalone = (2048*76*(r+v7)**2,2048*((r+v7)**2+(r+v8)**2))
    return [width(*public,x,83) for x in (83,80)]+[width(*standalone,x,88) for x in (88,82)]


def main():
    print("Three translated 4 by 4 squares, all and distinct points",*cube_example())
    for g in (2,3):
        used,cap,decoded = full_packet(g)
        print("Tiles, allocated indices, proved cap, decoded sources",g,used,cap,decoded)
    print("Published uniform widths, public then standalone",*uniform())


if __name__ == "__main__":
    main()
