"""Public cell geometry and conditional baseline capacities in integer loss units."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from pathlib import Path
import struct
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "normal-bits"))
import construction as tensors

from counts import G, bits


UNIT = 1 << 22
MASK_TICK = 32       # 2^-83 in units 2^-88
BASE_TICK = 256      # 2^-80 in units 2^-88
BF16 = tuple(m << (e + 15) for e in range(-14, 4) for m in range(128, 256))


@cache
def scale(peak, divisor):
    if not peak:
        return UNIT
    # Verify the two binary16 neighbors by exact rational distances. The
    # float conversion only supplies a candidate binary16 bit pattern.
    center = int.from_bytes(struct.pack(">e", peak / (UNIT * divisor)), "big")
    candidates = []
    for code in range(center - 1, center + 2):
        candidate = F(struct.unpack(">e", code.to_bytes(2, "big"))[0]) * UNIT
        candidates.append((abs(peak - divisor * candidate), code % 2, candidate))
    return min(candidates)[2]


def quant(values, divisor):
    scaled = scale(max(map(abs, values.values()), default=0), divisor)
    assert scaled.denominator == 1
    s = int(scaled)
    peak = 127 if divisor == 127 else 7
    codes = {i: max(-peak, min(peak, round(F(x, s)))) for i, x in values.items()}
    return s, {i: q for i, q in codes.items() if q}


@cache
def cells(s):
    peaks = [v for v in BF16 if scale(v, 127) == s]
    assert len(peaks) == 1
    readings = defaultdict(list)
    readings[0].append(0)
    for v in BF16:
        if v > peaks[0]:
            break
        q = min(127, round(F(v, s)))
        readings[q].append(v)
        readings[-q].append(-v)
    return {q: (min(xs), max(xs)) for q, xs in readings.items()}


def dot(w, x):
    return sum(v * x.get(i, 0) for i, v in w.items())


def interval(w, limits, codes):
    lo = hi = 0
    for i, v in w.items():
        a, b = limits[codes.get(i, 0)]
        lo += min(v*a, v*b)
        hi += max(v*a, v*b)
    return lo, hi


@cache
def geometry(task, g):
    rows = [(mult, w, quant(w, 7), quant(w, 8)) for mult, w in tensors.weight_rows(0)]
    fields = Counter()
    zlo = zhi = hlo = hhi = known = square8 = 0
    for raw in tensors.activation_columns([0], task, [0]*4):
        sa, bank = quant(raw, 127)
        limits = cells(sa)
        common, private = defaultdict(int), defaultdict(int)
        for index, (mult, w, enc7, enc8) in enumerate(rows):
            q7, q8 = (s * sa * dot(codes, bank) for s, codes in (enc7, enc8))
            if index == len(rows) - 1:
                assert q7 == q8 == 0
                copies = 1
            else:
                copies = g
            known += mult * (q8*q8 - q7*q7)
            square8 += copies * mult * q8*q8
            wc = {i: v for i, v in w.items() if i < tensors.PRIVATE}
            wp = {i: v for i, v in w.items() if i >= tensors.PRIVATE}
            assert all(bank.get(i, 0) == 0 for i in wp)
            ca, cb = interval(wc, limits, bank)
            pa, pb = interval(wp, limits, bank)
            assert pa == -pb
            fields[ca, cb, pa, pb, q7, q8] += mult * copies
            for group, weights in ((common, wc), (private, wp)):
                for i, v in weights.items():
                    group[i] += 2 * mult * (q7 - q8) * v
        zl, zu = interval(common, limits, bank)
        hl, hu = interval(private, limits, bank)
        zlo += zl
        zhi += zu
        hlo += hl
        hhi += hu
    assert hhi == -hlo and all(v % MASK_TICK == 0 for v in (zlo,zhi,hlo,hhi))
    return fields, zlo, zhi, hlo, hhi, known, square8


def distance_square(lo, hi):
    return max(0, lo, -hi) ** 2


def baseline_bounds(fields, den, i, j):
    # den^2 times E7 + (i/den)*G + ((j-i)/den)*H, where H is the sum
    # of private linear contributions to the gains. G includes the public
    # decoded-square constant. Each cell is a rectangle in the common and
    # private parts of the exact product.
    lower = upper = 0
    for (ca, cb, pa, pb, q7, q8), count in fields.items():
        d = q7-q8
        k = q8*q8-q7*q7
        term_i = i*(den-i)*d*d
        term_j = j*(den-j)*d*d
        minima, maxima = [], []
        for p in (pa, pb):
            a = den*(ca+p-q7)+i*d
            b = den*(cb+p-q7)+i*d
            shift = term_i + 2*(j-i)*den*d*p
            minima.append(shift + distance_square(a,b))
            maxima.append(shift + max(a*a, b*b))
        for c in (ca, cb):
            a = den*(c+pa-q7)+j*d
            b = den*(c+pb-q7)+j*d
            shift = term_j + (i-j)*den*(2*d*c+k)
            minima.append(shift + distance_square(a,b))
        lower += count * min(minima)
        upper += count * max(maxima)
    return lower, upper


def at_mean(bounds, den, gain, hlo, hhi):
    # min of affine upper lines minus max of affine lower lines is concave.
    # The interval for H is public. Use a separate line at each endpoint.
    upper = lower = None
    for i, j, l, u in bounds:
        a, b = (j-i)*hlo, (j-i)*hhi
        hi = u - den * (i*gain + min(a,b))
        lo = l - den * (i*gain + max(a,b))
        upper = hi if upper is None else min(upper, hi)
        lower = lo if lower is None else max(lower, lo)
    assert upper >= lower
    return 1 + F(upper-lower, den**2*BASE_TICK)


def conditional_capacity(data, g, den, choices, bins):
    fields,zlo,zhi,hlo,hhi,k,_ = data
    n = (hhi-hlo)//MASK_TICK+1
    c = (zhi-zlo)//MASK_TICK
    full, inner = n**g, (n-1)**g
    face = full-inner
    bounds = [(i,j,*baseline_bounds(fields,den,i,j)) for i,j in choices]
    # In the initial cube allow the entire private interval.
    gain0 = g*(k+zlo+hlo+F((n-1)*MASK_TICK,2))
    initial = at_mean(bounds,den,gain0,g*hlo,g*hhi)
    total = full*initial
    mean_r = F((n-1)*full - (n-2)*inner, 2*face)
    mean_min = F(inner,face)
    for b in range(bins):
        left, right = 1 + (c*b)//bins, (c*(b+1))//bins
        if left > right:
            continue
        shift = F(left+right,2)
        gain = g*(k+zlo+hlo+MASK_TICK*(shift+mean_r))
        highest_private = g*(hlo+MASK_TICK*mean_r)
        lowest_private = highest_private - g*MASK_TICK*mean_min
        cap = at_mean(bounds,den,gain,lowest_private,highest_private)
        total += (right-left+1)*face*cap
    return total.numerator//total.denominator


def main():
    caps = []
    published = []
    for t in (0,1):
        data = geometry(t,G)
        fields, zlo,zhi,hlo,hhi,_,_ = data
        n = 1 + (hhi-hlo)//MASK_TICK
        c = (zhi-zlo)//MASK_TICK
        assert n-1 == 12353460929649064460021830041020
        assert c == 95457234448929085294630646160896
        old = []
        for j in range(65):
            l,u = baseline_bounds(fields,64,j,j)
            old.append(((u-l)//(64**2*BASE_TICK)+1,j))
        old_cap,j = min(old)
        print("Task",t+1,"published fixed coefficient /64 and capacity",j,old_cap)
        l,u = baseline_bounds(fields,1,0,0)
        vectors = n**G+c*(n**G-(n-1)**G)
        published.append(tuple(vectors*x for x in ((u-l)//32+1,(u-l)//256+1,old_cap)))
        choices = [(i,j) for i in range(9,23) for j in range(11,18)]
        if t == 1:
            choices = [(32-i,32-j) for i,j in choices]
        cap = conditional_capacity(data,G,32,choices,24)
        caps.append(cap)
        print("Task",t+1,"mean baseline width rounded upward in physical loss",
              -(-cap//(vectors*(1<<80))))
    assert tuple(bits(a*b) for a,b in zip(*published,strict=True)) == (15942,15936,15929)
    print("Published fixed-fiber widths before and after the two refinements",15942,15936,15929)
    count = caps[0]*caps[1]
    assert (1 << 15927) < count <= (1 << 15928)
    print("Conditional two-task all-loss upper bound",bits(count))
    print("Upper count over 2^15928, millionths rounded up", -((-10**6*count) >> 15928))


if __name__ == "__main__":
    main()
