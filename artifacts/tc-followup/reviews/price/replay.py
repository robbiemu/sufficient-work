"""Small source tensors, fixed public codes, exact mask thresholds and packet fields."""

from bisect import bisect_right
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import isqrt

import counts
import packet
from packet import UNIT, tensors


LOW_LEVELS = (0, *(2*m for m in range(128,256)))
FIELD_LEVELS = (-UNIT//16, *tensors.LEVELS, UNIT//16)
RATES = tuple(counts.whole(s*counts.TICKS/UNIT) for s in counts.SLOPES)
EXTENDED = counts.alphabet(F(1,16))


@cache
def shifts(slope):
    return tuple((x+UNIT//16)*slope for x in FIELD_LEVELS)


def split_word(word):
    assert 0 <= word < EXTENDED
    answer = []
    for slope in reversed(RATES):
        offsets = shifts(slope)
        i = bisect_right(offsets,word)-1
        word -= offsets[i]
        answer.append(FIELD_LEVELS[i])
    assert 0 <= word < (1 << 77)
    return word, list(reversed(answer))


def low_root(col, root):
    # Four old pairs of low digits plus a fifth overlapping term produce
    # shifts through 2^21-1 + 2*127*2^19 in units 2^-40.
    assert 0 <= root < (1 << 36)
    possible = [257*x*(1 << 11) for x in LOW_LEVELS]
    fine_sites = (1 << 21) + 2*127*(1 << 19)
    assert max(b-a for a,b in zip(possible,possible[1:])) <= fine_sites
    assert fine_sites + 256*possible[-1] >= (1 << 36)
    for j in range(256):
        i = bisect_right(possible,root)-1
        root -= possible[i]
        col[28+2*j], col[29+2*j] = LOW_LEVELS[i], -LOW_LEVELS[i]
    assert 0 <= root < fine_sites
    extras = []
    for _ in range(2):
        digit = min(127,root >> 19)
        root -= digit << 19
        extras.extend([2*(128+digit),256])
    assert root < (1 << 21)
    a,b,c = ((root >> j) & 127 for j in (0,7,14))
    extras = [2*(128+a),2*(128+a),256,256,2*(128+b),256,2*(128+c),256,*extras]
    col.update(enumerate(extras,540))


def correction(col, delta):
    # Original 38 fine bits can correct either sign. The fine-only variation
    # has width 1/4 in exact target, with every extra address encoding to zero.
    assert delta % 16 == 0
    value = abs(delta)//16
    assert value < (1 << 38)
    extras = []
    for j, tick in enumerate((-21,-21,-21,-19,-12)):
        d = (value >> (7*j)) & 127
        a,b = (128+d) << (22+tick), 128 << (22+tick)
        extras.extend([a,a,b,b] if j == 0 else [a,b])
    extras.extend([(value >> 35) << 15]*4)
    sign = -1 if delta > 0 else 1
    col.update((540+j,sign*v) for j,v in enumerate(extras))


def prefix(col, start, count, unit):
    delta = unit if count >= 0 else -unit
    for j in range(start,start+abs(count)):
        col[j] = col.get(j,0)+delta


def terminal_anchors(raw, tail):
    assert -3072 <= tail <= 3072
    remaining = abs(tail)
    for c in range(20,32):
        amount = min(256,remaining)
        raw[c][0] = (1 if tail >= 0 else -1) * (amount << 10)
        remaining -= amount


def make(words, task, k, q, stage=0, roots=(0,0,0,0), low=(), tail=0):
    # Column numbers and addresses are zero-based throughout the replay.
    a,b = counts.feasible_extremes(k)
    assert a <= q <= b and (q-a) % 63 == 0 and -4 <= stage <= 4
    raw = tensors.activation_columns([0]*len(words),task,[0]*4)
    for tile,word in enumerate(words):
        digits,fields = split_word(word)
        base = 584+4*tile
        for j,lane in enumerate(tensors.LANES):
            value = (128+((digits >> (7*j)) & 127)) << (22+lane.x_tick)
            columns = ((2*j,value),(2*j+1,-value)) if j < 2 else ((j+2,value),)
            for c,x in columns:
                raw[c][base] = raw[c][base+1] = x
        for c in range(19):
            raw[13+c].update(enumerate(fields[4*c:4*c+4],base))
    for c in range(16,20):
        raw[c].update(dict.fromkeys(tensors.HIGH,63*(UNIT//8)))
        for j in range(540,556):
            raw[c].pop(j,None)
    offset = tensors.weight_rows(0)[-1][1]
    initial = [packet.dot(offset,col) for col in raw]
    for c,root in enumerate(roots):
        low_root(raw[c],root)
        assert packet.dot(offset,raw[c]) == root*16
    for c,num,part in low:
        peak = 255*(2 if c <= 6 else 256 if c <= 11 else 1024)
        raw[c].update(dict.fromkeys(range(28,28+num),peak))
        if part:
            assert num < 512 and part in packet.BF16 and part <= peak
            raw[c][28+num] = part
    count13 = (0,128,256,384,480)[abs(stage)]
    count14 = (4096*abs(stage)-count13)//32
    sign = 1 if stage >= 0 else -1
    prefix(raw[13],30,sign*count13,UNIT//16)
    prefix(raw[14],32,sign*count14,UNIT//16)
    prefix(raw[15],28,q-stage,UNIT//16)
    biased = (k-128*q)//63
    for c,n in enumerate(counts.balanced(biased),16):
        prefix(raw[c],28,n,UNIT//32)
    for c in range(13,20):
        correction(raw[c],packet.dot(offset,raw[c])-initial[c])
        assert packet.dot(offset,raw[c]) == initial[c]
    terminal_anchors(raw,tail)
    return raw


@cache
def public(task, g):
    raw = tensors.activation_columns([0]*g,task,[0]*4)
    return tuple(packet.quant(x,127) for x in raw)


@cache
def weighted_rows(tile):
    return [(n,w,packet.quant(w,7),packet.quant(w,8)) for n,w in tensors.weight_rows(tile)]


@cache
def decoded_products(task,g,tile,c):
    sa,bank = public(task,g)[c]
    return [(sa*s7*packet.dot(w7,bank),sa*s8*packet.dot(w8,bank))
            for _,_,(s7,w7),(s8,w8) in weighted_rows(tile)]


def losses(raw,task,g):
    for x,bank in zip(raw,public(task,g),strict=True):
        assert packet.quant(x,127) == bank
        tensors.bf16_in(x,-14,4)
    out = []
    for tile in range(g):
        first = second = 0
        for c,x in enumerate(raw):
            for (n,w,_,_),(a,b) in zip(weighted_rows(tile),decoded_products(task,g,tile,c),strict=True):
                y = packet.dot(w,x)
                assert y % 16 == b % 8 == 0
                first += n*(y-a)**2
                second += n*(y-b)**2
        out.append((first,second))
    return out


@cache
def original_gain(task):
    old = tensors.activation_columns([0],task,[0]*4)
    a,b = losses(old,task,1)[0]
    return b-a-(UNIT//16-tensors.XMAX)*sum(RATES)*32


def expected_gains(words,task,k,tail=0):
    z = k * counts.STEP + tail*F(184912,4096)
    return [original_gain(task) + w*32 + counts.whole(z*(1 << 88)) for w in words]


def gains(table):
    return [b-a for a,b in table]


def search_thresholds(pairs):
    g = len(pairs[0])
    points = []
    for mask in range(1 << g):
        f,b = (sum(row[1-((mask >> i)&1)] for i,row in enumerate(table)) for table in pairs)
        points.append((b,f,mask))
    def answer(ceiling):
        feasible = [(f,-m) for b,f,m in points if b <= ceiling]
        return min(feasible) if feasible else None
    order = sorted(range(g),key=gains(pairs[1]).__getitem__,reverse=True)
    first_mask = 0
    for j in range(g+1):
        lo,hi = -1,max(b for b,_,_ in points)
        while lo+1 < hi:
            mid = (lo+hi)//2
            ans = answer(mid)
            if ans is not None and (-ans[1]).bit_count() >= j:
                hi = mid
            else:
                lo = mid
        f,negative = answer(hi)
        mask = -negative
        if j:
            tile = order[j-1]
            first_mask |= 1 << tile
            assert last_f-f == gains(pairs[0])[tile]
            assert last_b-hi == gains(pairs[1])[tile]
        else:
            assert [f,hi] == [sum(b for _,b in tab) for tab in pairs]
        assert mask == first_mask
        assert [m for b,v,m in points if b <= hi and v == f] == [mask]
        last_f,last_b = f,hi
    return g+1


def packet_roundtrip(task,table):
    g = len(table)
    data = packet.geometry(task,g)
    fields,zlo,zhi,hlo,hhi,k,square8 = data
    ds = gains(table)
    E = sum(a for a,_ in table)
    n = 1+(hhi-hlo)//32
    v = []
    for delta in ds:
        x,rem = divmod(delta-k-zlo-hlo,32)
        assert rem == 0
        v.append(x)
    s = max(0,max(v)-n+1)
    r = [x-s for x in v]
    assert 0 <= s <= (zhi-zlo)//32 and min(r) >= 0 and max(r) < n
    upper_h = sum(hlo+32*x for x in r)
    lower_h = upper_h-g*32*min(r)
    if s == 0:
        lower_h,upper_h = g*hlo,g*hhi
    den = 32
    lows,highs = [],[]
    for i,j in ((9,11),(13,14),(18,17),(22,15)):
        if task:
            i,j = den-i,den-j
        l,u = packet.baseline_bounds(fields,den,i,j)
        h = [(j-i)*value for value in (lower_h,upper_h)]
        lows.append(l-den*(i*sum(ds)+max(h)))
        highs.append(u-den*(i*sum(ds)+min(h)))
    lower,upper = max(lows),min(highs)
    assert lower <= den**2*E <= upper
    residue = (square8-sum(ds)) % 256
    first = counts.ceil_div(lower-den**2*residue,den**2*256)
    ordinal,remain = divmod(E-residue,256)
    assert remain == 0 and 0 <= ordinal-first < 1+(upper-lower)//(den**2*256)
    rebuilt = residue+256*(first+(ordinal-first))
    for mask in range(1 << g):
        assert rebuilt+sum(z for i,z in enumerate(ds) if (mask >> i)&1) == sum(
            pair[(mask >> i)&1] for i,pair in enumerate(table))


def top_roots():
    remaining = (1 << 72)-1
    first = (1 << 36)-1
    remaining -= first**2
    for second in range(isqrt(remaining),isqrt(remaining)-8,-1):
        rem = remaining-second**2
        for third in range(isqrt(rem)+1):
            fourth = isqrt(rem-third**2)
            if fourth**2 + third**2 == rem:
                return first,second,third,fourth
    raise AssertionError("Missing top-end check")


def source_checks():
    roots = top_roots()
    assert sum(r*r for r in roots) == (1 << 72)-1
    extent = 128*508+63*2048
    threshold_count = direct = 0
    for case,(k,tail) in enumerate(((0,0),(12781,0),(-extent,-3072),(extent,3072))):
        pairs = []
        low,high = counts.feasible_extremes(k)
        for t in (0,1):
            words = ((0,0,EXTENDED-1) if t == 0 else (EXTENDED-1,2,1))
            qs = sorted(set((low,high)))
            endpoint = []
            for q in qs:
                with_root = make(words,t,k,q,roots=roots,tail=tail)
                table = losses(with_root,t,3)
                assert gains(table) == expected_gains(words,t,k,tail)
                baseline = sum(b for a,b in table)
                if not endpoint:
                    pairs.append(table)
                    packet_roundtrip(t,table)
                endpoint.append(baseline)
                ends = []
                for stage in (-4,-1,0,1,4):
                    raw = make(words,t,k,q,stage,roots=(0,0,0,0),tail=tail)
                    tab = losses(raw,t,3)
                    assert gains(tab) == gains(table)
                    total = sum(b for a,b in tab)
                    if stage == 0:
                        assert baseline-total == 256*((1 << 72)-1)
                    if abs(stage) == 4:
                        ends.append(total)
                    direct += 1
                base = baseline-256*((1 << 72)-1)
                extra = counts.neutral_interval()-counts.starting_interval()
                assert (max(ends)-base)*counts.G >= 256*3*extra
            bound = counts.exchange_widths(k,low,high)[t]
            assert abs(endpoint[-1]-endpoint[0])*counts.G >= 256*3*bound
            if case == 1:
                full = [(4,32,0),*((c,512,0) for c in range(5,13))]
                filled = losses(make(words,t,k,low,low=full),t,3)
                assert gains(filled) == expected_gains(words,t,k)
                gain = sum(b for _,b in filled)-(endpoint[0]-256*((1 << 72)-1))
                assert gain*counts.G >= 256*3*(counts.starting_interval()-(1 << 72))
        threshold_count += search_thresholds(pairs)
    spread = 32*(EXTENDED-1)
    extreme_gain = counts.whole((extent*counts.STEP+3072*F(184912,4096))*(1 << 88))
    assert original_gain(0)-extreme_gain > 37*spread
    assert original_gain(1)+spread+extreme_gain < 0
    return roots,direct,threshold_count


def off_family_checks():
    for t, phase in product((0,1), range(3)):
        g = 2
        raw = []
        for c,(s,bank) in enumerate(public(t,g)):
            limits = packet.cells(s)
            x = {i: limits[bank.get(i,0)][(i+3*c+phase) % 3 == 0]
                 for i in range(584+4*g+8)}
            x[1] = limits[127][1]
            raw.append(x)
        packet_roundtrip(t,losses(raw,t,g))


def main():
    roots,direct,thresholds = source_checks()
    off_family_checks()
    print("Four low-column roots at 2^72-1",*roots)
    print("Direct fixed-gain tensor checks",direct)
    print("Unique budgets recovered with arbitrary tie choice between thresholds",thresholds)
    print("Additional fixed-bank sources at cell extrema and all-mask round-trips",6)


if __name__ == "__main__":
    main()
