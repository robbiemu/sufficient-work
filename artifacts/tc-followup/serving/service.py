"""Exact ceiling responses for one shared W4 mask and eight local A8 switches.

Inputs are integer losses in units of 2^-532 on the existing 64-row tile layout.
Each form includes its own shape, public units by version, and an integrity checksum.
Only the coefficient form answers arbitrary-mask loss queries.
"""
from bisect import bisect_right
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"calibration"))
import packet as pk
from packet import bs, ls

COEFS, FRONT = b"SWB1", b"SWF1"
HEAD = ls.HEADER
OVERHEAD = HEAD.size+ls.CHECK


def shape(m, k):
    g, a, _ = ls.dimensions(m, k)
    if m%64 or g+8 >= 1 << 16:
        raise ValueError("unsupported group count")
    return g, a


def frame(tag, m, k, size, left, right):
    s, a, x = ls.compress(left)
    t, b, y = ls.compress(right, tag == COEFS)
    header = HEAD.pack(tag,m,k,size,s,a,t,b)
    data = header + ls.stream(a,x) + ls.stream(b,y)
    return data + sha256(data).digest()


def parse(wire, tag):
    if len(wire)<OVERHEAD or sha256(wire[:-ls.CHECK]).digest()!=wire[-ls.CHECK:]:
        raise ValueError("bad packet integrity")
    kind,m,k,size,s,a,t,b = HEAD.unpack_from(wire)
    g,limit = shape(m,k)
    if kind!=tag or not a or not b or s+a > limit:
        raise ValueError("bad packet type or first width")
    if tag == FRONT:
        if not 1 <= size <= min(bs.STATES, 1 << (g+8)) or t+b > g+8:
            raise ValueError("bad frontier shape")
        nl,nr = 2*size,size
    elif tag == COEFS:
        if size!=g or t+b > limit+2:
            raise ValueError("bad coefficient shape")
        nl,nr = 2,10*g+8
    else:
        raise ValueError("bad packet kind")
    split = HEAD.size+(nl*a+7)//8
    if split+(nr*b+7)//8+ls.CHECK!=len(wire):
        raise ValueError("bad frame length")
    x = [w<<s for w in ls.words(wire[HEAD.size:split],nl,a)]
    y = ls.words(wire[split:-ls.CHECK],nr,b)
    if tag == COEFS:
        if 1 in y:
            raise ValueError("negative zero")
        y = [(-1 if w&1 else 1)*(w>>1) for w in y]
    return (m,k),x,[w<<t for w in y]


def coefficients(rows, bias):
    """One constant per task, 2g weight, 8 activation, 8g interaction terms."""
    offsets = list(bias)
    weights = [0]*(2*len(rows))
    active = [0]*8
    cross = []
    for i,row in enumerate(rows):
        for j,((a,b),(d,e)) in enumerate(row):
            task = j//4
            offsets[task] += a
            weights[2*i+task] += d-a
            active[j] += b-a
            cross.append(e+a-d-b)
    return offsets, weights+active+cross


def records(g, offsets, fields):
    steps = fields[:2*g]
    x = fields[2*g:2*g+8]
    cross = fields[2*g+8:]
    out = [(offsets,steps,None)]
    for r in range(4):
        a = [offsets[t]+x[4*t+r] for t in (0,1)]
        b = [steps[2*i+t]+cross[8*i+4*t+r] for i in range(g) for t in (0,1)]
        out.append((a,b,None))
    return out


def compact(m, k, rows, bias):
    g, limit = shape(m,k)
    if len(rows)!=g:
        raise ValueError("group count")
    bs.check_table(rows)
    a,v = coefficients(rows,bias)
    if max(a).bit_length()>limit or any(abs(x).bit_length()>limit+1 for x in v):
        raise ValueError("out of range")
    return frame(COEFS,m,k,g,a,v)


def cells(wire):
    (m,k),a,v = parse(wire,COEFS)
    rows,bias = pk.restore(records(m//64,a,v))
    return (m,k),rows,bias


def solved(rows, bias, meter):
    pairs,_ = bs.solve(rows,meter)
    return [(y+bias[1],x+bias[0],z) for y,x,z in pairs]


def pack_front(m,k,points):
    g, ceiling = shape(m,k)
    if not 1 <= len(points) <= min(bs.STATES, 1 << (g+8)):
        raise ValueError("bad point count")
    for i,(y,x,z) in enumerate(points):
        if min(y,x,z)<0 or max(y,x).bit_length()>ceiling or z.bit_length()>g+8:
            raise ValueError("point out of range")
        if i and (y<=points[i-1][0] or x>=points[i-1][1]):
            raise ValueError("inefficient or unordered")
    return frame(FRONT,m,k,len(points),[v for y,x,_ in points for v in (y,x)],
                 [z for _,_,z in points])


def unpack_front(wire):
    (m,k),a,v = parse(wire,FRONT)
    points = list(zip(a[::2],a[1::2],v,strict=True))
    if any(y>=Y or x<=X for (y,x,_),(Y,X,_) in zip(points,points[1:])):
        raise ValueError("unordered frontier")
    return (m,k),points


class Reader:
    def __init__(self, dims, points):
        self.dims = dims
        self.points = points
        self.seconds = [p[0] for p in points]

    def query(self, budget):
        if type(budget) not in (Fraction,int):
            raise ValueError("supply an exact rational")
        i = bisect_right(self.seconds,budget*ls.UNIT)-1
        if i < 0:
            return None
        y,x,z = self.points[i]
        g = self.dims[0]//64
        return Fraction(x,ls.UNIT),Fraction(y,ls.UNIT),z % (1<<g),z>>g


def load(wire, meter):
    if wire[:4] == FRONT:
        return Reader(*unpack_front(wire))
    dims,rows,bias = cells(wire)
    return Reader(dims,solved(rows,bias,meter))


def predict(rows, bias):
    """Sufficient bound on frontier bytes before search. No oracle input."""
    weights,acts,_ = bs.reduce_box(rows)
    free = sum(len(z)==2 for z in weights+acts)
    n = min(bs.STATES, 1<<free)
    # Conditional bound for a completed search under the limit. If 2^free
    # already exceeds the limit, report unknown rather than certify a fit.
    if n < 1<<free:
        return None
    a,v = coefficients(rows,bias)
    high = max(a[t]+sum(max(x,0) for x in v[:2*len(rows)][t::2])+
               sum(max(x,0) for x in v[2*len(rows):])
               for t in (0,1))
    nonzero = [abs(z) for z in a+v if z]
    shift = min(((z & -z).bit_length()-1 for z in nonzero),default=0)
    width = max(1,high.bit_length()-shift)
    return OVERHEAD+(2*n*width+7)//8+(n*(len(rows)+8)+7)//8
