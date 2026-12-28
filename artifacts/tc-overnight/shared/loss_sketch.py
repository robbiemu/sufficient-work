"""Loss-only calibration sketch for the locked two-batch W4A8 tile policy.

A packed sketch is independent of the original inputs and archives. With one
rational budget, solve or report capped search. With --mask, evaluate a given
recipe mask. Use --mean to bound expected loss rather than each deployment.
"""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
import math
from pathlib import Path
from struct import Struct

from frontier import at, deterministic, expected, ResourceLimit, reduce_choices


HEADER = Struct(">4sIIIHHHH")
CHECK = 32
BANK = Path(__file__).resolve().parent/"sketches"
UNIT = 1 << 532
STEP = 1 << 219


def dimensions(m,k):
    if not all(type(v) is int and 0 < v < 2**32 for v in (m,k)):
        raise ValueError("shape outside format")
    g = (m+63)//64
    e = 2*(k-1).bit_length()
    return g, 1046+(32*m-1).bit_length()+e, 517+e


def fixed_bytes(m,k):
    g,a,b = dimensions(m,k)
    return HEADER.size+CHECK+(2*a+7)//8+(2*g*b+7)//8


def compress(values,signed=False):
    if not all(type(t) is int and (signed or t>=0) for t in values):
        raise ValueError("unexpected sign or noninteger")
    d = abs(math.gcd(*values))
    shift = max(0,(d & -d).bit_length()-1)
    xs = [((abs(t)>>shift)*2+int(t<0)) if signed else t>>shift for t in values]
    width = max((t.bit_length() for t in xs),default=0)
    # A signed nonzero can never have width one.
    return shift,max(1,width),xs


def stream(width, values):
    """Separate byte padding for this stream only when called directly."""
    n = len(values)
    ans = bytearray()
    acc = used = 0
    for value in values:
        if not 0 <= value < 1<<width:
            raise ValueError("field too large")
        acc |= value << used
        used += width
        whole = used//8
        ans.extend((acc % (1 << (8*whole))).to_bytes(whole,"little"))
        acc >>= 8*whole
        used %= 8
    if used:
        ans.append(acc)
    assert len(ans)==(n*width+7)//8
    return bytes(ans)


def frame(tag,m,k,count,first,second):
    dimensions(m,k)
    u,w,x = first
    v,h,y = second
    part = (HEADER.pack(tag,m,k,count,u,w,v,h) +
            stream(w,x)+stream(h,y))
    return part+sha256(part).digest()


def pack(m,k,offsets,steps):
    """All numbers in units 2^-532, ordered by (tile, task) for changes."""
    g,a,b = dimensions(m,k)
    if (len(offsets)!=2 or len(steps)!=2*g or
            any(t % STEP for t in steps) or
            any(t<0 or t.bit_length()>a for t in offsets) or
            any((abs(t)//STEP).bit_length()>=b for t in steps)):
        raise ValueError("coefficient out of range")
    part = frame(b"Q4E1",m,k,g,compress(offsets),compress([t//STEP for t in steps],True))
    return part


def words(data,n,width):
    if len(data)!=(n*width+7)//8 or width==0:
        raise ValueError("bad stream size")
    ans = []
    for i in range(n):
        a = i*width
        b = (i+1)*width
        raw = int.from_bytes(data[a//8:(b+7)//8],"little")
        ans.append((raw >> (a%8)) & ((1<<width)-1))
    if n*width%8 and data[-1]>>(n*width%8):
        raise ValueError("nonzero padding")
    return ans


def unpack(data):
    if len(data)<HEADER.size+CHECK or sha256(data[:-CHECK]).digest()!=data[-CHECK:]:
        raise ValueError("corrupt packet")
    tag,m,k,count,u,w,v,h = HEADER.unpack_from(data)
    g,a,b = dimensions(m,k)
    if (tag!=b"Q4E1" or count!=g or not 1<=w<=a or not 1<=h<=b or
            u+w>a or v+h>b or len(data)>fixed_bytes(m,k)):
        raise ValueError("bad sketch header")
    split = HEADER.size+(2*w+7)//8
    offsets = [t<<u for t in words(data[HEADER.size:split],2,w)]
    changes = []
    for t in words(data[split:-CHECK],2*g,h):
        if t==1:
            raise ValueError("negative zero")
        changes.append((-1 if t&1 else 1)*(t>>1)*(1<<v)*STEP)
    for j in (0,1):
        if offsets[j]+sum(min(0,x) for x in changes[j::2])<0:
            raise ValueError("negative loss")
    return m,k,offsets,changes


def grouped_coefficients(table,step):
    if type(step) is not int or step<=0 or not table:
        raise ValueError("invalid tick or rows")
    offsets = [sum(t[0][j] for t in table)*step for j in (0,1)]
    changes = [(t[1][j]-t[0][j])*step for t in table for j in (0,1)]
    return offsets,changes


def evaluate(offsets,changes,mask):
    if type(mask) is not int or not 0<=mask<1<<(len(changes)//2):
        raise ValueError("mask outside this projection")
    out = list(offsets)
    while mask:
        bit = mask & -mask
        i = (bit.bit_length()-1)*2
        out[0] += changes[i]
        out[1] += changes[i+1]
        mask ^= bit
    return tuple(out)


def reduce(offsets,changes):
    """Cheapest-second origin and improving moves, as in frontier.reduce_choices."""
    rows = []
    constants = list(offsets)
    for x,y in zip(changes[::2],changes[1::2],strict=True):
        a,b = max(-x,0),max(-y,0)
        rows.append(((a,b),(a+x,b+y)))
        constants[0] -= a
        constants[1] -= b
    if min(constants)<0:
        raise ValueError("invalid minimum")
    (s,f,m),moves = reduce_choices(rows)
    return (s+constants[1],f+constants[0],m),moves


def solve(data,ceiling,mean=False):
    m,k,offsets,steps = unpack(data)
    budget = F(ceiling)*UNIT
    origin,moves = reduce(offsets,steps)
    ans = dict(shape=[m,k], threshold=str(F(origin[0],UNIT)), mean=mean)
    if budget<origin[0]:
        return dict(**ans,status="infeasible")
    if mean:
        points = expected(origin,moves)
    else:
        try:
            points,_ = deterministic(origin,moves)
        except ResourceLimit:
            return dict(**ans,status="unknown",reason="storage or expansion limit")
    cost,modes = at(points,budget,mean)
    pairs = [(evaluate(offsets,steps,mask),mask,p) for mask,p in modes]
    assert sum(p*x for (x,y),i,p in pairs)==cost
    assert sum(p*y for (x,y),i,p in pairs)<=budget
    return dict(**ans,status="optimal",first=str(cost/UNIT),
                modes=[dict(mask=hex(i),probability=str(p),first=str(F(x,UNIT)),second=str(F(y,UNIT)))
                       for (x,y),i,p in pairs])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("packet",type=Path)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--mask",type=lambda x:int(x,0))
    mode.add_argument("--ceiling",type=F)
    ap.add_argument("--mean",action="store_true")
    args = ap.parse_args()
    data = args.packet.read_bytes()
    if args.mask is None:
        ans = solve(data,args.ceiling,args.mean)
    else:
        if args.mean:
            ap.error("--mean requires a budget")
        _,_,offsets,steps = unpack(data)
        a,b = evaluate(offsets,steps,args.mask)
        ans = dict(first=str(F(a,UNIT)),second=str(F(b,UNIT)))
    print(json.dumps(ans,sort_keys=True,indent=2))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
