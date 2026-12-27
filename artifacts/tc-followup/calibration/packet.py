"""One complete five-packet reader for local activation clipping in the two tasks.

Concatenation in order 0,17,34,68,136. All lengths come from the original headers.
No access to weights, activations, partial products, or the acquisition.
"""
import argparse
from bisect import bisect_right
from fractions import Fraction
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"tc-overnight"/"shared"))
import loss_sketch as ls
import block_search as bs


def serialize(rows, m, k):
    bs.check_table(rows)
    if len(rows)*64 != m:
        raise ValueError("64-row tiles required")
    return b"".join(ls.pack(m,k,*ls.grouped_coefficients(bs.matrix(rows,x),1))
                    for x in (0,17,34,68,136))


def parse(buf):
    offset = 0
    records = []
    for _ in range(5):
        if len(buf)-offset < ls.HEADER.size:
            raise ValueError("short header")
        _,m,k,g,_,w,_,h = ls.HEADER.unpack_from(buf, offset)
        n = ls.HEADER.size+(2*w+7)//8+(2*g*h+7)//8+ls.CHECK
        data = buf[offset:offset+n]
        m,k,u,v = ls.unpack(data)
        if len(data)!=n or g*64!=m or (records and (m,k)!=shape):
            raise ValueError("bad packet set")
        shape = (m,k)
        records.append((u,v,data))
        offset += n
    if offset != len(buf):
        raise ValueError("unexpected tail")
    return shape, records


def evaluate(records, w, x):
    if type(x) is not int or not 0<=x<256:
        raise ValueError("activation mask outside the eight blocks")
    base,*switches = [ls.evaluate(u,v,w) for u,v,_ in records]
    return tuple(base[t]+sum(sw[t]-base[t] for j,sw in enumerate(switches)
                            if x >> (j+4*t) & 1) for t in range(2))


def restore(records):
    """Choose a nonnegative representative up to one signed constant per task."""
    base,steps,_ = records[0]
    rows = []
    bias = [0,0]
    for i in range(len(steps)//2):
        row = []
        for j in range(8):
            t,r = divmod(j,4)
            offset,delta,_ = records[r+1]
            c = 2*i+t
            a = base[t] if not i and not r else 0
            b = steps[c] if not r else 0
            d = offset[t]-base[t] if not i else 0
            h = delta[c]-steps[c]
            e = min(a,a+b,a+d,a+b+d+h)
            bias[t] += e
            row.append([[a-e,a+d-e],[a+b-e,a+b+d+h-e]])
        rows.append(row)
    return rows, bias


def recover(buf, meter):
    shape, records = parse(buf)
    rows, bias = restore(records)
    bs.check_table(rows)
    front, proof = bs.solve(rows, meter)
    g = len(rows)
    result = []
    for y,x,z in front:
        w,act = z & ((1 << g)-1), z >> g
        loss = evaluate(records,w,act)
        if loss!=(x+bias[0],y+bias[1]) or min(loss)<0:
            raise ValueError("invalid loss witness")
        result.append((loss[1],loss[0],z))
    return shape, result, proof


def at(buf, ceiling, meter=None):
    shape, points, _ = recover(buf, meter or bs.Meter())
    j = bisect_right([p[0] for p in points], Fraction(ceiling)*ls.UNIT)-1
    if j<0:
        return dict(status="infeasible", minimum_second=str(Fraction(points[0][0],ls.UNIT)))
    y,x,z = points[j]
    g = shape[0]//64
    return dict(status="attained", first=str(Fraction(x,ls.UNIT)),
                second=str(Fraction(y,ls.UNIT)), weight=z & ((1 << g)-1), activation=z >> g)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("file",type=Path)
    ap.add_argument("budget",type=Fraction)
    a = ap.parse_args()
    try:
        print(at(a.file.read_bytes(),a.budget))
    except bs.Stop:
        print(dict(status="unknown",reason="resource limit"))
