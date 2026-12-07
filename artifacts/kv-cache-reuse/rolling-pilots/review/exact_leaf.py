"""Replay two frozen 16-row records using integer arithmetic and Decimal."""
import argparse
import ast
from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import struct
import zipfile

D, R, S, WORD_SCALE = 128, 31, 1 << 14, 1 << 133


def bf16(words):
    values = []
    for w in words:
        exponent = (w >> 7) & 255
        assert exponent < 255
        value = (128 + (w & 127)) << (exponent-1) if exponent else w & 127
        values.append(-value if w >> 15 else value)
    return values


def row(f, archive, key, time, group):
    entry = archive.getinfo(key + ".npy")
    assert entry.compress_type == zipfile.ZIP_STORED
    f.seek(entry.header_offset + 26)
    name_len, extra_len = struct.unpack("<HH", f.read(4))
    f.seek(entry.header_offset + 30 + name_len + extra_len)
    assert f.read(8) == b"\x93NUMPY\x01\x00"
    n = struct.unpack("<H", f.read(2))[0]
    header = ast.literal_eval(f.read(n).decode("ascii"))
    count, groups, dim = header["shape"]
    assert dim == D and time < count and group < groups
    assert header["descr"] == "<u2" and not header["fortran_order"]
    f.seek((time * groups + group) * dim * 2, 1)
    raw = f.read(2 * dim)
    return bf16(struct.unpack("<128H", raw)),raw


def dot(a, b):
    return sum(x*y for x, y in zip(a,b))


def project(x, basis):
    coords = [dot(col, x) for col in zip(*basis)]
    residual = [v*S*S - dot(b,coords) for b,v in zip(basis,x)]
    return coords,residual


def half(value):
    return struct.unpack("<e", struct.pack("<H", value))[0]


def enclosing16(x, up, square=False):
    def accept(word):
        y = Fraction(half(word))
        return (y*y >= x and y >= 0) if square else (y >= x if up else y <= x)
    nearest = struct.unpack("<H", struct.pack("<e", math.sqrt(x) if square else float(x)))[0]
    if not accept(nearest):
        nearest += 1 if up != bool(nearest & 0x8000) else -1
    assert accept(nearest)
    return nearest


def dec(q):
    return Decimal(q.numerator)/Decimal(q.denominator)


def replay(basis, capture):
    raw = basis.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == "da13c99cb2099638c414d0555f9f21d957a0365ec0b4c8d2dda4284404e64a37"
    B = list(struct.iter_unpack("<31h", raw))
    columns = list(zip(*B))
    C = [[(2*S*S if i==j else 0) - dot(u,v) for j,v in enumerate(columns)] for i,u in enumerate(columns)]
    result=[]
    with zipfile.ZipFile(capture) as archive, capture.open("rb") as f:
        for t, start in ((0,0),(383,65392)):
            keys=[row(f,archive,"k",i,0)[0] for i in range(start,start+16)]
            kr=[project(k,B) for k in keys]
            bounds = [[enclosing16(Fraction(ext(c),WORD_SCALE*S),up) for c in zip(*[r[0] for r in kr])] for ext,up in ((min,False),(max,True))]
            radius = enclosing16(Fraction(max(dot(r,r) for _,r in kr),(WORD_SCALE*S*S)**2),True,square=True)
            header=struct.pack("<64H",*bounds[0],*bounds[1],radius,0)
            gaps=[]; qbytes=b""
            for h in range(4):
                q,qraw=row(f,archive,"q",t,h)
                qbytes+=qraw
                bq,rq=project(q,B)
                cbq=[dot(line,bq) for line in C]
                best = max(dot(q,k) for k in keys)
                for k,(bk,rk) in zip(keys,kr):
                    assert dot(q,k)*S**4 == dot(cbq,bk)+dot(rq,rk)
                proj=sum(Fraction(c,WORD_SCALE*S**3)*Fraction(half(bounds[int(c>=0)][i])) for i,c in enumerate(cbq))
                with localcontext() as ctx:
                    ctx.prec=110
                    cap=(dec(proj)+Decimal(dot(rq,rq)).sqrt()*Decimal(half(radius))/Decimal(WORD_SCALE*S*S))/Decimal(D).sqrt()
                    exact=Decimal(best)/Decimal(WORD_SCALE**2)/Decimal(D).sqrt()
                    assert cap>=exact
                    gaps.append([float(cap),float(exact),float(cap-exact)])
            result.append(dict(offset=t,first_key=start,header_hex=header.hex(),query_sha256=hashlib.sha256(qbytes).hexdigest(),cap_max_gap=gaps))
    return result

if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("basis",type=Path)
    parser.add_argument("capture",type=Path)
    print(json.dumps(replay(**vars(parser.parse_args())),indent=2))
