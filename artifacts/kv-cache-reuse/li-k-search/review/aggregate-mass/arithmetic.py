"""Independent finite arithmetic, causal block writer and 128-byte codecs for the review."""
from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from functools import lru_cache
from hashlib import sha256
from math import gcd, isqrt
import struct
import zlib

import numpy as np


D = 128
ROW = 256
T = 1 << 53
I64 = (1 << 63) - 1
PRECISION = 224
ONE = 1 << PRECISION


def digest(data):
    return sha256(data).hexdigest()


def ids_digest(ids):
    return digest(np.array(ids, dtype="<u4").tobytes())


def pad(data):
    return data + bytes(-len(data) % D)


def upward(num, den):
    return -((-num) // den)


def bf_units(word):
    sign, raw = divmod(word, 1 << 15)
    exponent, fraction = divmod(raw, 128)
    if exponent == 255:
        return None
    amount = fraction if exponent == 0 else (128 + fraction) << (exponent - 1)
    return -amount if sign else amount


UNITS = tuple(map(bf_units, range(65536)))
VAL = np.array([(-1000 if v is None else ((v & -v).bit_length()-134 if v else 500)) for v in UNITS])


def grid(words):
    i = int(VAL[words].min())
    assert i != -1000
    return 127 if i == 500 else i


@lru_cache(maxsize=32)
def lattice(e):
    step = 1 << (e+133)
    # Reserve INT64_MIN as the unsupported-word sentinel.
    return np.array([v//step if v is not None and v % step == 0 and abs(v//step) <= I64 else -I64-1
                     for v in UNITS], dtype=np.int64)


def decode(words, e):
    values = lattice(e)[words]
    assert np.all(values != -I64-1)
    return values


def cheap_dot(left, right):
    bound = left.shape[-1] * int(np.abs(left).max()) * int(np.abs(right).max())
    if bound > I64:
        return left.astype(object) @ right.astype(object)
    return left @ right


class ExpFloors:
    """Independent 224-bit intervals, direct Decimal.exp for each radix-128 digit.

    x = gap * 2**(exp-4) * sqrt(2). Decimal sqrt and exp are correctly
    rounded; adjacent decimal endpoints, directed conversion and outward
    products enclose T exp(-x). No subject dyadic table or tanh/exp code.
    """
    def __init__(self, exp):
        self.exp = exp
        self.floor = lru_cache(maxsize=110000)(self._floor)

    @lru_cache(maxsize=None)
    def factor(self, digit, power):
        with localcontext(prec=105) as ctx:
            m = Decimal(digit) * Decimal(2)**(self.exp-4+power)
            lo = ctx.next_minus(ctx.next_minus(m)*ctx.next_minus(ctx.sqrt(Decimal(2))))
            hi = ctx.next_plus(ctx.next_plus(m)*ctx.next_plus(ctx.sqrt(Decimal(2))))
            if lo >= PRECISION:
                # exp(-lo) < 2**-PRECISION, including arbitrarily wide gaps.
                return 0, 1
            lower = ctx.next_minus(ctx.exp(-hi))
            upper = ctx.next_plus(ctx.exp(-lo))
            left = int(ctx.next_minus(lower*ONE).to_integral_value(rounding=ROUND_FLOOR))
            right = int(ctx.next_plus(upper*ONE).to_integral_value(rounding=ROUND_CEILING))
            return max(0, left), min(ONE, right)

    def _floor(self, gap):
        if gap <= 0:
            return T
        original = gap
        lower = upper = ONE
        power = 0
        while gap:
            gap, digit = divmod(gap, 128)
            if digit:
                l, u = self.factor(digit, power)
                lower = lower*l >> PRECISION
                upper = upward(upper*u, ONE)
            power += 7
        a, b = lower >> (PRECISION-53), upper >> (PRECISION-53)
        assert a == b, (self.exp, original, a, b)
        return a

    def ticks(self, maximum, scores):
        return np.fromiter((self.floor(maximum-int(v)) for v in scores), dtype=np.int64, count=len(scores))


def pack(codes, width):
    bits = ((codes.reshape(-1,1) >> np.arange(width)) & 1).astype(np.uint8)
    return np.packbits(bits.ravel(), bitorder="little").tobytes()


def sequential(raw):
    enc = zlib.compress(raw, 9)
    if D+len(pad(enc)) >= len(pad(raw)):
        return pad(raw)
    payload = struct.pack("<QQ", len(raw), len(enc))
    assert zlib.decompress(enc) == raw
    return pad(payload)+pad(enc)


@dataclass
class Block:
    lo: np.ndarray
    span: np.ndarray
    code: np.ndarray
    endpoint: bytes
    hiwire: bytes
    lowire: bytes
    nibble: bytes
    mean: dict
    radius: dict


def block_writer(words, k):
    # Probe future independence by taking extrema and means only on one sealed slice.
    lo = k.min(0)
    high = k.max(0)
    span = high-lo
    idx = np.arange(D)
    ep = words[k.argmin(0), idx].astype("<u2").tobytes()+words[k.argmax(0), idx].astype("<u2").tobytes()
    fine = np.minimum(15, (16*(k-lo))//np.maximum(1,span))
    means, radii = {}, {}
    for b, code in ((4, fine//4), (16, fine)):
        den = np.maximum(span,1)
        # Native captures fit before the first matrix product.
        assert 1024*D*int(den.max()) < I64
        scaled = 256*(2*b*(k-lo) - (2*code+1)*span)
        sm = scaled.sum(0)
        center = (2*sm + D*den)//(2*D*den)
        approx = (2*scaled+den)//(2*den)-center
        gram = cheap_dot(approx.T,approx)
        gram2 = cheap_dot(gram,gram)
        bound = max(sum(abs(int(t)) for t in row) for row in gram2)
        below = isqrt(isqrt(bound))
        R = below + int(below**4 < bound) + 64
        assert R < 65536 and max(np.abs(center)) <= 256
        radii[b], means[b] = R, center
    return Block(lo,span,fine,ep,pack(fine//4,2),pack(fine%4,2),pack(fine,4),means,radii)


def writer_layout(blocks, prefix_grid):
    num = len(blocks)
    hdr = pad(struct.pack("<4sIh", b"LP01", D*num, prefix_grid))
    variant = {
        "planes": hdr+b"".join(b.endpoint+b.hiwire+b.lowire for b in blocks),
        "nibbles": hdr+b"".join(b.endpoint+b.nibble for b in blocks)}
    costs = {k: sequential(v) for k,v in variant.items()}
    best = min(costs, key=lambda k: len(costs[k]))
    bodies, lengths = [], []
    for b in blocks:
        high = b.endpoint+b.hiwire
        enc = zlib.compress(high,9)
        shorter = len(pad(enc)) < len(high)
        lengths.append(len(enc) if shorter else 0)
        bodies.append(pad(enc) if shorter else high)
    directory = pad(np.array(lengths,dtype="<u2").tobytes())
    indexed = hdr+directory+b"".join(w+b.lowire for w,b in zip(bodies,blocks))
    return {"best":best, "best_B":len(costs[best]), "best_sha256":digest(costs[best]),
            "prefix_high_B":len(hdr)+len(directory)+sum(map(len,bodies)), "lazy_sha256":digest(indexed),
            "directory_B":len(directory), "high_B":sum(map(len,bodies)), "occupied_B":len(indexed)}


def summary_wire(blocks, bins):
    h = pad(struct.pack("<4sHHI",b"SM01",bins,D,len(blocks)))
    return (h + b"".join(b.mean[bins].astype("<i2").tobytes() for b in blocks)
            + pad(np.array([b.radius[bins] for b in blocks],dtype="<u2").tobytes()))


def scalar_norms(words):
    e = grid(words)
    v = decode(words, e)
    if D*int(np.abs(v).max())**2 <= I64:
        energies = np.sum(v*v,axis=1)
    else:
        w = v.astype(object)
        energies = (w*w).sum(1)
    codes, norms = [], []
    for row_energy in energies:
        val = int(row_energy) << (2*(e+133))
        if val == 0:
            codes.append(65535)
            norms.append(0)
            continue
        t = (val.bit_length()-1)//2
        if t >= 7:
            s = 1 << (t-7)
            sig = isqrt(val)//s
            sig += (s*sig)**2 < val
        else:
            target = val << (2*(7-t))
            sig = isqrt(target)
            sig += sig*sig < target
        if sig == 256:
            sig,t = 128,t+1
        unit_norm = sig << t
        assert (val << 14) <= unit_norm**2 and 128**2*unit_norm**2 <= 129**2*(val << 14)
        codes.append(128*t+sig-128)
        norms.append(unit_norm)
    common_unit = max(1,gcd(*norms))
    compact = [v//common_unit for v in norms]
    return np.array(codes,dtype="<u2"), np.array(compact,dtype="i8" if max(compact)<=I64 else object), common_unit


def fp32_nearest(numerator, denominator):
    """Integer arithmetic, one rounding of an exact rational including ties/subnormals."""
    sign = (1<<31) if numerator < 0 else 0
    p = abs(numerator)
    if not p:
        return 0
    e = p.bit_length()-denominator.bit_length()
    if (p << max(0,-e)) < (denominator << max(0,e)):
        e -= 1
    u = max(-149,e-23)
    a,b = (p << max(0,-u)), (denominator << max(0,u))
    q,r = divmod(a,b)
    q += 2*r>b or (2*r==b and q % 2)
    if q == 1<<24:
        q,u = q>>1,u+1
    if q == 0:
        return 0
    if u == -149 and q < 1<<23:
        return sign | q
    assert (1<<23)<=q<(1<<24)
    return sign | ((u+23+127)<<23) | (q-(1<<23))


def issued(value_rows, ticks):
    e = grid(value_rows)
    v = decode(value_rows,e)
    a = sum(map(int,ticks))
    assert a > 0
    num = ticks.astype(object) @ v
    words = [fp32_nearest(int(x)<<max(0,e),a<<max(0,-e)) for x in num]
    return np.array(words,dtype="<u4")


def tape(layer, n, pool):
    words = [int.from_bytes(sha256(f"local-envelope-v1/{layer}/{n}/{i}".encode()).digest()[:8],"big") >> 11
             for i in range(pool)]
    raw = bytearray()
    bits = held = 0
    for u in words:
        held |= u << bits
        bits += 53
        while bits >= 8:
            raw.append(held & 255)
            held >>= 8
            bits -= 8
    if bits:
        raw.append(held)
    wire = pad(bytes(raw))
    return np.asarray(words,dtype=np.int64)+1, wire
