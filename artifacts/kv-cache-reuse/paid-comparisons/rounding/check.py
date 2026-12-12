"""From repo root, run with assertions and the pinned interpreter. No file writes."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import isqrt
from pathlib import Path
import struct
import sys

import numpy as np

if not __debug__:
    raise RuntimeError('enable assertions')
P = Path("artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query")
sys.path.insert(0, str(P.resolve()))
from range_tree import Writer
from terminal import fp32_word

rho, eps = F(1, 90), F(1, 1 << 23)
c = 1 - rho - eps
k2, bound = F(1, 1 << 17), F(1439, 100000)
assert 90**2 < 8**2 * 128 < 96**2
assert eps < F(35, 100000)**2
assert (rho + F(35, 100000)) / c < F(1159, 100000)
assert k2 < c * F(28, 10000)**2
assert F(1159, 100000) + F(28, 10000) == bound < F(144, 10000)
a = F(1, 1 << 133)
eta = a / 65536
assert 3 * eta/a < bound**2 and F(1, 128) < bound
assert k2 < (bound - F(1, 128))**2
assert 128 * (eta/16)**2 < eta**2
# Old zero guard can fail the tighter target even with exact input.
o = a / 2048
assert o == 2 * (a/4096) > 2 * eta
assert o**2 / (a*a/2048) == F(1, 2048) > F(144, 10000)**2
for t in (0, 128, 705):
    L = 162 + 3*t
    s = isqrt((1 << (2*L)) // 128)
    assert s*s*128 < 1 << (2*L) < (s+1)**2*128
    assert F(256 << (3*t), 1 << L) == eta/32 == F(1, 1 << 154)
print("certified constants, finer guard, old-guard witness, dyadic scales")

@cache
def exp_bounds(d):
    """Enclose exp(-x) via reciprocal of a positive series. Here 0 <= x <= 32."""
    U = 1 << 196
    # x = d / (2^266 sqrt(128)). Bound x in [r/U, (r+1)/U].
    r = isqrt((d*U)**2 >> 539)
    assert 0 <= d and r + 1 <= 32 * U
    low = high = left = right = U
    for i in range(1, 193):
        left = (left*r) // (U*i)
        right = -(-(right*(r+1)) // (U*i))
        low += left
        high += right
    # Positive tail has ratio at most 32/193 < 1/2, so is below the last term.
    return F(U, high+right), F(U, low)

@cache
def f32(word):
    return F(struct.unpack("<f", struct.pack("<I", word))[0])

def units(word):
    x = f32(int(word) << 16) / a
    assert x.denominator == 1
    return int(x)

def check_head(query, keys, values, answer):
    out, receipt = answer
    n = len(keys)
    p = n.bit_length() + 24
    h = 1 << 263
    dots = [query*k for k in keys]
    d = [max(dots)-t for t in dots]
    assert int(receipt["maximum"]) == max(dots)
    bins = [i//h for i in d]
    counts = Counter(j for j in bins if j < 96*p)
    assert list(sorted(counts.items())) == [(j, m) for j, m, _ in receipt["bins"]]
    assert receipt["tail"] == n-sum(counts.values())
    assert receipt["calls"] == 530 + min(1+max(bins), 96*p)
    w = {j: F(u, 1 << p) for j, _, u in receipt["bins"]}
    for j, wj in w.items():
        lo, hi = exp_bounds((j+1)*h)
        assert 0 <= wj <= lo <= hi <= wj + F(2, 1 << p)
    weights = [w.get(j, F(0)) for j in bins]
    lows, highs = zip(*map(exp_bounds, d))
    for t, lo, hi in zip(weights, lows, highs):
        assert 0 <= t <= lo <= hi and hi-t <= rho*lo + F(2, 1 << p)
    mass = sum(weights)
    assert mass == F(int(receipt["weighted_count"], 16), 1 << p)
    assert mass >= c*sum(highs) > 0
    energy = approx = residual2 = rounded2 = 0
    for word, v in zip(map(int, out.view("<u4")), zip(*values), strict=True):
        y = sum(t*z for t,z in zip(weights,v))/mass
        x = f32(word)/a
        rank = word & 0x7fffffff
        assert word == (rank | (1 << 31) if y < 0 and rank else rank)
        for other in (rank-1, rank+1):
            if other >= 0:
                alt = abs(f32(other)/a-abs(y))
                assert abs(x-y) < alt or abs(x-y) == alt and rank % 2 == 0
        if not any(v):
            continue
        energy += sum(lo*z*z for lo,z in zip(lows,v))
        approx += sum(t*z*z for t,z in zip(weights,v))/mass
        rounded2 += (x-y)**2
        # Bound |sum w_i(x - v_i)| coordinatewise with exact rational endpoints.
        r = sum(lo*(x-z) for lo,z in zip(lows,v))
        err = sum((hi-lo)*abs(x-z) for lo,hi,z in zip(lows, highs, v))
        residual2 += (abs(r)+err)**2
    assert c * sum(highs) * approx <= energy
    assert rounded2 <= k2*approx
    assert residual2 <= bound**2 * sum(lows)*energy
    if energy == 0:
        assert not out.view("<u4").any()
    return (energy>0, approx>0)

def exercise(name, k, v, query):
    keys = list(map(units,k[:,0]))
    values = [tuple(map(units,row)) for row in v]
    writer = Writer()
    writer.extend(k,v)
    reader = writer.reader()
    original = reader.ge
    @cache
    def full(selected):
        return len(selected), tuple(sum(values[i][j] for i in selected) for j in range(128))
    def checked(q,t):
        assert not any(q[1:])
        reply = original(q,t)
        assert reply == full(tuple(i for i,z in enumerate(keys) if q[0]*z >= t))
        return reply
    reader.ge = checked
    answers = reader.query(query)
    states = [check_head(units(q[0]),keys,values,r) for q,r in zip(query,answers,strict=True)]
    print(name, len(answers)*128, 'FP32 words,', reader.cost()['ranges'], 'exact ge replies,', states)
    return states

k = np.zeros((32,128), dtype="<u2")
# 12p = 360 here. Includes a row at the omitted-tail boundary and a zeroed bin.
k[:,0] = np.tile([0,0xbe00,0xbe80,0xbec0,0xc3b4,0xc3b3,0xbd80,0xbd00], 4)
q = np.zeros((3,128), dtype="<u2")
q[:,0] = [0x3f80,0xbf80,0]
v = np.zeros_like(k)
v[:,0] = np.tile([0x7f7f,0xff7f,1,0x8001,0xbf80,0x3f80,0x8000,0],4)
v[:,1] = np.tile([0x8001,1,1,1,1,1,1,1],4)
v[1::2,2] = 0xbf80
assert exercise('signed',k,v,q) == [(True,True)]*3
v[:] = 0
v[4,0] = 1
assert exercise('tail only',k,v,q[:1]) == [(True,False)]
v[:] = 0x8000
assert exercise('zero',k,v,q[:1]) == [(False,False)]
for sign in (-1,1):
    assert fp32_word(sign,1<<150) == 0
    assert fp32_word(3*sign,1<<150) == (2 if sign > 0 else 0x80000002)
assert (a/(1<<17))**2 == k2*a*a/(1<<17)
print("canonical zero, odd subnormal ties, attained subnormal rounding bound")
