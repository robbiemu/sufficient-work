"""Check the two different directions of contract separation on actual cap8 calls.
Run from artifacts/kv-cache-reuse/li-k-search with Python 3.12 and NumPy.
Uses integer arithmetic throughout. No reader or author-check code is imported.
"""
import hashlib
import json
from math import isqrt
from pathlib import Path
import struct
import zlib
import numpy as np

ROOT = Path("seal-boundary")
TICK = 1 << 53
P = 260
F = 1 << P
H = 120


def sha(b):
    return hashlib.sha256(b).hexdigest()


def bf16(w):
    b = w.astype(np.int64)
    e = (b >> 7) & 255
    assert e.max() < 255
    m = (b & 127) + 128*(e != 0)
    m *= 1-2*(b >> 15)
    e = np.maximum(e, 1)-134
    unit = int(e[m != 0].min())
    assert int(e.max())-unit < 54
    return m << np.maximum(e-unit, 0), unit


def binary32_units(x):
    exponent = (x >> 23) & 255
    assert exponent < 255
    m = (x & 0x7fffff) + (int(exponent > 0) << 23)
    return (-m if x >> 31 else m) << max(0, exponent-1)


def product(a,b):
    return a[0]*b[0] >> P, (a[1]*b[1] + F-1) >> P


def factor(k):
    # Enclose exp(-2^k / sqrt(128)) in F-units. For z in [0,1],
    # 1-z <= exp(-z) <= 1/(1+z) <= 1-z+z^2. Square H times.
    assert P+k >= H
    l = isqrt((1 << (2*(P+k-H)))//128)
    u = l+1
    assert 0 <= l < u < F
    a = (F-u, F-l+((u*u + F-1)>>P))
    for _ in range(H):
        a = product(a,a)
    return a


def tickets(difference,e):
    # Independent byte-sliced products of positive dyadic intervals.
    tables=[]
    for shift in range(0,int(difference.max()).bit_length(),8):
        part=[(F,F)]
        for bit in range(8):
            x=factor(e+shift+bit)
            part += [product(y,x) for y in part]
        tables.append(part)
    out=[]
    for d in difference.tolist():
        f=(F,F)
        for tab in tables:
            f=product(f,tab[d&255])
            d >>= 8
        assert d==0 and f[0] >> (P-53) == f[1] >> (P-53)
        out.append(f[0] >> (P-53))
    return out


def bounds(a,b,c,d,sqrt=False):
    # Outward integer display at 10^-8.
    if sqrt:
        return isqrt(10**16*a//b), isqrt(10**16*c//d)+1
    return 10**8*a//b, (10**8*c+d-1)//d


def check(layer,pos):
    tag=f"layer-{layer:02}"
    with np.load(ROOT/"capture"/(tag+".npz")) as d:
        i=d["query_positions"].tolist().index(pos)
        n=pos+1
        k,ke=bf16(d["key_words"][:n])
        q,qe=bf16(d["query_words"][i,1])
        v,ve=bf16(d["value_words"][:n])
    assert int(np.abs(k).max())*sum(map(abs,q.tolist())) < 2**62
    dot=k @ q
    ticks=tickets(dot.max()-dot,ke+qe)
    total=sum(ticks)
    # All true unnormalized weights are in [ticks, ticks+1] at scale 2^53.
    # Use a common integer unit 2^-149 for BF16 values and returned binary32.
    shift=ve+149
    assert shift>=0 and max(ticks)==TICK
    # Bound each residual coordinate around its ticket-floor sum, using
    # sum_i |v_ij| + n |y_j| to pay for all ticket uncertainties.
    numerator=[]
    abs_sum=[]
    energy=width=0
    for col in v.T:
        xs=col.tolist()
        numerator.append(sum(a*x for a,x in zip(ticks,xs)) << shift)
        abs_sum.append(sum(map(abs,xs)) << shift)
        energy+=sum(a*x*x for a,x in zip(ticks,xs))
        width+=sum(x*x for x in xs)
    energy <<= 2*shift
    width <<= 2*shift
    assert energy>0
    home=ROOT/"results"/tag/"fine"
    book=json.loads((home/"receipt.json").read_bytes())
    data=(home/"addresses.zstreams").read_bytes()
    call,=[c for c in book["calls"] if c["position"]==pos]
    answers=[]
    for row in call["decisions"]:
        if row["method"]!="cap8":
            continue
        head=row["heads"][1]
        addr=row["diagnostic_address_streams"]["head1_retained_order"]
        off=addr["start_B"]
        ids=zlib.decompress(data[off:off+addr["payload_B"]])
        assert sha(ids)==addr["u32le_sha256"]==head["retained_ID_order_sha256"]
        keep=list(struct.unpack("<%dI"%addr["count"],ids))
        assert len(set(keep))==len(keep)==head["retained_rows"] and max(keep)<n
        retained=sum(ticks[j] for j in keep)
        assert retained==head["retained_lower_ticks"]>0
        miss=total-retained
        mass=bounds(miss,total+n,miss+n-len(keep),total)
        output=bytes.fromhex(head["FP32_words_little_endian_hex"])
        assert sha(output)==head["FP32_sha256"]
        lo=hi=0
        for j,word in enumerate(struct.unpack("<128I",output)):
            y=binary32_units(word)
            assert y
            minus,plus=sorted((binary32_units(word-1),binary32_units(word+1)))
            # Compare both representable midpoints exactly, including even ties.
            twice=sum(ticks[a]*int(v[a,j]) for a in keep) << (shift+1)
            l=(minus+y)*retained
            u=(plus+y)*retained
            assert l < twice < u or (twice in (l,u) and word%2==0)
            center=abs(numerator[j]-total*y)
            radius=abs_sum[j]+n*abs(y)
            lo+=max(0,center-radius)**2
            hi+=(center+radius)**2
        rms=bounds(lo,(total+n)*(energy+width),hi,total*energy,True)
        if row["criterion"]=="RMS_value":
            assert rms[1] < 5_000_000
            if layer==13:
                assert mass[0] > 2_500_000
        else:
            assert row["criterion"]=="mass_1_over_40" and mass[1]<2_500_000
            if layer==27:
                assert rms[0]>5_000_000
        answers.append(dict(criterion=row["criterion"],retained=len(keep),mass_x1e8=mass,
                            error_over_original_RMS_x1e8=rms,FP32_sha256=sha(output)))
    assert len(answers)==2
    return dict(layer=layer,position=pos,head=1,method="cap8",results=answers)


if __name__=="__main__":
    print(json.dumps([check(27,16580),check(13,16569)],indent=2))
