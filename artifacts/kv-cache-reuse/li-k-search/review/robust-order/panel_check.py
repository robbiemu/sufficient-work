"""Independent 34-bit directed dense uniform-output test on all registered synthetic heads."""
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import json
from math import isqrt

import numpy as np

from backing import SUBJECT, bill, detached, reader, storage
from panel import noisy, isotropic
from chain_replay import fixture, queries as deliberate_queries

BITS = 34
GRID = 1 << BITS
GUARD = 81
ROOT_FLOOR = isqrt(128 << (2 * GUARD))
TARGET = (Fraction(39,1000), Fraction(1,20))


def integers(words, scale):
    physical = (words.astype("<u4") << 16).view("<f4").astype(np.float64)
    z = (physical * scale).astype(np.int64)
    assert np.array_equal(z / scale, physical)
    return z


def new_queries():
    rng = np.random.Generator(np.random.PCG64(80587))
    groups = {}
    for scale in (1,8,64):
        vectors = []
        for _ in range(4):
            signs = 2*rng.integers(0,2,128) - 1
            magnitudes = 2 + rng.integers(0,6,128)
            vectors.append(scale*signs*magnitudes)
        groups[f"signed_scale_{scale}"] = vectors
    return groups


@lru_cache(maxsize=150000)
def weights(distance, half=False):
    # Inputs are exact multiples of 2^-16 before 1/sqrt(128).
    denominator = 65536 * (2 if half else 1)
    if distance == 0:
        return GRID, GRID
    if distance >= (BITS + 1)*12*denominator:
        return 0, 1
    with localcontext() as c:
        c.prec = 52
        numerator = -Decimal(distance << GUARD)
        c.rounding = ROUND_FLOOR
        low = (numerator / Decimal(denominator * ROOT_FLOOR)).exp().next_minus() * GRID
        c.rounding = ROUND_CEILING
        high = (numerator / Decimal(denominator * (ROOT_FLOOR+1))).exp().next_plus() * GRID
        return int(low.to_integral_value(rounding=ROUND_FLOOR)), int(high.to_integral_value(rounding=ROUND_CEILING))


def bound_display(num, den, upper):
    scale = 10**9
    z = isqrt((num*scale*scale-1)//den)+1 if upper and num else isqrt(num*scale*scale//den)
    return f"{z//scale}.{z%scale:09d}"


def moment_intervals(ds, v, energy):
    levels, ix = np.unique(ds, return_inverse=True)
    table = np.asarray([weights(int(z)) for z in levels], dtype=np.int64)
    lo, hi = table[ix].T
    assert GRID*int(energy.sum()) < 2**63 and GRID*int(np.max(np.sum(abs(v),axis=0))) < 2**63
    return int(lo.sum()), int(hi.sum()), lo @ v, int(lo @ energy), int(hi @ energy)


def output_interval(moments, scaled_vector, denominator, vmax):
    dl, dh, nl, el, eh = moments
    sq_lo = sq_hi = 0
    for t, mx, estimate in zip(scaled_vector,vmax,nl,strict=True):
        center = abs(int(t)*dl - denominator*int(estimate))
        radius = (dh-dl)*(denominator*int(mx)+abs(int(t)))
        sq_lo += max(0,center-radius)**2
        sq_hi += (center+radius)**2
    den_lo, den_hi = denominator**2*dl*el, denominator**2*dh*eh
    result = []
    for target in TARGET:
        over = sq_lo*target.denominator**2 > den_hi*target.numerator**2
        below = sq_hi*target.denominator**2 <= den_lo*target.numerator**2
        assert over != below
        result.append(over)
    return result, [bound_display(sq_lo,den_hi,False), bound_display(sq_hi,den_lo,True)]


def actual_words(x):
    # Dense value integers are in units of 1/4.
    fractions = [(4*float(z)).as_integer_ratio() for z in x.view("<f4")]
    unit = max(d for _,d in fractions)
    return [a*(unit//d) for a,d in fractions], unit


def compress(bounds):
    step = 1
    while int(max(bounds)) > 255*step:
        step *= 2
    return ((bounds+step-1)//step)*step


def geometry(k):
    residual = k[:,1:]-k[:,:1]
    widths = compress(k.max(axis=0)-k.min(axis=0))
    shear = compress(residual.max(axis=0)-residual.min(axis=0))
    old_order = np.argsort(np.sum(k,axis=1),kind="stable")
    old_min = np.full(128,4097,np.int64)
    old_max = -old_min
    for start in range(0,len(k)-1,1024):
        delta = np.diff(k[old_order[start:start+1025]], axis=0)
        magnitudes = abs(delta).max(axis=1)
        keep = magnitudes > 0
        if np.any(keep):
            num, den = delta[keep]*4096, magnitudes[keep,None]
            old_min = np.minimum(old_min, (num//den).min(axis=0))
            old_max = np.maximum(old_max, (-((-num)//den)).max(axis=0))
    return widths, shear, int(np.ptp(k[:,0])), old_min, old_max


def paid_pass(width, target):
    def accepts(tick):
        z = Fraction(tick,GRID)
        a = z*z + 2*target*z - 1
        return a >= 0 and 32768*a*a >= 1
    low, high = weights(width, half=True)
    assert accepts(low) == accepts(high)
    return accepts(low)


def check_mean_addresses(n, vectors, group, widths, shear, anchor_range):
    for target, tag in zip(TARGET,("039","050"),strict=True):
        acquired = set()
        group_dense = False
        result = group["targets"][tag]
        for q, published in zip(vectors,result["individual_heads"],strict=True):
            shear_width = int(abs(int(sum(q)))*anchor_range + abs(q[1:]) @ shear)
            raw_width = int(abs(q) @ widths)
            lines = {0,1}
            passed = paid_pass(shear_width,target)
            if not passed:
                lines.add(2)
                passed = paid_pass(min(shear_width,raw_width),target)
            if passed:
                lines.update((3,4,5,6))
            acquired.update(lines)
            group_dense |= not passed
            kv = 0 if passed else n*512
            assert published["cold"] == dict(key_read_B=kv//2,value_read_B=kv//2,
                index_read_B=128*len(lines),total_read_B=kv+128*len(lines))
        kv = 512*n if group_dense else 0
        assert result["four_head_shared"] == dict(key_read_B=kv//2,value_read_B=kv//2,
            index_read_B=128*len(acquired),total_read_B=kv+128*len(acquired))


def main():
    results = []
    counts = dict(heads=0, intervals=0, old=0, mean_039=0, mean_050=0,
                  uniform_above_039_among_intervals=0, uniform_above_050_among_intervals=0)
    for family, maker, sizes in (("cycle",fixture,(4096,16384,65536)), ("noise",noisy,(4096,16384,65536)),
                                 ("isotropic",isotropic,(4096,))):
        for n in sizes:
            rows = maker(n)
            pub = json.loads((SUBJECT/"receipts"/f"{family}-{n}.json").read_bytes())
            m = json.loads((SUBJECT/"receipts"/f"mean-{family}-{n}.json").read_bytes())
            assert sha256(rows.tobytes()).hexdigest() == pub['source_sha256'] == m['source_sha256']
            w = storage.Writer()
            for row in rows:
                w.append(row)
            k, v = integers(rows['key'],16384), integers(rows['value'],4)
            total = v.sum(axis=0)
            mean = np.asarray(total / (4*n), dtype="<f4")
            assert np.array_equal(mean.astype(np.float64)*(4*n),total)
            assert sha256(mean.tobytes()).hexdigest() == m["rounded_uniform_sha256"]
            energy, vmax = (v*v).sum(axis=1), np.max(abs(v),axis=0)
            widths, shear, anchor_range, old_low, old_high = geometry(k)
            if family == "cycle" and n == 65536:
                assert np.all(old_low == 0) and np.all(old_high == 4096)
                order = sorted(range(n),key=lambda i:(int(k[i,0]),int(k[i].sum()),i))
                steps = np.diff(k[order[:129]],axis=0)
                assert np.all(steps.diagonal()>0) and np.count_nonzero(steps)==128
            group = new_queries()
            if family == "cycle" and n == 65536:
                old = deliberate_queries()
                group["previous_deliberate"] = [np.array([x>>131 for x in old[name]],dtype=np.int64)
                                                for name in ("diffuse","concentrated","reverse","reverse_diffuse")]
            for name, qs in group.items():
                check_mean_addresses(n,qs,m["groups"][name],widths,shear,anchor_range)
                source, index = detached(w)
                for j,q in enumerate(qs):
                    paid = pub["groups"][name]["individual_heads"][j]
                    mean_group = m["groups"][name]
                    sc, ic = len(source.requests), len(index.requests)
                    emitted, details = reader.query(source,index,w.handle,tuple(int(a)<<131 for a in q))
                    assert details == paid["reader"]
                    assert sha256(emitted.tobytes()).hexdigest() == paid["dense_observer"]["output_FP32_sha256"]
                    assert bill(source.requests[sc:],index.requests[ic:]) == paid["cold"]
                    visiting = details["branch"] == "intervals"
                    old_accepts = int(np.where(q>=0,q*old_low,q*old_high).sum()) >= 0 or int(
                        np.where(q>=0,q*old_high,q*old_low).sum()) <= 0
                    assert old_accepts == (paid["previous"]["branch"] != "dense")
                    width = int(min(abs(int(sum(q)))*anchor_range + abs(q[1:]) @ shear, abs(q) @ widths))
                    score = k @ q
                    ds = score.max() - score
                    moments = moment_intervals(ds,v,energy)
                    over, bound = output_interval(moments,total,n,vmax)
                    actual, actual_bound = output_interval(moments,*actual_words(emitted),vmax)
                    assert actual == [False,False]
                    # The correction changed only the final formatting of the observer's span.
                    with localcontext() as c:
                        c.prec = 60
                        span = Decimal(int(ds.max())) / (Decimal(65536)*Decimal(128).sqrt())
                    assert round(float(span),6) == paid["dense_observer"]["score_span_approx"]
                    passes = []
                    for slot, tag in enumerate(("039","050")):
                        t = TARGET[slot]
                        p = paid_pass(width,t)
                        passes.append(p)
                        assert p == (mean_group["targets"][tag]["individual_heads"][j]["branch"] != "dense_after_width")
                        verification = mean_group["queries"][j]
                        assert (Decimal(verification["actual_uniform_RMS_lower"]) > Decimal(t.numerator)/t.denominator) == over[slot]
                        assert (Decimal(verification["actual_uniform_RMS_upper"]) <= Decimal(t.numerator)/t.denominator) != over[slot]
                    if name != "previous_deliberate":
                        counts["heads"] += 1
                        counts["intervals"] += visiting
                        counts["old"] += old_accepts
                        for t,p,b in zip(("039","050"),passes,over,strict=True):
                            counts["mean_"+t] += p
                            counts["uniform_above_"+t+"_among_intervals"] += visiting and b
                    results.append(dict(family=family,rows=n,group=name,head=j,original_uniform_RMS_bounds=bound,
                                        old_gate=bool(old_accepts), mean_gate=list(map(bool,passes)), interval=visiting,
                                        returned_RMS_bounds=actual_bound))
                assert bill(source.requests,index.requests) == pub["groups"][name]["new_four_head_shared"]
    print(json.dumps(dict(counts=counts,heads=results,weight_precision_bits=BITS),indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
