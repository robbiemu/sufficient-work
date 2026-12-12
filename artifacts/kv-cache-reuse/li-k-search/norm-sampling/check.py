"""Standard-library finite checks for the norm code, probabilities and FP32 bounds."""
from __future__ import annotations

from fractions import Fraction as F
import json
import hashlib
import math
import random

from weights import K, LOG160_UPPER, PAGE, ZERO_CODE, exact_dyadic_grid, extrema_counts, units, upper_code, weight_units, wide_prefix


def exp_lower(x, terms=40):
    term = total = F(1)
    for j in range(1, terms + 1):
        term *= x / j
        total += term
    return total


def check_constants():
    delta = F(1, 16384)
    eta = F(1, 2**24)
    kap = F(63, 62)
    assert F(65, 64) / (1 - F(1, 4096)) < kap
    # Positive Taylor partial sums bound exp(x) below, avoiding rounded risk decisions.
    assert exp_lower(LOG160_UPPER) > 160
    probabilities = {}
    for l, t, risk in ((4608, F(6, 125), F(48553, 10**6)), (8192, F(19, 500), F(26125, 10**6))):
        exponent = l * t * t / (2 * (K + (K + 1) * t / 3))
        assert 8 / exp_lower(exponent) < risk < F(1, 20)
        probabilities[str(l)] = 8 * math.exp(-float(exponent))
    sub = F(1820, 10**6)
    assert 128 * 441 * K * (1 + delta) / 2**34 < sub**2
    pure = F(6, 125) + delta*K + (1+delta)*K/2**24 + sub
    assert pure < F(49882, 10**6)
    assert K / (441 * (1-delta)) < F(4781, 10**5)**2
    assert K / 4096 < F(1, 20)**2
    f, b = F(1008033, 10**6), F(8309, 10**6)
    assert kap / (1-eta) < f**2
    assert (F(1, 4096)+(kap-1)/2)**2 < b*b*(1-eta)
    sub = F(2774, 10**6)
    assert 128*1024*K / 2**34 < sub**2
    assert b+f*(F(19, 500)+K/2**24+sub) < F(1, 20)
    assert (F(1, 20)-b)**2 > f*f*K/1024
    assert F(499, 10000)+(1+F(499, 10000))/2**24 + F(12, 2**17) < F(1, 20)
    assert F(49999, 10**6)+(1+F(49999, 10**6))/2**24 < F(1, 20)
    t = F(1, 25)
    exponent = 9216*t*t / (2*(1+F(331,10)*t/3))
    assert 8/exp_lower(exponent) < F(49, 1000)
    assert 128*(21*F(1001, 1000))**2/2**34 < F(1815, 10**6)**2
    assert t+K/128+(1+t)/2**24+F(1815, 10**6) < F(497, 10000)
    probabilities["9216_ordinary_clipped"] = 8 * math.exp(-float(exponent))
    return probabilities


def check_codes():
    native = [w for w in range(65536) if ((w >> 7) & 255) < 255]
    den = 2**258 * math.lcm(*range(128, 256))
    for word in native:
        v = abs(units(word))
        assert weight_units(upper_code(v*v)) == 128*v
    rng = random.Random(20261212)
    energies = [sum(units(rng.choice(native))**2 for _ in range(128)) for _ in range(1024)]
    energies += [0, 1, 2, 3, 5, 128 * units(0x7f7f)**2]
    for t in range(0, 265):
        n = (1 << t)**2
        energies.extend([n - 1, n, n + 1])
    for energy in energies:
        code = upper_code(energy)
        s = weight_units(code)
        assert 128**2 * energy <= s*s <= 129**2 * energy
        if energy == 0:
            assert code == ZERO_CODE
        else:
            if code > 0:
                assert weight_units(code-1)**2 < 128**2 * energy
            assert (den * F(128, s)).denominator == 1
    return {"finite_scalar_words": len(native), "vector_or_boundary_energies": len(energies),
            "common_unit_denominator_bits": den.bit_length()}


def check_rank():
    rng = random.Random(9301)
    s = [rng.choice([0, 0, 1, 3, 5, 12]) for _ in range(259)]
    packed = wide_prefix(s, 3)
    def prefix(i):
        page, off = divmod(i, PAGE)
        start = page * 3
        return int.from_bytes(packed[start:start+3], "little") + sum(s[i-off:i])
    assert all(prefix(i) == sum(s[:i]) for i in range(len(s)+1))
    checked = 0
    # The split ranges force actual endpoint pages and include repeated zero-weight rows.
    for lo, hi, cap in ((0, 2, 1), (2, 65, 3), (65, 91, 2), (91, 195, 1), (195, 259, 4)):
        seen = [0] * (hi-lo)
        for ticket in range(cap*(prefix(hi)-prefix(lo))):
            target = prefix(lo)+ticket//cap
            left, right = lo, hi
            while left < right:
                middle = (left+right)//2
                if prefix(middle+1) > target:
                    right = middle
                else:
                    left = middle+1
            seen[left-lo] += 1
            checked += 1
        assert seen == [cap*x for x in s[lo:hi]]
    # One-proposal mass and geometric conditioning with synthetic rational scores.
    c = [F(1), F(1), F(1, 2), F(1, 4)]
    w = [F(1), F(2, 3), F(1, 3), F(1, 8)]
    s = [0, 1, 3, 4]
    B, Z = sum(x*y for x,y in zip(c,s)), sum(x*y for x,y in zip(w,s))
    per_proposal = [x*y/B*(z/x) for x,y,z in zip(c,s,w)]
    assert [p / sum(per_proposal) for p in per_proposal] == [z*y/Z for z,y in zip(w,s)]
    assert B/Z < 4
    return checked


def fpvalue(bits):
    exp, frac = divmod(bits, 1 << 23)
    if exp == 0:
        return F(frac, 2**149)
    return (2**23 + frac) * F(2)**(exp-150)


def clipped_fp32(x):
    sign = (1 << 31) if x < 0 else 0
    x = min(abs(x), F(255) * 2**120)
    low, high = 0, 0x7f7f0000
    while low < high:
        mid = (low + high + 1)//2
        if fpvalue(mid) <= x:
            low = mid
        else:
            high = mid - 1
    if x == fpvalue(low):
        return sign | low
    d0, d1 = x-fpvalue(low), fpvalue(low+1)-x
    return sign | (low + int(d1 < d0 or (d1 == d0 and low & 1)))


def check_fp():
    maxbf = F(255)*2**120
    cases = [(F(0),0), (F(1, 2**150),0), (F(3,2**150),2),
             (F(-3,2**150),0x80000002), (F(1,2**126),0x00800000),
             ((fpvalue(0x007fffff)+fpvalue(0x00800000))/2,0x00800000),
             (maxbf,0x7f7f0000), (4*maxbf,0x7f7f0000), (-4*maxbf,0xff7f0000)]
    for x, expected in cases:
        assert clipped_fp32(x) == expected
    # Unlike fixed dyadic batch means, a tilted one-draw mean can be subnormal
    # and off the FP32 lattice even with represented word values.
    a = F(1, 2**133)
    x = a / 100000
    assert 0 < x < F(1, 2**126) and (x * 2**149).denominator != 1
    assert abs(fpvalue(clipped_fp32(x)) - x) <= F(1, 2**150)
    assert extrema_counts(0, 0, True) == (0, None, None, None)
    assert extrema_counts(0, 0, False)[-1] == 8192
    return len(cases)


def check_scalar():
    from decimal import Decimal as D, localcontext
    C2 = 128 * 2**532
    with localcontext() as ctx:
        ctx.prec = 180
        C = D(C2).sqrt()
        for j in (0, 1, 2, 65535, 65536, 12345678):
            cut = math.isqrt(C2 * j*j) // 65536
            assert cut == int(C*j/D(65536))
            assert (cut*65536)**2 <= C2*j*j < ((cut+1)*65536)**2
        # Occupied-cell replay, with an unreachable tail, a zero-valued maximum,
        # nonuniform values and both separately rebased scalar sums.
        dots = [0, -int(C*D('0.7')), -int(C*D('1.9')), -int(C*D(20000))]
        weights = [0, 2, 5, 40]
        def lower(channel):
            active = [i for i,s in enumerate(channel) if s]
            m = max(dots[i] for i in active)
            lo, hi = min(channel[i] for i in active), max(channel)
            H = len(dots).bit_length() + (math.ceil(math.log2(hi/lo))) + 20
            unit = 2**(2*H + 24)
            total = D(0)
            for i in active:
                gap = D(m-dots[i]) / C
                if gap > H:
                    continue
                j = max(1, int((gap * 65536).to_integral_value(rounding='ROUND_CEILING')))
                coeff = int(((-D(j)/65536).exp()*unit).to_integral_value(rounding='ROUND_FLOOR'))
                total += D(channel[i]*coeff) / unit
            actual = sum(D(channel[i])*(D(dots[i]-m)/C).exp() for i in active)
            assert (1-D(2)**-15)*actual <= total <= actual
            return m,total,actual
        m,dlo,d = lower([1]*len(dots))
        mp,zlo,z = lower(weights)
        gap = D(m-mp)/C
        scalar = (-gap).exp()
        unit = 2**(2*(len(dots).bit_length()+277)+24)
        elo = (scalar*unit).to_integral_value(rounding='ROUND_FLOOR')/unit
        R = scalar*z/d
        Rhat = elo*zlo/dlo
        assert abs(Rhat/R-1) <= D(2)**-14
        g = 2**1000
        assert g*g >= C2 * (len(dots).bit_length()+277)**2
        # Verify every actual native-size cut against an independent decimal log.
        checked = 0
        for octaves in (37, 39):
            cuts, tickets = exact_dyadic_grid(octaves)
            for index, cut in enumerate(cuts, 1):
                k, j = divmod(index, 64)
                knot = D(1-j/128) / D(2)**k
                ideal = -knot.ln()
                assert ideal <= D(cut)/C <= ideal + D(1)/4096
                checked += 1
            assert tickets[0] == 2**(octaves+7) and len(tickets) == 64*octaves
        return {"normalizer_relative_error": float(abs(Rhat/R-1)), "large_gap_bit_length": g.bit_length(),
                "integer_quantized_grid_cuts": checked}


def check_example():
    # All zero native keys give flat exact scores, and zero duplicates own no
    # norm tickets. This exercises the actual two dyadic-ticket issuer budgets.
    result = {}
    for l in (4608, 8192):
        rng = random.Random(20261212+l)
        pos = sum(rng.getrandbits(2) == 0 for _ in range(l))
        estimate = F(4, 3) * F(2*pos-l, l)
        bits = clipped_fp32(estimate)
        out = (-1 if bits >> 31 else 1) * fpvalue(bits & 0x7fffffff)
        error2 = (out+F(2,3))**2 / F(10,3)
        assert error2 < F(1, 20)**2
        words = bits.to_bytes(4, 'little')+bytes(127*4)
        result[str(l)] = {"positive_draws": pos, "return_fp32_words_sha256": hashlib.sha256(words).hexdigest(),
                          "normalized_error": math.sqrt(float(error2))}
    return result


if __name__ == "__main__":
    print(json.dumps({"risks": check_constants(), "norms": check_codes(), "tickets": check_rank(),
                      "fp32_cases": check_fp(), "scalar": check_scalar(), "flat_native_example": check_example()},
                     indent=2, sort_keys=True))
