"""Independent finite common-tape law and directed geometric-gap checks."""
from collections import defaultdict
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import product


def joint_skip_law(n, p):
    out = defaultdict(Q)

    def step(prefix, mass):
        remain = n - len(prefix)
        out[prefix + (0,) * remain] += mass * (1-p)**remain
        for gap in range(remain):
            for label in (1, 2):
                step(prefix + (0,) * gap + (label,),
                     mass * (1-p)**gap * p / 2)

    step((), Q(1))
    return out


def test_common_tape():
    n = 5
    p = Q(1, 4)
    gap_law = joint_skip_law(n, p)
    assert sum(gap_law.values()) == 1
    for labels in product(range(3), repeat=n):
        direct_law = (1-p)**labels.count(0) * (p/2)**(n-labels.count(0))
        assert gap_law[labels] == direct_law
    print("two-head exact common-mark atoms:", len(gap_law))


def outward_power(s, j, bits):
    one = 1 << bits
    low = high = one
    low_base = high_base = one - (one >> s)
    while j:
        if j & 1:
            low = low * low_base >> bits
            high = min(one, (high * high_base + one-1) >> bits)
        j >>= 1
        if j:
            low_base = low_base**2 >> bits
            high_base = min(one, (high_base**2 + one-1) >> bits)
    return Q(low, one), Q(high, one)


def via_prefix(y, m, s):
    t = 2*m.bit_length()
    start = t
    while True:
        ylo = Q(y*(1 << (t+2)) // 1, 1 << (t+2))
        yhi = ylo + Q(1, 1 << (t+2))
        bits = t + (4*m-1).bit_length()
        left, right = 1, m+1
        while left < right:
            j = (left+right)//2
            lo, hi = outward_power(s, j, bits)
            if lo >= yhi:
                left = j+1
            elif hi < ylo:
                right = j
            else:
                break
        if left == right:
            return left, t-start
        t += 1
        assert t < 100


def test_gap_precision():
    replays = 0
    extra = 0
    for m in (3, 5, 11, 32):
        for s in (1, 2, 4):
            q = 1 - Q(1, 1 << s)
            cuts = [q**k for k in range(1, m+1)]
            for j, cut in enumerate(cuts, 1):
                bits = 2*m.bit_length() + (4*m-1).bit_length()
                lo, hi = outward_power(s, j, bits)
                assert lo <= cut <= hi
                error = Q(j-1, 1 << bits)
                assert max(cut-lo, hi-cut) <= error
            for top in range(1, 1024, 2):
                y = Q(top, 1024)
                if y in cuts:
                    continue
                actual, used = via_prefix(y, m, s)
                expect = next((j for j, cut in enumerate(cuts, 1) if cut < y), m+1)
                assert actual == expect
                extra = max(extra, used)
                replays += 1
    print("directed-gap checks:", replays, "largest extra precision:", extra)


def test_certificate():
    with localcontext() as ctx:
        ctx.prec = 64
        k, b, L = D(2**20), D(38), D(12)
        def kl(known, mean):
            return known*(known/mean).ln() - known + mean
        def endpoint(count, lower):
            a, z = (count/2, count) if lower else (count, 2*count)
            for _ in range(160):
                mid = (a+z)/2
                if (kl(count, mid) > L) == lower:
                    a = mid
                else:
                    z = mid
            return a if lower else z
        dlo = 1 + endpoint(k, True)
        dhi = 1+b+endpoint(k+b, False)
        dd = max(1+k-dlo, dhi-1-k)
        al = (2*L).sqrt()
        glow = ((-al+(al**2+4*(k-L/3)).sqrt())/2)**2
        gup = ((al+(al**2+4*(k+b+L/3)).sqrt())/2)**2
        zeta = (2*L*gup).sqrt() + 2*L/3
        radius = (dd+zeta+b)/dlo
        tol = D('.05')*((1+glow)/dhi).sqrt()
        assert radius < D('.013') < D('.049') < tol
        print("direct KL/quadratic radii at k=2^20:", float(radius), float(tol))


if __name__ == "__main__":
    test_common_tape()
    test_gap_precision()
    test_certificate()
