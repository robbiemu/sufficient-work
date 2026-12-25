"""Independent strict-head sign review at 40977a9 plus intake.sha256.

Run from the repository root with PYTHONPATH=. python3.11 -B PATH/independent.py.
Input generator and ledger are from the submitted signs script. Re-evaluate
all comparator calls including repeated ones against a fresh positive-series
exp enclosure. Additional controls exercise nonuniform ties and tiny tails.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
from random import Random

from scripts import exact_tc_t2_fallback as fb
from scripts import exact_tc_t2_signs as signs


@lru_cache(None)
def exp_bounds(z, bits):
    """Positive Taylor sum for exp(abs(z)), then invert and round outwards."""
    p, q = abs(z.numerator), z.denominator
    n = bits + 4 * ceil(abs(z)) + 1
    d = val = power = 1
    for i in range(1, n + 1):
        # Common denominator q**i i! and exact accumulated numerator.
        power *= p
        d *= q * i
        val = val * q * i + power
    # From the first omitted term onward each ratio is <=1/2.
    r = q * (n + 1)
    lo, hi, d = val * r, val * r + 2 * power * p, d * r
    if z >= 0:
        return (lo << bits) // d, -(-(hi << bits) // d)
    return (d << bits) // hi, -(-(d << bits) // lo)


@lru_cache(None)
def ratio(a, b, y, t, bits):
    # Direct p dot q - p_t - q_y + delta. No shift or residual simplification.
    p, q = ([exp_bounds(i, bits) for i in row] for row in (a, b))
    zp, zq = tuple(map(sum, zip(*p))), tuple(map(sum, zip(*q)))
    zlo, zhi = zp[0] * zq[0], zp[1] * zq[1]
    lo = (sum(x[0] * w[0] for x, w in zip(p, q, strict=True))
          - p[t][1] * zq[1] - q[y][1] * zp[1] + int(y == t) * zlo)
    hi = (sum(x[1] * w[1] for x, w in zip(p, q, strict=True))
          - p[t][0] * zq[0] - q[y][0] * zp[0] + int(y == t) * zhi)
    return lo, hi, zlo, zhi


stats = Counter()


def check(a, b, y, t, h, tau):
    a, b = tuple(a), tuple(b)
    got = fb.exact_decision(a, b, y, t, h, tau)
    if len(a) == 1 or h == 0:
        assert got == (tau < 0)
        stats["trivial"] += 1
        return got
    for bits in [96, 192, 1600]:
        lo, hi, zlo, zhi = ratio(a, b, y, t, bits)
        values = [h * x - tau * z for x in [lo, hi] for z in [zlo, zhi]]
        if min(values) > 0 or max(values) <= 0:
            assert got == (min(values) > 0), (a, b, y, t, h, tau)
            stats["separated/upper-equal at " + str(bits)] += 1
            return got
    # Prove equality via a separate quadratic expansion of the residual product.
    coeff = Counter()
    for i, x in enumerate(a):
        for j, w in enumerate(b):
            coeff[x + w] += h * (int(i == j) - int(i == t) - int(j == y)
                                 + int(y == t)) - tau
    assert all(v == 0 for v in coeff.values()) and not got
    stats["symbolic ties"] += 1
    return got


def run_checks():
    signs.exact_decision = check
    signs.checks()
    print("sign replay incl. duplicates", stats)
    stats.clear()
    for delta in [F(1, 1024), 0, F(-1, 1024)]:
        for cut in (F(1, 4) - F(1, 2**55), F(1, 4), F(1, 4) + F(1, 2**54)):
            check((0, -1 + delta, -1, 0), (0, -1, 0, -1), 0, 1, -1, cut)
    for cut in [F(1, 2**1600), F(1, 2**1200)]:
        check((0, 0), (0, -1000), 0, 0, 1, cut)
    for a in ((1024, F(4097, 4)), (1024, 1024)):
        check(a, (1024, 1024), 0, 0, 1, F(53, 100))
    check((F(1, 3),) * 3, (F(-1, 7),) * 3, 1, 2, F(2, 5), F(-2, 15))
    print("fallback hard controls", stats)
    stats.clear()
    for gap in (F(3, 4), 1):
        a = (0, 0, gap)
        lower_exp, _ = exp_bounds(gap, 96)
        assert lower_exp > 2 << 96
        for h in (-1, 1):
            early = signs.sign_screen(3, h, 0, 1, signs.table(a, 1, 1), a.__getitem__)
            assert early == ((h < 0) if gap == F(3, 4) else None)
            assert check(a, a, 0, 1, h, 0) == (h < 0)
    print("genuinely positive terms", stats)


def extra_checks():
    tested = 0
    for bits in [1, 2, 3, 4, 7, 8, 15, 16, 31, 32, 33, 63, 64, 127, 128]:
        for x in (0, F(1, 2**90), F(1, 3), F(63, 64), 1, F(65537, 65536),
                  F(bits, 2), bits - F(1, 5), bits, bits + F(1, 3)):
            lo, hi = fb._exp_neg(x, bits)
            a, b = exp_bounds(-x, bits + 24)
            assert 0 <= lo <= hi <= (1 << bits)
            assert hi - lo <= 2 and (lo << 24) <= a <= b <= (hi << 24)
            tested += 1
    print("exp enclosures", tested)
    stats.clear()
    rng = Random(941)
    for _ in range(120):
        c = rng.randrange(2, 8)
        def draw():
            return F(rng.randrange(-12, 13), rng.randrange(1, 10))
        a, b = (tuple(draw() for _ in range(c)) for _ in range(2))
        y, t, h = rng.randrange(c), rng.randrange(c), draw()
        for tau in (0, draw(), h * (int(y == t) - F(1, c))):
            check(a, b, y, t, h, tau)
    print("mixed rational cutoffs", stats)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    run_checks()
    extra_checks()
