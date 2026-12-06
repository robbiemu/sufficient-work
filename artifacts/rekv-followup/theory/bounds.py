"""Exact Eq. 4 inequalities, dense enclosures, finite BF16 parameter sweep."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import floor, isqrt


# 32 rows per page, suffix mass one. Uniform worlds indexed by 0,1,2,3.
A, B, C = 160, 64, 96
P = A + 4 * B + C
H = 6
Z0 = 32 * P + 1
PAGE_BYTES = 16384
OUTPUT_BYTES = 2 * 128 * H
WITNESS = (12, 8, 1, F(1, 16))


def ranking(s):
    return 18 * H * s + P + 16 * s


def bill(k, refresh=False):
    """Original resident ledger, including one BF16 output."""
    return (16 + 1058 * P + 512 + PAGE_BYTES * k + 74 * H * P
            + ranking(P) + (58 * H + 5) * k + (8 * H + 512) * (P - k)
            + OUTPUT_BYTES
            + (8 * H * (P + k) + ranking(P - A) if refresh else 0))


def grid(k):
    return 16 * ((k + 15) // 16)


def exp_bounds(x):
    """Taylor degree 60. The first omitted ratio bounds all later ratios."""
    assert 0 < x < 61
    term = total = F(1)
    for j in range(1, 61):
        term = term * x / j
        total += term
    return total, total + term * x / (61 - x)


@lru_cache(None)
def estimates(key, value=1):
    """Enclose margin, distortion and signed numerator for 16 pairs."""
    scale = 10**15
    i = isqrt(2 * scale**2)
    assert i * i < 2 * scale**2 < (i + 1)**2
    lo = exp_bounds(F(key * scale, i + 1))[0]
    hi = exp_bounds(F(key * scale, i))[1]
    y = F(floor(lo * scale), scale), F(floor(hi * scale) + 1, scale)
    assert 1 < y[0] < y[1]
    return (tuple(16 * (t + 1 / t - 2) for t in y),
            tuple(32 * value * (t - 1) / (t + 1) for t in y),
            tuple(16 * value * (t - 1 / t) for t in y))


def witness_bounds():
    """Verify the integer endpoints and all coarse inequalities in the note."""
    a, b, c, v = WITNESS
    for key, val, m, d in ((a, 1, 77455, 31), (b, v, 4548, 1), (c, 1, 8, 10)):
        margin, distortion, _ = estimates(key, val)
        assert m < margin[0] < margin[1] < m + 1
        assert d < distortion[0] < distortion[1] < d + 1
    light = Z0 + 10 * 77455
    heavy = Z0 + A * 77455
    t_hi = Z0 + 10 * 77456 + B * 4549 + C * 9
    assert t_hi < min(39 * 77455, 240 * 4548)
    assert F(Z0 * 4549, A * 77455) + 2 < 10
    assert max(F(4549 + 2, heavy), F(9 + 11, light)) < F(1, 1000)
    for k, z, target in ((5, light, F(45652, 10**6)), (64, heavy, F(46175, 10**6))):
        e = 2 * (F(k * 4549 + C * 9, z + B * 4548)
                 + F(k * 2 + C * 11, z + (B - k) * 4548))
        assert e < target < F(1, 20)


def dense_interval(params, light):
    """Positive-query output coordinate zero. All other coordinates are zero."""
    a, b, c, v = params
    m, _, u = estimates(a)
    n, _, t = estimates(b, v)
    p, _, s = estimates(c)
    pairs = A // 16 if light else A
    return tuple((pairs * u[i] + B * t[i] + C * s[i]) /
                 (Z0 + pairs * m[1-i] + B * n[1-i] + C * p[1-i])
                 for i in (0, 1))


def sufficient(params):
    """Return the required B count when all tests certify both raw-only gaps.

    None only means these sufficient tests did not prove the result.
    """
    a, b, c, v = params
    m, u, _ = estimates(a)
    n, t, _ = estimates(b, v)
    p, s, _ = estimates(c)
    if not (m[0] > max(n[1], p[1]) and u[0] > max(t[1], s[1])):
        return
    light = [Z0 + A // 16 * x for x in m]
    heavy = [Z0 + A * x for x in m]
    tl = [light[i] + B * n[i] + C * p[i] for i in (0, 1)]
    th = [heavy[i] + B * n[i] + C * p[i] for i in (0, 1)]
    # Initial T equals dense heavy T. All B must follow all C.
    if n[1] / th[0] + t[1] / Z0 >= p[0] / th[1] + s[0] / Z0:
        return
    # After A, every matching B outranks every other page in shared risk.
    if n[0] / tl[1] + t[0] / light[1] <= max(
            n[1] / th[0] + t[1] / heavy[0], p[1] / tl[0] + s[1] / light[0]):
        return
    allowed = floor(tl[1] / (40 * n[0]))
    if tl[1] >= 39 * m[0] or allowed >= B:
        return
    needed = B - allowed
    # All C may stay closed. Sufficiency on light and on heavy heads.
    for k, z, total in ((allowed, light[0], tl[0]), (B, heavy[0], th[0])):
        if ((k * n[1] + C * p[1]) / total
                + (k * t[1] + C * s[1]) / (z + (B - k) * n[0])) > F(1, 40):
            return
    switched = A + C + needed
    common = A + F(5, 2) * needed
    if bill(grid(A + needed), True) < PAGE_BYTES * min(switched, common):
        return needed


def sweep():
    """Exact-real sweep only. It does not execute the numerical output guard."""
    counts = Counter()
    trials = 0
    for a in range(8, 17):
        for b in range(4, a):
            for c in [F(1, 2), F(3, 4), F(1), F(5, 4), F(3, 2), F(2)]:
                for den in (32, 16, 8, 4, 1):
                    trials += 1
                    need = sufficient((a, b, c, F(1, den)))
                    if need is not None:
                        counts[need] += 1
    return {"tested": trials, "certified": sum(counts.values()),
            "certified_by_required_B": dict(sorted(counts.items()))}


if __name__ == "__main__":
    witness_bounds()
    assert sufficient(WITNESS) == 59
    print(sweep())
