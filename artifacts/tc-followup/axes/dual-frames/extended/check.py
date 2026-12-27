"""Rational checks for the weighted tilted-cap extension."""

from fractions import Fraction as F
from itertools import product


SIGMA = F('0.0001')
BETA = F('0.500001')
LAM = F('0.76')


def pair(n):
    n = F(n)
    return (n**2 - 1) / (n**2 + 1), 2 * n / (n**2 + 1)


def sign_difference(target, a, b):
    """Sign of target minus sqrt(a) minus sqrt(b)."""
    assert min(target, a, b) > 0
    gap = target**2 - a - b
    if gap <= 0:
        return -1
    return (gap**2 > 4 * a * b) - (gap**2 < 4 * a * b)


def correction(c, s):
    d, r = F(3, 5), F(4, 5)
    assert c**2 + s**2 == d**2 + r**2 == 1
    h = 2 * c / (1 + c)
    w = 1 - h
    base = 1 + c + w * (r - s)
    assert sign_difference(base - w / 16, c, c + r**2 * w) == 1
    assert sign_difference(base - LAM * w, c, c + r**2 * w) == -1
    t = F(1, 10**12)
    eps = t**2
    signed_a = (h * (1 + c) / (2 * c), -w, 0, w)
    signed_b = (0, 1 - eps, 0, eps)
    # (X,Y)=(0,r*t) on plane two. The first complementary coordinate
    # before division by sqrt(d) is (d*Y-X)/r = d*t.
    first2 = (d * r * t / r)**2 / d
    assert first2 == d * eps
    other2 = (1 - eps) * s**2 / c
    prod2 = first2 * other2
    gain = F('.35') * s * t
    assert prod2 > (2 * gain + eps)**2
    assert 1 - eps > gain
    assert ((1 - eps) * s + eps * r + eps / s)**2 > (1 - eps) * s**2 + eps * r**2
    assert gain / 16 > eps / s
    needed = []
    for subset in product((0, 1), repeat=4):
        x = sum(z * w for z, w in zip(subset, signed_a))
        y = sum(z * w for z, w in zip(subset, signed_b))
        assert 0 <= y <= 1
        if x > 1:
            assert x == 1 + w and y == eps
            needed.append(subset)
    assert needed == [(1, 0, 0, 1), (1, 0, 1, 1)]
    # With only the two necessary pairs the earlier .45 margin is false.
    exact2 = first2 * (other2 + eps / d)
    assert exact2 < (2 * F('.45') * s * t + eps)**2
    print(f"c = {c}, 16 subsets, corrected .35 margin passes and old .45 fails")


def margins():
    sigma = SIGMA
    assert F('.37') * F('.05')**2 / F('1.95') > 4 * sigma
    assert F('.37') * F('.01') - F('.1') * F('.01')**2 > 4 * sigma
    assert F('1.99') - F('.25') - F('1.75') * F('1.99')**2 / 4 > 4 * sigma
    assert 4 * F('.98') + 10 * sigma**2 < F('1.99')**2
    assert 1 - F('.23') - LAM - sigma == F('.0099')
    assert (F('.02') + F('.002')) / 3 < F('.0099')
    assert 4 * BETA - 2 == F('0.000004')
    assert 4 * BETA - 2 + 2 * (1 - BETA) * sigma**2 <= F('0.0000041')
    assert 100 * (3 * F('0.0000041') + 32 * sigma**2) + 12 * sigma**2 < F('.002')
    assert 2 * 9 * 4 == 72
    assert 1 + F('1.01') * 72 < 80
    assert 18 * sigma**2 + 20 * F('0.0000041') + 100 * F('0.0000042') < F('.01')
    assert 2 * F('.501') * sigma < F('.001')
    k = F('.99')
    assert (1 + sigma / (4 * k)) / F('.999') < F('1.002')
    assert F('1.002') * F('1.02') < F('1.03')
    assert (1 + sigma**2 / k) * 4 / F('2.99') < F('1.35')
    assert 1 / (8 * F('.999')) + F('1.03') * LAM < F('.91')
    assert F('.26') * LAM + 4 * sigma**2 < F('.21')
    assert (51 * LAM + 4 * sigma) * 2 * sigma < F('.01')
    print("Scalar comparison margins positive")


def moment_identity(ns, weights, offsets):
    # Projections are normalized separately on each plane.
    rows = []
    for n, p, j in zip(ns, weights, offsets):
        c, s = pair(n)
        assert 0 < s <= SIGMA
        p = F(p, sum(weights))
        t = F(j, 2 * n)
        x, z = (1 - t**2) / (1 + t**2), 2 * t / (1 + t**2)
        y = c * x + s * z
        q = x * y / c
        delta = 1 - q
        assert x**2 + y**2 - 2 * c * x * y == s**2
        for r in (F(1), c, 1 - 2 * (1 - c)):
            g = 1 + r**2 - 2 * r * c
            f = 1 - r * (1 - c**2) / (c * g)
            residual = y - r * x
            assert delta == f + ((r**2 - 1) * x * residual + r * residual**2) / (c * g)
        rows.append((p, c, x, y, delta))
    c0 = sum(p * c for p, c, x, y, de in rows)
    a2 = sum(p * x**2 for p, c, x, y, de in rows)
    b2 = sum(p * y**2 for p, c, x, y, de in rows)
    d = sum(p * x * y for p, c, x, y, de in rows)
    q = sum(p * (1 - de) for p, c, x, y, de in rows)
    var = sum(p * (c - c0)**2 for p, c, x, y, de in rows)
    D = sum(p * (c - c0) * de for p, c, x, y, de in rows)
    U = sum(p * (c - c0)**2 * de for p, c, x, y, de in rows)
    m = d - BETA * D
    assert m == c0 * q - (1 + BETA) * D
    v = abs(q - 1)
    assert v < F('.02')
    a0 = 2 * BETA - 2 * (1 - BETA) * c0
    lhs_less_2n = a2 + b2 + 2 * d - (1 + m)**2
    rhs_less_2n = (var - c0**2 * v**2 + (a0 + 2 * (1 + BETA) * c0 * (q - 1)) * D
                   - (1 + BETA)**2 * D**2 - 2 * U)
    assert lhs_less_2n == rhs_less_2n
    # (5) with n = sqrt(a2*b2)-d.
    term = lhs_less_2n + v**2 + F('.002') * v - d
    assert term >= 0 or a2 * b2 >= term**2
    return v < (1 - c0) / 100


def moments():
    counts = [0, 0]
    for ns in ((20000, 20001, 200000), (20000, 20000, 10**12)):
        for weights in ((1, 2, 3), (5, 3, 2), (100, 20, 1)):
            for offsets in product((-1, 0, 1, 2, 3), repeat=3):
                counts[moment_identity(ns, weights, offsets)] += 1
    assert min(counts) > 0
    print(f"Moment identities and (5) on {sum(counts)} rows, {counts[1]} in the small-v branch")


def example():
    gap = 16 * SIGMA**3
    close = F('20000.00001')
    for n in (200000, 20001, close):
        diff = pair(20000)[1] - pair(n)[1]
        assert (diff >= gap) == (n != close)
    c, s = pair(close)
    d, r = pair(20000)
    assert 0 < r - s <= s**3 / 2
    k = 1 - 2 * s
    T = s**2 / (c * (1 + k**2) - 2 * k)
    assert F(1, 4) <= T <= F(1, 2)
    assert (1 + k**2 * T) * (1 + T) > (1 + k * T + s**2 / 3)**2
    weight = r - s + BETA * (d - c)
    assert weight >= F('.99') * (r - s)
    assert ((s + r) / 2 + weight * s**2 / 12)**2 > (s**2 + r**2) / 2
    print("Close pair at N = 20000 and 20000.00001 defeats the pointwise cap")
    ns = (20000, 200000)
    assert pair(ns[0])[1] - pair(ns[1])[1] > F('.00008')
    w = [F(2, 5), F(4, 13)] + [sum(pair(n)) - 1 for n in ns]
    a = (1, F(1, 2), F(1, 2), F(1, 2))
    b = (F(1, 2), F(3, 4), F(1, 2), F(1, 2))
    costs = [sum(w[i] * (a[i] if bit else F(4, 3) * b[i]) for i, bit in enumerate(bits))
             for bits in product((0, 1), repeat=4)]
    assert min(costs) == F(4, 15) + F(2, 13) + sum(F(n - 1, n**2 + 1) for n in ns)
    print(f"Three gap tests and 16 assignments, support at 4/3 equals {min(costs)}")


if __name__ == "__main__":
    correction(F(12, 13), F(5, 13))
    correction(*pair(20000))
    margins()
    moments()
    example()
