"""Independent rational checks of the dual-frame obstruction and support."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


LOW = F(3, 5), F(4, 5)
MID = F(5, 13), F(12, 13)
TINY = F(399999999, 400000001), F(40000, 400000001)


def bracket(q):
    scale = 10**42
    k = isqrt(q.numerator * scale**2 // q.denominator)
    lo, hi = F(k, scale), F(k + 1, scale)
    assert 0 <= lo and lo**2 <= q < hi**2
    return lo, hi


def margins():
    """Bound variable coefficients by evaluating monotone rational envelopes."""
    c, s, k, lam = F('.999'), F('.0001'), F('.99'), F('.76')
    assert c**2 < 1 - s**2 and (1 - k)**2 == s
    w = 2 / (1 + c - 2 * s)  # upper bound on (s/W - 1)/s
    gamma = 1 / (4 * k)  # upper bound on gamma/s
    K = (1 + w * s) * (1 + gamma * s)
    slope = w + (F(1, 4) + 3 / (2 * c * (1 + c))) * s
    assert w < F('1.01') and K < F('1.01') and gamma < F('.26') and slope < F('1.02')

    # Low components after the altered split.
    mu, z, C = F('.23'), F('1.95'), F('.6')
    k0 = (F('.25') - mu) / mu
    assert (1 - k0 / 2) / 2 > F('.45')
    assert z / 2 - mu + F('.45') > bracket(1 + F('.45')**2)[1]
    assert (z - 1)**2 > 2 * z * mu
    assert (F('.8') + mu - 1) / C > (2 - z) / z

    # High components, first using the tilted slope and then the cap.
    r = F('.25') / c
    error = 1 + lam * slope + s * (6 / (c * (1 + c)**2) + r / (2 * (1 + c)))
    assert error < 2 and (1 - r) / 2 > F('.37')
    assert min(F('.37') * t - t**2 / 10 for t in (F('.01'), F(2))) > 2 * s
    assert F('.37') * (2 - z)**2 / z > 2 * s
    L = F('1.99')
    assert s**2 * (1 + 2 / (1 + c)) + 4 * F('.98') < L**2
    assert L - F('.25') - F('1.75') * L**2 / 4 > 2 * s
    assert 1 / c < F('1.02') and F('.98') * c > F('.97')
    assert min(1 - lam - mu - s, lam + F('.25') - 1) > F('.02') / 3
    assert r / 2 < F('.126') < F(1, 2)

    # Both small-row regimes and both arithmetic-geometric mean ratios.
    assert (1 + lam * slope) / 2 + F('.01') * (5 + F(3, 4)) < 1
    assert max((1 + lam * K) / 2, 1 / (8 * c) + lam * K) < F('.90')
    assert (1 + (1 - F('.125') - lam) / c) / c < 100 and lam * gamma < F(1, 3)

    d, g = LOW
    assert F(12, 13) > F('.95')**2
    assert g - F(5, 13) - g**2 / F('1.9') > F(1, 16)
    assert g - g**2 / 2 == F('.48') < lam
    assert d * (1 - F(1, 10000)) > F('.75')**2
    assert (F('.75') - F('.01')) / 2 > F('.35') > F('.01') * 16
    print("Coefficient bounds and endpoint comparisons passed.")


def row(planes):
    """Use u=(1,0), v=(c,s) and the given unnormalized axis on each plane."""
    blocks = []
    x2 = y2 = base = F(0)
    assert sum(mass for _, mass, _ in planes) == 1
    for (c, s), mass, (x, y) in planes:
        assert c**2 + s**2 == 1
        scale = mass / (x**2 + y**2)
        v = c * x + s * y
        x2 += scale * x**2
        y2 += scale * v**2
        base += s * mass + (1 + c - s) * scale * x * v / c
        for a, b in ((x, v), (-s * x + c * y, y)):
            blocks.append(tuple(scale * q / c for q in (a * a, b * b, a * b)))
    grams = {}
    for bits in product((0, 1), repeat=len(blocks)):
        grams[bits] = tuple(sum(t * b for t, b in zip(col, bits)) for col in zip(*blocks))
    lx, ux = bracket(x2)
    ly, uy = bracket(y2)
    return grams, lx + ly - base, ux + uy - base


def obstruction(high, extra=()):
    c, s = high
    d, r = LOW
    w = (1 - c) / (1 + c)
    first, lo, hi = row([(high, 1 - w, (1 + c, s)), (LOW, w, (-r, d)), *extra])
    assert -F('.48') * w < lo <= hi < -w / 16
    saving = [bits for bits, (_, _, trace) in first.items() if trace > 1]
    assert len(saving) == 2 * 4**len(extra)
    for bits in saving:
        assert bits[:2] == (1, 0) and bits[3] == 1
        assert first[bits][2] == 1 + w
    for delta in (F(1, 10**12), s**2 / 100):
        eps = delta**2
        second, lo, hi = row([(high, 1 - eps, (0, 1)), (LOW, eps, (0, 1)), *extra])
        assert 0 <= lo <= hi < eps / s < F('.35') * s * delta / 16
        assert all(0 <= trace <= 1 for _, _, trace in second.values())
        for bits in saving:
            a2, b2, trace = second[bits]
            assert a2 == d * eps and trace == eps
            assert b2 == (1 - eps) * s**2 / c + eps * (1 + bits[2] * r**2) / d
            assert a2 * b2 >= d * eps * (1 - eps) * s**2 / c
            assert a2 * b2 > (2 * F('.35') * s * delta + eps)**2
            assert 1 - eps > F('.35') * s * delta
            if delta == F(1, 10**12):
                # The submitted lower bound exceeds the actual product squared.
                assert a2 * b2 < eps * (1 - eps) * s**2 / (d * c)
                assert a2 * b2 < (2 * F('.45') * s * delta + eps)**2
    print(f"c = {c}, {len(saving)}/{len(first)} subsets save. The .45 test fails, .35 suffices.")


def support(planes):
    """Compute variances from the actual signed columns after each rotation."""
    price = F(4, 3)
    outcomes = {}
    for bits in product((0, 1), repeat=len(planes)):
        e1 = e2 = F(0)
        for ((c, s), a, b), align_first in zip(planes, bits):
            left, right = ((a, 0), (b * c, b * s)) if align_first else ((a * c, -a * s), (b, 0))
            assert max(map(abs, left + right)) <= 1
            e1 += sum(abs(t) - t**2 for t in left) - (a - a**2)
            e2 += sum(abs(t) - t**2 for t in right) - (b - b**2)
        outcomes[bits] = e1, e2
    expected = F(4, 15) + F(2, 13) + (len(planes) - 2) * F(19999, 400000001)
    costs = {bits: x + price * y for bits, (x, y) in outcomes.items()}
    assert min(costs.values()) == expected
    assert [k for k, v in costs.items() if v == expected] == [(1,) + (0,) * (len(planes) - 1)]
    print(f"{len(costs)} rounded assignments, support above floors at {price} = {expected}")


if __name__ == "__main__":
    margins()
    obstruction((F(12, 13), F(5, 13)))
    obstruction(TINY)
    obstruction(TINY, [(MID, F(0), (1, 0))])
    half = F(1, 2)
    example = [(LOW, F(1), half), (MID, half, F(3, 4)), (TINY, half, half)]
    support(example)
    support(example + [(TINY, half, half)])
