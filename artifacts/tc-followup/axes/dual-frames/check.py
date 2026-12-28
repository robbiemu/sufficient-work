"""Exact checks for the dual-frame examples and scalar comparisons."""

from fractions import Fraction as F
from itertools import product


def gap_sign(target, a, b):
    """Sign of target minus sqrt(a) minus sqrt(b) for positive arguments."""
    assert min(target, a, b) > 0
    diff = target**2 - a - b
    if diff <= 0:
        return -1
    return (diff**2 > 4 * a * b) - (diff**2 < 4 * a * b)


def plane(n):
    return F(n**2 - 1, n**2 + 1), F(2 * n, n**2 + 1)


def obstruction(c, s):
    d, r = F(3, 5), F(4, 5)
    assert c**2 + s**2 == d**2 + r**2 == 1
    p = 2 * c / (1 + c)
    w = 1 - p
    assert p * (1 + c) / (2 * c) == 1
    base = 1 + c + w * (r - s)
    assert gap_sign(base, c, c + r**2 * w) == 1
    assert gap_sign(base - F('.76') * w, c, c + r**2 * w) == -1
    signed = (1, p - 1, 0, w)
    saving = []
    delta = F(1, 10**12)
    eps = delta**2
    other = (0, 1 - eps, 0, eps)
    for bits in product((0, 1), repeat=4):
        trace = sum(v * b for v, b in zip(signed, bits))
        second = sum(v * b for v, b in zip(other, bits))
        assert 0 <= second <= 1
        if trace > 1:
            saving.append(bits)
            assert second == eps
    assert saving == [(1, 0, 0, 1), (1, 0, 1, 1)]
    # On the second axis the two required pairs alone force this norm product.
    # The first complementary projection on plane 2 has modulus sqrt(eps).
    prod2 = eps / d * (1 - eps) * s**2 / c
    assert prod2 > (2 * F('0.45') * s * delta + eps)**2
    assert eps / s < F('0.45') * s * delta
    assert ((1 - eps) * s + eps * r + eps / s)**2 > (1 - eps) * s**2 + eps * r**2
    print(f"Failed baseline for c = {c}, gap sign +1, {len(saving)} possible saving subsets")


def constants():
    c = F('.999')
    s = F('.0001')
    k = F('.99')
    lam = F('.76')
    assert 1 - s**2 > c**2
    assert k >= 0 and (1 - k)**2 >= s
    assert 2 / (1 + c - 2 * s) < F('1.01')
    gamma = s / (4 * k)
    assert gamma < F('.26') * s
    assert (1 + F('1.01') * s) * (1 + gamma) < F('1.01')
    assert F('.25') + 3 / (2 * c * (1 + c)) < 2
    assert F('1.01') + 2 * s < F('1.02')
    assert F('.02') / F('.23') < F('.09')
    assert (F('.975') - F('.23') + F('.45'))**2 > 1 + F('.45')**2
    assert F('.95')**2 / F('3.90') > F('.23')
    assert F('.03') / F('.6') > F(1, 39)
    assert F('.25') / c < F('.251')
    assert 1 + lam * F('1.02') + 5 * s < 2
    for z in (F('.01'), F(2)):
        assert F('.37') * z - F('.1') * z**2 > 2 * s
    assert F('.37') * F('.05')**2 / F('1.95') > 2 * s
    assert 3 * s**2 + 4 * F('.98') < F('1.99')**2
    assert F('1.99') - F('.25') - F('1.75') * F('1.99')**2 / 4 > 2 * s
    assert F('.02') / 3 < 1 - F('.23') - lam - s == F('.0099')
    assert F('.25') + lam - 1 > F('.0099')
    assert F('.9') + F('5.75') * F('.01') < 1
    assert 1 + (1 - F('.125') - lam) / c < F('1.2')
    assert lam * F('1.01') / 2 < F('.39')
    assert 1 / (8 * c) + lam * F('1.01') < F('.90')
    print("Scalar comparison margins positive")


def contact(n):
    c, s = plane(n)
    assert 0 < s <= F(1, 10000)
    w = (F(2, 5), F(4, 13), c + s - 1)
    a, b = (1, F(1, 2), F(1, 2)), (F(1, 2), F(3, 4), F(1, 2))
    price = F(4, 3)
    costs = []
    for bits in product((0, 1), repeat=3):
        costs.append(sum(w[i] * (a[i] if bit else price * b[i]) for i, bit in enumerate(bits)))
    assert min(costs) == F(4, 15) + F(2, 13) + F(n - 1, n**2 + 1)
    print(f"Eight assignments at price {price}, minimum {min(costs)}")


if __name__ == "__main__":
    obstruction(F(12, 13), F(5, 13))
    obstruction(*plane(20000))
    constants()
    contact(20000)
