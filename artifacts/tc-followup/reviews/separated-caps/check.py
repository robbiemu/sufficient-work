"""Independent rational checks of the separated-sine proof and its limits."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


SIGMA = F("0.0001")
BETA = F("0.500001")
HALF = F(1, 2)


def circle(n):
    n = F(n)
    return (n * n - 1) / (n * n + 1), 2 * n / (n * n + 1)


def root(q):
    scale = 10**64
    i = isqrt(q.numerator * scale**2 // q.denominator)
    lo, hi = F(i, scale), F(i + 1, scale)
    assert 0 <= lo and lo**2 <= q < hi**2
    return lo, hi


def envelopes():
    s, k, lam = SIGMA, F(".99"), F(".76")
    c = 1 - s**2
    assert c**2 < 1 - s**2 and (1 - k)**2 == s
    # Lower bounds for W_i divided by s_i and by s_i squared, respectively.
    w, v = 1 - 2 * s / (1 + c), 4 - 2 / (1 + c)
    assert w > F(".999") and v > F("2.99")
    assert 1 - BETA * s / c > F(".99")
    assert 2 / ((1 + c) * w) + 2 * s < F("1.02")
    assert F(".25") / c < F(".251")
    assert 2 * F("1.01") + lam * F("1.02") + F("1.126") * s < 4
    assert min(F(".37") * z - z**2 / 10 for z in (F(".01"), F(2))) > 4 * s
    assert F(".37") * F(".05")**2 / F("1.95") > 4 * s
    assert F("1.99") - F(".25") - F("1.75") * F("1.99")**2 / 4 > 4 * s
    assert F(".022") / 3 < min(1 - F(".23") - lam - s, lam + F(".25") - 1)

    # Two branches of (5), including the derivative and subtraction in (6).
    low = 4 * BETA - 2
    high = low + 2 * (1 - BETA) * s**2
    assert low > 2 * s**2 and high + 2 * s**2 < F("4.2e-6")
    assert 100 * (3 * high + F("31.04") * s**2) + 12 * s**2 < F(".002")
    assert F("2.01") * F("1.01") < 3
    assert 1 / (2 * c**2) + (1 + c) * 72 / (2 * c) < 80
    assert 12 / c < 13 and 2 / c < 4
    assert 18 * s**2 + 20 * high + 100 * (high + 2 * s**2) < F(".01")

    # In (7) the second term is divided by (s_i - rho)^2 p_i.
    assert (1 + s / (4 * k)) / w < F("1.002")
    assert 2 / ((1 + c) * 4 * k * w) < 1
    assert 4 * (1 + s**2 / k) / v < F("1.35")
    assert 2 / ((1 + c) * k * v) < 2
    assert (F("1.115") + F(".115") / c) * s**2 + s / c < F(".001")
    tilt = F("1.03") * lam
    assert max((1 + tilt) / 2, 1 / (8 * c) + tilt) + F(".001") + 4 * s < F(".92")
    assert F(".26") * lam + 4 * s**2 < F(".21")
    assert (51 * lam + 4 * s) * 2 * s < F(".01")
    print("Both length ranges and the moment bounds pass the scalar checks.")


def contact():
    """Choose the two masses so that Y = R X and q = 1 hold exactly."""
    (c, s), (d, t) = circle(20000), circle(10**14)
    assert 0 < t < s <= SIGMA and s - t >= 16 * SIGMA**3
    r = (c + d) / 2
    x, y = s**2 / (s**2 + (r - c)**2), t**2 / (t**2 + (r - d)**2)
    q1, q2 = r * x / c, r * y / d
    assert q2 < 1 < q1
    p = (1 - q2) / (q1 - q2)
    assert 0 < p < 1 and p * q1 + (1 - p) * q2 == 1
    a2 = p * x + (1 - p) * y
    length2 = (1 + r)**2 * a2
    assert length2 > F("1.95")**2
    var = p * (1 - p) * (d - c)**2
    moment = p * c + (1 - p) * d - r * a2

    def ratio(beta):
        return (length2 - (1 + r * a2 - beta * moment)**2) / var

    assert F("-5e-10") < ratio(HALF) < F("-4e-10")
    assert 800 < ratio(BETA) < 801
    print("At q = 1 and n = 0, (5) passes for beta = .500001 and fails for beta = .5.")


def close_gap():
    (c, s), (d, t) = circle("20000.00001"), circle(20000)
    assert 0 < t - s < s**3 / 2 and t <= SIGMA
    k = 1 - 2 * s
    u = s**2 / (2 * (c * (1 + k**2) - 2 * k))
    product_lo = root((HALF + k**2 * u) * (HALF + u))[0]
    correction_lo = min(1, (product_lo + HALF - k * u) / 2) - HALF
    integral_lo = (t - s + BETA * (d - c)) * correction_lo
    slack_hi = root((s**2 + t**2) / 2)[1] - (s + t) / 2
    assert integral_lo > 19 * slack_hi > 0
    print("The close pair's intermediate cap alone exceeds 19 times the old row slack.")


def corrected_gain(c, s):
    d, r = F(3, 5), F(4, 5)
    w = (1 - c) / (1 + c)
    base = 1 + c + w * (r - s)
    assert base - root(c)[1] - root(c + r**2 * w)[1] > w / 16
    step = F(1, 10**12)
    eps = step**2
    slack_hi = root((1 - eps) * s**2 + eps * r**2)[1] - (1 - eps) * s - eps * r
    assert slack_hi < eps / s
    assert eps / s < F(".35") * step * s / 16
    for j in (0, 1):
        a2 = (d * r * step / r)**2 / d
        b2 = (1 - eps) * s**2 / c + eps * (1 + j * r**2) / d
        assert a2 == d * eps and a2 * b2 < eps * (1 - eps) * s**2 / (d * c)
        lo, hi = root(a2 * b2)
        assert F(".387") * step * s < min(1 - eps, (lo - eps) / 2)
        assert (hi - eps) / 2 < F(".404") * step * s
    print(f"At c = {c} both required corrections divided by s sqrt(eps) lie in (.387, .404).")


def support():
    directions = [circle(2), circle(F(3, 2)), circle(20000), circle(200000)]
    a, b = (1, HALF, HALF, HALF), (HALF, F(3, 4), HALF, HALF)
    floors = tuple(sum(v - v**2 for v in scales) for scales in (a, b))
    assert floors == (F(3, 4), F(15, 16))
    outcomes = {}
    for bits in product((0, 1), repeat=4):
        losses = [F(0), F(0)]
        for first, (c, s), u, v in zip(bits, directions, a, b):
            cols = ((u, 0), (v * c, v * s)) if first else ((u * c, -u * s), (v, 0))
            for task, col in enumerate(cols):
                for z in col:
                    prob = abs(z)
                    assert 0 <= prob <= 1
                    losses[task] += prob * (1 - prob)**2 + (1 - prob) * prob**2
        outcomes[bits] = tuple(loss - floor for loss, floor in zip(losses, floors))
    expected = F(4, 15) + F(2, 13) + sum(F(n - 1, n**2 + 1) for n in (20000, 200000))
    for price, count in ((2, 2), (F(4, 3), 1), (1, 4), (F(2, 3), 2)):
        costs = {bits: x + price * y for bits, (x, y) in outcomes.items()}
        best = min(costs.values())
        assert sum(q == best for q in costs.values()) == count
        if price == F(4, 3):
            assert best == expected == costs[1, 0, 0, 0]
    print(f"16 assignments, floors {floors[0]} and {floors[1]}, "
          f"support above floors at 4/3 = {expected}.")


if __name__ == "__main__":
    envelopes()
    contact()
    close_gap()
    corrected_gain(F(12, 13), F(5, 13))
    corrected_gain(*circle(20000))
    support()
