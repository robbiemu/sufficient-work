"""Independent rational checks on projection costs. No large matrices."""

from fractions import Fraction as F
from itertools import product


def root(x):
    lo, hi = F(0), max(F(1), F(x))
    for _ in range(96):
        mid = (lo + hi) / 2
        if mid * mid < x:
            lo = mid
        else:
            hi = mid
    assert lo * lo <= x <= hi * hi
    return lo, hi


def examples():
    a, _ = root(2)
    c, d = root(5)
    scales = [16**j for j in reversed(range(5))]
    copies = 10**14
    mass = total = F(0)
    for high, low in zip(scales, scales[1:] + [0], strict=True):
        mass += F(1, 4 * high**2)
        p = mass / copies
        total += (high - low) * copies * (root(p)[0] + root(1 - p)[0] - 1) / 2
    assert mass < 1
    price = 10**7 * d / 2 + 5 * root(sum(x*x for x in scales))[1]
    coarse = 10**7 * F(19, 16) - sum(F(1, 8*x) for x in scales)
    assert total > coarse > 11_874_999 > 11_520_000 > price
    assert total > 11_893_652 and price < 11_508_662
    assert sum(scales) / a < 10**7 < 10**7 * c / 2 - sum(scales)
    print("Repeated rows alone give integral above", int(total))
    print("Entrywise price below", int(price) + 1)

    gap = 4 * (root(1 + a / 2)[0] - 1) - (4 - 2 * a)
    assert gap > F(54, 1000)
    print("Two flags overcharge by more than 0.054")

    # Expand the two costs before bounding any radicals.
    old = 4 + 3 * root(71)[1] - 35 * a / 2
    new = (c + (root(1 + 2 / d)[0] - 1) / 2
           + 3 * (root((5 - d) / 10)[0] + root(35 + (5 + c) / 10)[0] - 6)
           + 3 * (c - 1) * (root(35)[0] - 5) / 2)
    assert new - old > F(1101, 1000)
    gain = (d - a + root((F(5, 4) - 1 / d) / 2)[1]
            + (1 / a - 1) / 2 + (d - 1) / (2 * a) - a * (c - 1) / 2)
    assert gain < F(872, 1000)
    print("Unit append raises nuclear plus H by more than 1.101")
    print("The same append raises nuclear plus K by at most 0.872")


def dual():
    # Rational unit directions and the associated diagonal test values.
    arcs = [(F(36 - i*i, 36 + i*i), F(12*i, 36 + i*i)) for i in range(7)]
    tests = []
    for a, b in arcs:
        z, r = a / (a+b), 1 / (a+b)
        p = a*a
        assert r*r == z*z + (1-z)**2
        assert p - 2*p*z + z*z == 2 * (a*b*r)**2
        assert 2*a*b*r + r == a+b
        tests.append((z, r))
    # Diagonals of the two signs on all joint eigenlines and some principal planes.
    signs = [(F(p-q), F(p+q-1)) for p, q in product(range(2), repeat=2)]
    for (c, s), (a, b) in product(arcs[1:-1], arcs):
        signs.append((s*(a*a-b*b) - 2*c*a*b, c*(a*a-b*b) + 2*s*a*b))
    for (alpha, beta), (z, r), (w, t) in product(signs, tests, tests):
        u, v = (beta+alpha)/2, (beta-alpha)/2
        assert u*u + v*v == F(1, 2)
        assert u*(2*z-1) + v*(2*w-1) <= r+t-1
    print("Dual diagonal inequalities checked", len(signs) * len(tests)**2)


if __name__ == "__main__":
    assert __debug__
    examples()
    dual()
