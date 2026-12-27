"""Rational witnesses for the cap review and the separate graph argument."""

from fractions import Fraction as F


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def combine(a, v, b, w):
    return tuple(a * x + b * y for x, y in zip(v, w, strict=True))


def review():
    c, s, x, y = F(15, 113), F(112, 113), F(2, 5), F(2, 5)
    # A projected axis on the two lines (1,0) and (c,s).
    z = x, (y - c * x) / s
    t = dot(z, z)
    assert t == F(113, 400) and x * y > c
    assert F(3, 4) + c / F(3, 4) < s

    def slack(u):
        return (x + y) * (1 + c + s - x - y) + 2 * (x * y - c) - s * (1 + c) * u

    assert slack(1) == -F(2902, 319225) and slack(t) == F(90, 113)

    # Coordinates in the sum and difference basis of each pair.
    a, b = F(24, 25), F(7, 25)
    c, s = a * a - b * b, 2 * a * b
    assert c * c + s * s == 1 and c > s > 0
    # Compress diag(1,0,1,0) to the unchanged and rotated vectors.
    trace = F(1, 2) + (c * c + s * s) / 2
    determinant = F(1, 4) - (c / 2) ** 2
    assert (1 + c * c) / 2 > s * s / 2
    assert (trace, determinant) == (a * a + b * b, a * a * b * b)
    assert 2 * (a + b - 1) == F(12, 25) > c + s - 1 == F(238, 625)
    print(f"Extra row {t} and overlap determinant {determinant} verified")


def graph():
    # A dense graph over the first three axes with unequal prices.
    w = tuple(tuple(F(i == j) - F(2, 3) for i in range(3)) for j in range(3))
    assert all(dot(x, y) == (i == j)
               for i, x in enumerate(w) for j, y in enumerate(w))
    c, s = F(4, 5), F(3, 5)
    a, b = (F(3, 5), F(4, 5), F(1)), (F(4, 5), F(3, 5), F(1))
    high, low = (1, F(12, 13), 0), (0, F(5, 13), 1)
    assert all(x * x + y * y == 1 for x, y in zip(high, low))
    charge = [c * x + s * y + abs(c * y - s * x) - 1 for x, y in zip(high, low)]
    assert charge == [F(2, 5), F(14, 65), F(2, 5)]
    low_mass = [sum((x * y)**2 for x, y in zip(row, low)) for row in w]
    assert 0 < min(low_mass) <= max(low_mass) < high[1] ** 2
    assert c > s and high[2] == 0
    target = dot([min(x, y) for x, y in zip(a, b)], charge)
    bound = dot(a, charge) + (c + s - 1) * (sum(b) - sum(a))
    assert bound - target == F(14, 325)
    print(f"Graph bound {bound} exceeds support target {target}")


def hyperplane():
    # Pairs represent elements of Q(sqrt(3)) in the sum-line and last-axis basis.
    def product(x, y):
        a, b = x
        u, v = y
        return a * u + 3 * b * v, a * v + b * u

    def inner(x, y):
        return tuple(map(sum, zip(*(product(a, b) for a, b in zip(x, y)))))

    h = F(1, 2)
    w = ((h, 0), (0, h))
    v = ((0, h), (-h, 0))
    assert inner(v, w) == (0, 0) and inner(v, v) == inner(w, w) == (1, 0)
    top, bottom = (h, h), (-h, h)
    assert product(top, top) == (1, h) and product(bottom, bottom) == (1, -h)
    # Top column lengths squared after undoing the sum and difference basis.
    assert tuple((a + b) / 2 for a, b in zip(product(top, top), (1, 0))) == (1, h / 2)
    root3_low = F(173, 100)
    radial_low = F(1196, 1000)
    assert root3_low ** 2 < 3 and radial_low ** 2 < 1 + root3_low / 4
    assert (3 + root3_low) / 2 * (1 - 1 / radial_low) > F(3, 8)
    assert (3 + 2 * F(3, 8)) ** 2 > 14
    # Clipping the sole singular value above one costs less than D.
    assert 3 < F(1733, 1000) ** 2 and (F(1733, 1000) + 2) ** 2 < 14
    print("Radial clipping costs more than 3/8 and singular clipping costs less than D")


def directional():
    r, t = F(7, 25), F(24, 25)
    x, y = F(21, 221), F(220, 221)
    a, b = F(5, 13), F(12, 13)
    zero = F(0)
    u = t * y, zero, r * y, zero, t * x, r * x
    z = zero, zero, x, zero, zero, -y
    basis = ((1, 0, 0, 0, 0, 0), (0, 0, 0, 0, 1, 0), (0, 0, y, 0, 0, x))
    assert dot(u, z) == 0 and dot(u, u) == dot(z, z) == 1
    assert all(dot(z, f) == 0 for f in basis)
    v, w = combine(b, u, a, z), combine(-a, u, b, z)
    assert (dot(v, v), dot(w, w), dot(v, w)) == (1, 1, 0)
    d = dot(v[3:], v[3:])
    assert d == dot(w[:3], w[:3]) == F(1118272, 8254129)
    assert dot(v[:3], w[:3]) == -dot(v[3:], w[3:])
    assert v[0] * w[2] - w[0] * v[2] != 0
    assert v[4] * w[5] - w[4] * v[5] != 0
    roots = (1, 0, y, 0, 1, x)
    assert all(q * q == dot(row, row) for q, row in zip(roots, zip(*basis)))
    cost = sum(p * p / q for p, q in zip(u, roots) if p)
    assert cost == 1 + r * r * (x + y - 1)
    # Strict even after rotating the other two principal pairs into the interior.
    cap = a + b + 1 - cost / F(999, 1000)
    assert cap == F(286922, 220779) > 1 and (cap * cap - 1)**2 > 4 * d * (1 - d)
    print(f"Directional failure at graph sine squared {d}, strict upper test {cap}")


if __name__ == "__main__":
    review()
    graph()
    hyperplane()
    directional()
