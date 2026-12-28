"""Small exact checks for source-rank.md. Run without arguments."""
from fractions import Fraction as F


def loss(u, v1, v2):
    return (sum((x * y - z) ** 2 for x, y, z in zip(u, (v1[0], v1[1], v1[0]), (0, 2, 2))) * F(1, 3),
            sum((x * v2 - z) ** 2 for x, z in zip(u, (0, 0, 1))) * F(1, 3))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def check_boundary():
    assert loss([0, 0, 1], [2, 2], 1) == (F(4, 3), 0)
    assert loss([0, 1, 1], [2, 2], F(1, 2)) == (0, F(1, 6))
    for exponent in range(1, 81):
        e = F(1, 2 ** exponent)
        assert loss([e, e, 1], [2, 2 / e], 1) == (4 * e**2 / 3, 2 * e**2 / 3)
        x, y, z, missing = e, e * (1 / e), F(1), 1 / e
        assert x * missing == y * z and y == z == 1
    print("Three states, both endpoints and 80 positive scales checked.")


def check_angles():
    z1, z2 = (F(1), F(0)), (F(3, 5), F(4, 5))
    exact = 0
    for r in sorted({F(n, 48) for n in range(1, 24)} | {F(1, 3)}):
        c, s = (1 - r*r) / (1 + r*r), 2*r / (1 + r*r)
        u, v = (c, s), (-s, c)
        assert dot(u, v) == 0 and dot(u, u) == dot(v, v) == 1
        a1, b1 = dot(u, z1), dot(v, z1)
        a2, b2 = dot(u, z2), dot(v, z2)
        assert a1 > 0 and a2 > 0 and b1 < 0 < b2
        price = -a1 * b1 / (a2 * b2)
        assert a1 * b1 + price * a2 * b2 == 0
        top, bottom = (a1*a1 + price * a2*a2) / 2, (b1*b1 + price * b2*b2) / 2
        assert top > bottom and top + bottom == (1 + price) / 2
        l1, l2 = b1*b1 / 2, b2*b2 / 2
        assert l1 + price * l2 == (1 + price) / 2 - top
        assert l1 == (F(4, 5) * a2 - F(3, 5) * b2) ** 2 / 2
        if r == F(1, 3):
            assert (price, l1, l2) == (F(25, 14), F(9, 50), F(49, 1250))
        exact += 1
    print(f"Two states, {exact} rational lines with matching price and losses.")


if __name__ == "__main__":
    check_boundary()
    check_angles()
