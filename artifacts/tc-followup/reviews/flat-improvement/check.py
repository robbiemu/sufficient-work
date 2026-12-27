"""Exact checks for the 61 bound, a padded frame and positive-price contact."""

from fractions import Fraction as F
from itertools import product


c, s = F(4, 5), F(3, 5)
A, w, z0 = 1 + c + s, c + s - 1, F(7, 5)


def boundaries():
    overlap = 1 + s * (1 + s) / c**2
    assert overlap == 1 / (1 - s) == F(5, 2)
    low = (1/s + (2*abs(1-c/s) + w/c)*(z0+s)/(2*(1-c))) / (1+c-z0)
    K, lam = s*(c-s)/c + w*overlap, 61/A
    assert A*low == 45 and K == F(23, 20) < lam
    assert lam*(z0-s)*(1+c-z0) > K
    assert lam*s*(1-c) > (1-c)/c

    # On xy=c the derivative of the divided gap is positive up to x=1.
    assert 1+s == 2*c
    x = F(76, 85)
    assert c-x*x == F(4, 7225)
    gap = lam*(x+c/x-s)*(1-c/x) - c/x**2 - K*(1+x)
    assert gap == F(273, 153425) > 0
    print("A times low coefficient", A*low, "divided gap at", x, gap)

    # At x=y=sqrt(c) test C=60 on a realizable row of mass one.
    dot_uv = (2*c-s*s)/(2*c)
    assert 0 < dot_uv == F(31, 40) < c
    lam = 60/A
    a, b = lam*(2+s)-K, lam*(2*c+s)+1+K
    assert (20*a, 20*b) == (1277, 1143)
    assert a*a*c-b*b == -F(9329, 2000) < 0
    print("C=60 squared comparison", a*a*c-b*b)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def padded_frame():
    a, b = F(24, 25), F(7, 25)
    t, d = F(144, 145), F(17, 145)
    U = [(a, b*s), (0, c*t), (0, 0), (-b, a*s), (0, c*d), (0, 0)]
    V = [(a*c, 0), (0, t), (s, 0), (-b*c, 0), (0, d), (0, 0)]
    for X, Y, scale in ((U, U, 1), (V, V, 1), (U, V, c)):
        for i, u in enumerate(zip(*X)):
            for j, v in enumerate(zip(*Y)):
                assert dot(u, v) == scale * (i == j)

    # Bound the sum of row lengths between the maximum and sum of moduli
    # in each task. These bounds separate every row at this cutoff.
    for j, (u, v) in enumerate(zip(U, V, strict=True)):
        if j < 2:
            assert max(map(abs, u)) + max(map(abs, v)) > z0
            assert (dot(u, u) > dot(v, v)) == (j == 0)
        else:
            assert sum(map(abs, u+v)) < z0
    P = dot(V[1], U[0])
    du, dv = b*c, d
    assert du**2 == 1-dot(U[0], U[0]) and dv**2 == 1-dot(V[1], V[1])
    assert c*P <= min(du+s*dv, dv+s*du)
    missing = P - (du**2+dv**2)/(1-s)
    assert 0 < c*missing <= b*c*a*s + c*d*d  # lower bound on B_L
    print("overlap beyond the high deficits", missing)
    z = (1+c)*d
    unit = (z-s)*(1+c-z)
    actual = z*(A-z) - s*(1+c)*d*d
    assert unit < 0 < actual
    print("row five slack at unit mass", unit, "at projected mass", actual)


def assignments(a, b, base):
    """Use one common uniform draw with 5*base atoms and identity weight."""
    n = 5*base
    points = set()
    for mode in product((0, 1), repeat=len(a)):
        excess = []
        for task, scales in enumerate((a, b)):
            values = [x*k for x, m in zip(scales, mode, strict=True)
                      for k in ((4, 3) if m == task else (5, 0))]
            assert all(0 <= x <= n for x in values)
            errors = 0
            for x in values:
                draws = [int(t < x) for t in range(n)]
                assert sum(draws) == x
                errors += sum((n*z-x)**2 for z in draws)
            floor = sum(5*x*(n-5*x) for x in scales)
            excess.append(F(errors-n*floor, 2*n*n))
        points.add(tuple(reversed(excess)))
    return points


def contact():
    a, b = (248, 246, 244), (247, 245, 244)
    assert F(98, 97) < F(max(b), min(b)) < F(max(a), min(a)) == F(62, 61)
    points = assignments(a, b, 248)
    vertices = [(0, 738), (245, 492), (492, 244), (736, 0)]
    for j, i in enumerate((1, 0, 2)):
        price = F(a[i], b[i])
        m = [min(x, price*y) for x, y in zip(a, b, strict=True)]
        assert F(max(m), min(m)) <= F(62, 61)
        if j == 0:
            assert F(max(m), min(m)) == F(62, 61)
        assert all(y+price*x >= sum(m) for x, y in points)
        assert {(x, y) for x, y in points if y+price*x == sum(m)} == set(vertices[j:j+2])
    print("contacts times 620", vertices)
    ties = assignments((62, 61), (62, 61), 62)
    assert ties == {(x, 123-x) for x in (0, 61, 62, 123)}
    assert (F(123, 2),)*2 not in ties
    print("tied second excesses times 155", sorted(int(x) for x, y in ties))


if __name__ == "__main__":
    boundaries()
    padded_frame()
    contact()
