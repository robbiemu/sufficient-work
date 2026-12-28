"""Exact checks for the multilevel partner estimate."""

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt

L = F(501, 500)
LIMIT = F(17, 5)


def root(x, upper=False):
    assert x >= 0
    scale = 10**18
    y = x * scale**2
    k = isqrt(y.numerator // y.denominator)
    return F(k + int(upper and k*k != y), scale)


def up(x):
    return root(x, True)


def test_constants():
    h = (L**2-1)/2
    assert F(171, 100)*(2-up(F(2))) >= 1
    assert (1+up(F(2)))*F(4, 5) <= F(203, 100)
    assert 80*h + L < F(203, 100)*(2-up(F(2)))
    assert 2*L < F(203, 100)*F(119, 120)
    assert L*up(2*L/(L+1))/2 < F(51, 100)
    assert F(171, 100) + F(51, 100)*F(203, 100) < F(11, 4)
    assert up(F(2))*(5+L)*F(11, 4)+F(171, 100) < 26
    cost = F(26, 500)+F(203, 400)*up(LIMIT)
    assert cost < F(99, 100)
    print("integrated charge below 99/100 of row slack")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def frame(n, rotations):
    rows = [[F(i == j) for i in range(n)] for j in range(n)]
    for i, j, t in rotations:
        c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        a, b = rows[i], rows[j]
        rows[i] = [c*x + s*y for x, y in zip(a, b)]
        rows[j] = [c*y - s*x for x, y in zip(a, b)]
    for i, j in product(range(n), repeat=2):
        assert dot(rows[i], rows[j]) == (i == j)
    return rows


def cut_charge(a, b, c):
    """Upper bound for tr f(T) minus 2 when T has rows (a,b) and (b,c)."""
    d = a*c-b*b
    return up(a+c+2*up(d))+up(2-a-c+2*up(1-a-c+d))-2


def test_cuts():
    v = frame(4, [(0, 2, F(1, 3)), (1, 3, F(1, 2)), (2, 3, F(1, 7))])
    u = [row[:2] for row in v]
    q = [dot(row, row) for row in u]
    bound = sum(root(p*(1-p)) for p in q)/2
    count = 0
    for x in product((F(0), F(1, 2), F(9, 25), F(1)), repeat=4):
        a, b, c = (sum(z*r[i]*r[j] for z, r in zip(x, u))
                   for i, j in ((0, 0), (0, 1), (1, 1)))
        shift = sum(p*(root(z)+root(1-z)-1) for p, z in zip(q, x))
        assert cut_charge(a, b, c) <= shift + bound
        count += 1
    print("two-column cut estimates", count)


def variation(levels):
    return max(sum((b-a)/abs(a+b-2*c) for a, b in zip(levels, levels[1:]))
               for c in levels)


def test_partner():
    scales = [F(1), F(10003, 10000), F(10017, 10000), L]
    left = frame(5, [(0, 1, F(1, 3)), (2, 4, F(1, 7)),
                     (1, 2, F(1, 9)), (3, 4, F(1, 5))])
    right = frame(5, [(0, 4, F(1, 20000)), (2, 3, F(-1, 3)),
                      (0, 1, F(1, 3)), (1, 2, F(1, 9))])
    n = [[sum(a*b*t for a, b, t in zip(v, u, scales))
          for u in right] for v in left]
    entry = sum(abs(t) for row in n for t in row)
    excess = entry - sum(scales)
    row_slack = entry - sum(up(dot(row, row)) for row in n)
    sigma = F(0)
    levels = [t*t for t in scales]
    for v in right:
        masses = [a*a for a in v]
        z = levels + [F(1)]
        var = dot(masses, [t*t for t in z])-dot(masses, z)**2
        sigma += up(var)
        integ = F(0)
        for j in range(3):
            p = sum(masses[j+1:4])
            integ += (levels[j+1]-levels[j])*up(p*(1-p))
        assert integ*integ <= variation(levels)*var
    assert sigma < F(203, 100)*row_slack
    charge = sum(up(dot(v[:4], v[:4])) for v in left)-4
    for r in range(3):
        rows = [v[r+1:4] for v in left]
        cuts = []
        for i, j in combinations(range(5), 2):
            x, y = rows[i], rows[j]
            cuts.append(cut_charge(dot(x, x), dot(x, y), dot(y, y)))
        for x in rows:
            p = dot(x, x)
            cuts.append(up(p)+up(1-p)-1)
        assert max(cuts) > 0
        charge += (scales[r+1]-scales[r])*max(cuts)
    assert charge < excess
    print("four levels with a private kernel and 15 nontrivial cuts per gap")


def test_price_and_boundary():
    a = [F(10-i, 10) for i in range(1, 10)]
    b = [F(3999+i, 8000) for i in range(1, 10)]
    w = [F(2, 5) if i % 2 else F(6, 25) for i in range(1, 10)]
    assert max(b)/min(b) == L
    assert F(335, 100) < variation([x*x for x in b]) < F(336, 100)
    first = sum(x*z for x, z in zip(a[4:], w[4:]))
    second = sum(y*z for y, z in zip(b[:4], w[:4]))
    costs = [sum((x if m else y)*z for x, y, z, m in zip(a, b, w, mask))
             for mask in product((0, 1), repeat=9)]
    assert min(costs) == first + second and costs.count(min(costs)) == 1
    print("nine levels at unit price, second and first", second, first)
    x = [F(1)+(L**2-1)*i/9 for i in range(10)]
    assert variation(x) > LIMIT
    n = 64
    tails = [F(1, 4*(2*j-1)**2) for j in range(1, n+1)]+[F(0)]
    var = 2*sum(j*j*(tails[j-1]-tails[j]) for j in range(1, n+1))
    integral = 2*sum(root(p*(1-p)) for p in tails)
    odd = sum(F(1, 2*j-1) for j in range(1, n+1))
    assert var == odd/2 and integral*integral >= 3*odd**2/4
    assert integral*integral > LIMIT*var
    print("ten-level test boundary and symmetric variance obstruction")


if __name__ == "__main__":
    test_constants()
    test_cuts()
    test_partner()
    test_price_and_boundary()
