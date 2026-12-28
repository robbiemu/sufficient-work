"""Rational replay of the weighted pivot and private variance examples."""

from fractions import Fraction as F
from itertools import product
from math import isqrt

ONE = F(1)
EPS = F(1, 500)
B = ONE + EPS
THETA = F(3, 5)


def up(x):
    scale = 10**18
    z = x*scale**2
    k = isqrt(z.numerator // z.denominator)
    return F(k + int(k*k != z), scale)


def rotation(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def constants():
    z = up(F(2))
    assert THETA/10*(2-up(F(34))/3) > 3*EPS/2
    assert (1-THETA)*(2-up(F(3))-5*(z-1)/8) > 3*EPS/2
    assert (1-THETA)*(1-5*(z-1)/8-z/4)-THETA/5 > F(3, 100)
    assert F(105, 100)**2 + F(85, 100)**2/4 < 2*F(85, 100)**2
    assert 1/(2-z) < F(171, 100)
    assert (1+z)*F(4, 5) < F(203, 100)
    assert (80*EPS+B)*F(171, 100) < F(203, 100)
    assert 2*B < F(203, 100)*F(119, 120)
    assert B*up(2*B/(B+1)) < F(102, 100)
    assert F(171, 100)+F(102, 100)*F(1015, 1000) < F(275, 100)
    assert (2+3*z+B)*F(275, 100)+F(171, 100) < 22
    assert F(171, 100)+2*B*F(1015, 1000) < F(375, 100)
    assert F(171, 100)*(1+F(171, 100)+z*F(275, 100)) < 12
    saved = 1-F(86, 100)*F(1015, 1000)-42*EPS
    assert saved == F(431, 10000)
    print("coefficient saved on row slack", saved)


def three_planes():
    # Three independent two-coordinate planes, four private columns for N.
    c0, s0 = rotation(F(1, 9))
    rows = ((2, 2, -1), (2, -1, 2), (-c0, 2*c0, 2*c0),
            (-s0, 2*s0, 2*s0))
    private = [[F(x, 3) for x in row] for row in rows]
    for i, j in product(range(3), repeat=2):
        assert sum(u[i]*u[j] for u in private) == (i == j)
    b = (B, 1+EPS/2, ONE)
    beta = [1+sum(x*x*(v-1) for x, v in zip(row, b)) for row in private]
    var = [sum(x*x*(v-1)**2 for x, v in zip(row, b))-(p-1)**2
           for row, p in zip(private, beta)]
    assert max(var) <= EPS**2/4
    cs = ((F(4, 5), F(3, 5)), (F(15, 17), F(8, 17)), (F(3, 5), F(4, 5)))
    pivots = (F(1109, 1000), F(2), F(10017, 10000))
    tilts = (F(3, 50), F(-1, 10), F(1, 10000))
    n_cost = F(0)
    m_cost = F(0)
    slack = F(0)
    charged = F(0)
    selected = []
    price = F(0)
    signs = []
    for i, ((c, s), pivot, tilt) in enumerate(zip(cs, pivots, tilts)):
        d, e = rotation(tilt)
        assert d*d+e*e == c*c+s*s == 1
        # u=(d,-e), n=(e,d), v=c u+s n, z=s u-c n.
        xi, vtail = c*d+s*e, s*d-c*e
        g, gtail = xi+s*d-c*e, vtail-s*e-c*d
        assert g > 1 and abs(gtail) < 1
        a = pivot/d
        w = c+s-1
        p = max(range(4), key=lambda j: abs(private[j][i]))
        selected.append(p)
        tail = -a*e
        assert THETA*abs(tail) < pivot-beta[p]
        k = ONE if c <= F(4, 5) else w/c
        correction = max(0, min(pivot, b[i])-beta[p])*k*xi
        reserve = up(var[p])*max(0, abs(xi)*k-F(86, 100))
        signs.append((correction > 0, reserve > 0))
        credit = max(0, a-b[i])*w
        bottom = beta[p]*(g-1)+correction
        assert (g-1)*pivot < bottom-reserve+credit+THETA*(abs(tail)-tail*gtail)
        charged += bottom
        length = b[i]*(abs(xi)+abs(vtail))
        extra = length*(sum(abs(row[i]) for row in private)-1)
        slack += extra
        n_cost += length+extra-b[i]
        m_cost += abs(tail)+pivot-a
        price += min(a, b[i])*w
    assert selected[:2] == [0, 0]
    assert signs[0] == (True, True)
    assert sum(up(t) for t in var) < F(1015, 1000)*slack
    assert charged < n_cost-F(431, 10000)*slack
    assert price < n_cost + m_cost
    print("near and distant pivots, positive reserve, duplicate column, private kernel")


def negative_correction():
    # A small rotation away from a singular pair reverses the second V component.
    alpha = (F(3, 5), F(4, 5))
    c, s = rotation(F(1, 100000))
    cs = ((F(3, 5), F(4, 5)), (s, c))
    d, e = rotation(F(1, 10000))
    pivot = F(2501, 2500)
    a = pivot/d
    assert 1 < pivot < a < B
    # f=d U alpha-e n_2 and M e_col=a U alpha, so the row tail vanishes.
    xi = [d*u*x-(e*y if i else 0)
          for i, (u, (x, y)) in enumerate(zip(alpha, cs))]
    eta = [d*u*y+(e*x if i else 0)
           for i, (u, (x, y)) in enumerate(zip(alpha, cs))]
    assert xi[1] < 0 < B*abs(xi[1]) < xi[0]
    assert sum(t*t for t in xi+eta) == 1
    g = sum(u*(x+y) for u, x, y in zip(alpha, xi, eta))
    assert g > 1 and THETA*a*e < pivot-1
    corr = (pivot-1)*alpha[1]*xi[1]
    credit = (a-1)*alpha[0]**2*(sum(cs[0])-1)
    dual_tail = a*sum(u*u*(x+y) for u, (x, y) in zip(alpha, cs))-pivot*g
    assert (pivot-1)*(g-1) < corr+credit+THETA*(a*e-dual_tail)
    assert corr < 0
    print("negative correction at an interior duration", pivot)


def eleven_planes():
    a = [F(11-i, 12) for i in range(11)]
    b = [F(5000+i, 10000) for i in range(11)]
    w = [F(6, 25) if i % 2 else F(2, 5) for i in range(11)]
    assert max(b)/min(b) == B
    levels = [t*t for t in b]
    assert sum((v-u)/abs(u+v-2*levels[5])
               for u, v in zip(levels, levels[1:])) > F(7, 2)
    first = sum(x*z for x, z in zip(a[5:], w[5:]))
    second = sum(y*z for y, z in zip(b[:5], w[:5]))
    costs = [sum((x if m else y)*z for x, y, z, m in zip(a, b, w, mask))
             for mask in product((0, 1), repeat=11)]
    assert min(costs) == first + second and costs.count(min(costs)) == 1
    print("eleven levels at price one, second and first", second, first)


if __name__ == "__main__":
    constants()
    three_planes()
    negative_correction()
    eleven_planes()
