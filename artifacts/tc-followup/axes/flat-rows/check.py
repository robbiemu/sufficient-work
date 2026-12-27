"""Rational polynomial certificates for the mixed-cosine row bound."""

from fractions import Fraction as F
from math import comb, factorial, lcm


class Poly(dict):
    """Two-variable power basis with rational coefficients."""

    def __add__(self, other):
        out = Poly(self)
        for key, value in as_poly(other).items():
            out[key] = out.get(key, 0) + value
            if not out[key]:
                del out[key]
        return out

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-1)*other

    def __rsub__(self, other):
        return (-1)*self + other

    def __mul__(self, other):
        out = Poly()
        for (i, j), a in self.items():
            for (k, m), b in as_poly(other).items():
                key = (i+k, j+m)
                out[key] = out.get(key, 0) + a*b
        return out

    __rmul__ = __mul__

    def __pow__(self, n):
        out = as_poly(1)
        for _ in range(n):
            out = out*self
        return out


def as_poly(x):
    return x if isinstance(x, Poly) else Poly({(0, 0): x})


X, Y = Poly({(1, 0): 1}), Poly({(0, 1): 1})


def transpose(rows):
    return list(map(list, zip(*rows)))


def bernstein(row):
    # All Bernstein coefficients multiplied by degree factorial.
    n = len(row)-1
    return [factorial(i)*factorial(n-i)*sum(
        comb(n-j, i-j)*row[j] for j in range(i+1)
    ) for i in range(n+1)]


def coefficients(p):
    n, m = [max(x) for x in zip(*p)]
    den = lcm(*(a.denominator for a in p.values()))
    rows = [[int(p.get((i, j), 0)*den) for j in range(m+1)] for i in range(n+1)]
    return transpose([bernstein(row) for row in transpose([bernstein(r) for r in rows])])


def certify(p):
    grid = coefficients(p)
    assert all(min(row) >= 0 for row in grid)
    return sum(map(len, grid))


def gram(u, v, low_cap, last):
    # Numerator after multiplying the determinant by
    # (2 u D**2 C**2 (u+v))**2.
    C, D = 1+u*u, 1+v*v
    N = (2*u if low_cap else F(1, 4)*C)*D-2*v*v*C
    K = 2*u*D
    L = 2*K*D-N*((1+v)**2 if last else 0)
    d = 2*v*C-N
    R = 4*(v*C-u*D)*C*(u+v)+(2*K*C-N*(1+u)**2)*(u+v-1+u*v)
    return (L*(L*C+4*u*D*d)*(1-u*u)**2*C*(u+v)**2
            - (L*C*C*(u+v)+2*u*D*R)**2)


def middle():
    u = F(1, 8)+F(5, 24)*X
    regions = [('fixed', u, u*F(1, 16)+(F(3, 8)-u*F(1, 16))*Y, False)]
    u = F(16, 125)*X
    regions.append(('small v', u, u*(1+15*Y)*F(1, 16), True))
    for name, v, y in [('large v', F(9, 32)*X, Y),
                       ('largest v', F(3, 32)*(3+X), F(1, 2)*Y)]:
        u = v*(F(7, 8)*v+(1-F(7, 8)*v)*y)
        regions.append((name, u, v, True))
    for name, u, v, cap in regions:
        counts = [certify(gram(u, v, cap, last))
                  for last in (False, True)]
        print('middle', name, *counts)


def upper():
    u = F(1, 8)+F(5, 24)*X
    C = 1+u*u
    s_num, c_num = 1-u*u, 2*u
    h_num = c_num+F(3, 4)*C-s_num
    for t in [F(48, 73), F(81, 100)]:
        p = ((t*(C+c_num)**2-F(1, 4)*(2*s_num+F(1, 4)*C)*C*(1+t))*c_num**2
             - t*(1+t)*h_num**2*C**2)
        print('upper', t, certify(p))
    j_num = F(13, 10)*C-2*s_num
    for sign in [-1, 1]:
        p = ((F(10, 9)*c_num-sign*h_num)*(C+sign*c_num) + j_num*c_num)
        print('upper eigenvalue', sign, certify(p))


def example():
    c = [F(3, 5), F(5, 13), F(7, 25)]
    s = [F(4, 5), F(12, 13), F(24, 25)]
    assert all(x*x + y*y == 1 for x, y in zip(c, s))
    a = [1, F(1, 2), F(1, 2)]
    b = [F(1, 2), F(3, 4), F(1, 2)]
    w = [x + y - 1 for x, y in zip(c, s)]
    first, second = sum(x*y for x, y in zip(a, w)), 0
    vertices = [(second, first)]
    for i in sorted(range(3), key=lambda j: -a[j]/b[j]):
        first -= a[i]*w[i]
        second += b[i]*w[i]
        vertices.append((second, first))
    for second, first in vertices:
        print('vertex', second, first)
    price = F(4, 3)
    support = min(first + price*second for second, first in vertices)
    assert support == sum(min(x, price*y)*z for x, y, z in zip(a, b, w))
    assert support - sum(w)/2 == F(1, 15)
    print('support', price, support)
    billed = F(3, 5) + (1 + (1-F(3, 5)-F(1, 4))/F(4, 5))*F(9, 10) + F(1, 4)
    assert billed**2 > F(36, 10)
    print('one-row obstruction', billed, 'squared slack', F(36, 10)-billed**2)


if __name__ == '__main__':
    middle()
    upper()
    example()
