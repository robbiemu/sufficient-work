"""Independent exact interpolation checks for the mixed principal cosine bound."""

from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, factorial, lcm


@cache
def interpolation(n):
    """Columns are n! times Lagrange basis polynomials on nodes 1,...,n+1."""
    columns = []
    for j in range(1, n + 2):
        coeff = [(-1)**(n + 1 - j) * comb(n, j - 1)]
        for k in range(1, n + 2):
            if k != j:
                coeff = [b - k*a for a, b in zip(coeff + [0], [0] + coeff)]
        columns.append(coeff)
    return list(zip(*columns))


def transform(rows, n):
    return [[sum(w*v for w, v in zip(weights, col)) for col in zip(*rows)]
            for weights in interpolation(n)]


def certify(name, polynomial, n, m=0):
    """Use x=p/(1+p), y=q/(1+q) and recover the cleared power coefficients."""
    def evaluate(p, q):
        return polynomial(F(p, 1+p), F(q, 1+q)) * (1+p)**n * (1+q)**m

    samples = [[evaluate(p, q) for q in range(1, m+2)] for p in range(1, n+2)]
    den = lcm(*(a.denominator for row in samples for a in row))
    rows = [[a.numerator * (den // a.denominator) for a in row] for row in samples]
    coeff = transform(list(zip(*transform(rows, n))), m)
    values = [a for row in coeff for a in row]
    assert min(values) >= 0 and max(values) > 0, name
    for p, q in [(n+2, m+2), (F(1, 3), F(2, 5))]:
        actual = sum(a*p**i*q**j for j, row in enumerate(coeff)
                     for i, a in enumerate(row))
        assert actual == den * factorial(n) * factorial(m) * evaluate(p, q)
    print(name, "coefficients", len(values), "zero", values.count(0))


def region(name, x, y):
    if name == "constant":
        u = F(1, 3) - F(5, 24)*x
        return u, (1-y)*F(3, 8) + y*u/16
    if name == "below":
        u = (1-x)*F(16, 125)
        return u, u*(1-F(15, 16)*y)
    if name == "above":
        v, a = (1-x)*F(9, 32), 1-y
    else:
        assert name == "top"
        v, a = (1-x)*F(3, 8) + x*F(9, 32), (1-y)/2
    return v*a + (1-a)*7*v*v/8, v


def determinant(name, endpoint, x, y):
    u, v = region(name, x, y)
    C, D = 1+u*u, 1+v*v
    c, s = 2*u/C, (1-u*u)/C
    t, mu = 2*v/D, 2*v*v/D
    cap = F(1, 4) if name == "constant" else c
    k = (cap-mu)/c
    z = endpoint*(1+t)
    L, d, A = 2-k*z, t-k*c, 2-k*(1+c)
    R = 2*(t-c) + A*c*(1-(1-u*v)/(u+v))
    return ((L+2*d)*L*s*s - (L+R)**2) * (2*u*D**2*C**2*(u+v))**2


def upper(t, sign, x, _):
    u = F(1, 3) - F(5, 24)*x
    C = 1+u*u
    c, s = 2*u/C, (1-u*u)/C
    h = 1+(F(3, 4)-s)/c
    if sign:
        a = F(9, 10)
        eigenvalue = 1/a + (2*a-2*s-F(1, 2))/(1+sign*c) - sign*h
        return eigenvalue * (C+sign*2*u) * 2*u
    remainder = t/(1+t)*(1+c)**2 - t*h*h - F(1, 4)*(2*s+F(1, 4))
    return remainder * C**2 * (2*u)**2


def certificates():
    for name in ("constant", "below", "above", "top"):
        degrees = (24, 10) if name in ("constant", "below") else (38, 14)
        for end in (0, 1):
            certify(f"{name} {end}", lambda x, y: determinant(name, end, x, y),
                    *degrees)
    for t in (F(48, 73), F(81, 100)):
        certify(f"remainder {t}", lambda x, y: upper(t, 0, x, y), 8)
    for sign in (-1, 1):
        certify(f"eigenvalue {sign}", lambda x, y: upper(None, sign, x, y), 4)


def examples():
    # Enumerate all whole-plane assignments at the stated three-plane prices.
    first = (1, F(1, 2), F(1, 2))
    second = (F(1, 2), F(3, 4), F(1, 2))
    w = (F(2, 5), F(4, 13), F(6, 25))
    costs = [(sum(b*s*q for b, s, q in zip(second, mask, w)),
              sum(a*(1-s)*q for a, s, q in zip(first, mask, w)))
             for mask in product((0, 1), repeat=3)]
    vertices = [(0, F(219, 325)), (F(1, 5), F(89, 325)),
                (F(8, 25), F(2, 13)), (F(179, 325), 0)]
    for i, price in enumerate((2, 1, F(2, 3))):
        support = min(y+price*x for x, y in costs)
        assert sorted((x, y) for x, y in costs if y+price*x == support) == vertices[i:i+2]
    value = min(y+F(4, 3)*x for x, y in costs)
    assert value == F(527, 975) and value - sum(w)/2 == F(1, 15)
    print("assignments", len(costs), "vertices", len(vertices), "support", value)

    # Internal bisectors at c=3/5, 4/5 and 5/8.
    for c, s in [(F(3, 5), F(4, 5)), (F(4, 5), F(3, 5))]:
        assert c*c+s*s == 1
        h = 1+(F(3, 4)-s)/c
        charge = s+h*(1+c)/2+F(1, 4)
        excess = charge**2-2*(1+c)
        assert (excess > 0) == (c == F(4, 5))
        print("bisector", c, "squared charge minus squared cost", excess)
    a, b = F(25, 4), F(577, 160)
    assert a*a > 39 and b*b > 13 and 3*a+40*b == 163
    print("bisector 5/8 strict overcharge")


if __name__ == "__main__":
    certificates()
    examples()
