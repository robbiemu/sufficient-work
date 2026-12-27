"""Directed rational enclosures for the column dual in README.md."""
from fractions import Fraction as F
from math import isqrt
from random import Random

D = 1 << 96


def root(x):
    x = F(x)
    a = isqrt(x.numerator * D**2 // x.denominator)
    if a * a == x*D**2:
        return F(a, D), F(a, D)
    return F(a, D), F(a+1, D)


def h(x):
    return tuple(a/(1+a) for a in root(1-x))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def reflect(x, a):
    t = 2 * dot(x, a)/dot(a, a)
    return [y-t*z for y, z in zip(x, a)]


def bounds(frame):
    t = frame[0]
    assert all(dot(x, y) == (i == j) for i, x in enumerate(frame)
               for j, y in enumerate(frame))
    p = [dot(row, row) for row in zip(*frame)]
    lo = sum(a*a*h(a*a)[0] for a in t)
    hi = sum(a*a*h(a*a)[1] for a in t)
    lower = sum(a*a*h(b)[0] for a, b in zip(t, p))
    top = sum(a*a*h(b)[1] for a, b in zip(t, p))
    v = [a*(1+h(b)[0]) for a, b in zip(t, p)]
    n = root(sum(dot(v, u)**2 for u in frame))[1] + F(1, D)
    # Rounding each h down changes the norm by at most 1/D.
    assert sum(map(abs, t)) >= 1+hi
    assert 1+lo >= n+F(7, 16)*(hi-lower)
    assert lo > top  # nonzero slack in these interior tests


def main():
    a, b = F(4, 5), F(3, 5)
    assert sum(t*t*h(t*t)[0] for t in (a, b)) <= a+b-1 == F(2, 5)
    assert a+b-1 <= sum(t*t*h(t*t)[1] for t in (a, b))
    assert 3*(root(3)[0]-1)/4 > F(549, 1000)
    assert 2*root(F(13, 24))[1] + root(F(1, 6))[1]-F(3, 2) < F(381, 1000)
    print("two coordinates 2/5, three-coordinate lower >549/1000, row <381/1000")
    rng = Random(20261226)
    ntest = 0
    for n in range(3, 9):
        for r in range(2, n+1):
            for _ in range(12):
                f = [[F(i == j) for j in range(n)] for i in range(r)]
                for _ in range(3):
                    q = [F(rng.randint(1, 32)) for j in range(n)]
                    f = [reflect(x, q) for x in f]
                bounds(f)
                ntest += 1
    print("strict rational column checks", ntest)


if __name__ == "__main__":
    main()
