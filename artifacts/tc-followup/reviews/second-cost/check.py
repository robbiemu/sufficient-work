"""Independent checks for two columns via the quadratic for the polar factor."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import isqrt


@cache
def root(q):
    scale = 10**80
    k = isqrt(int(q * scale**2))
    lo = F(k, scale)
    hi = lo if lo**2 == q else F(k + 1, scale)
    assert lo**2 <= q <= hi**2
    return lo, hi


@cache
def h(q):
    return tuple(s / (1 + s) for s in root(1 - q))


def column(x, y, a, b, det, p):
    if a == 0:
        return
    z = [F(i*i, a) for i in x]
    length = sum(map(abs, x))
    ends = [root(a)[k] * (1 + sum(u*h(u)[k] for u in z)) for k in (0, 1)]
    if sum(map(bool, x)) <= 2:
        assert ends[0] <= length <= ends[1]
    else:
        assert length > ends[1]

    # The perpendicular component in the column span uses a*y - b*x.
    w = [i*(a*j - b*i) for i, j in zip(x, y)]
    if not any(w):
        assert all(u == v for u, v in zip(z, p) if u)
        return
    delta = sum(u*(h(u)[0] - h(v)[1]) for u, v in zip(z, p))
    assert delta > 0
    for upper in (True, False):
        cross = sum(t*h(v)[(t > 0) == upper] for t, v in zip(w, p))
        assert 8*cross**2 <= 5*delta*a*a*det


def check(rows):
    x, y = zip(*rows)
    a, b, c = sum(i*i for i in x), sum(i*j for i, j in rows), sum(j*j for j in y)
    det = a*c - b*b
    if a + c == 0:
        return True
    r = [i*i + j*j for i, j in rows]
    if det:
        p = [F(c*i*i - 2*b*i*j + a*j*j, det) for i, j in rows]
    else:
        p = [F(u, a+c) for u in r]
    assert sum(p) == 1 + bool(det)
    column(x, y, a, b, det, p)
    column(y, x, c, b, det, p)

    # For N = nuclear norm, N B = M M^T + sqrt(det) P in both ranks.
    length = sum(map(abs, x+y))

    def gap(k):
        n = root(a+c + 2*root(det)[k])[k]
        d = root(det)[1-k]
        cost = sum((u + d*v)*h(v)[1-k] for u, v in zip(r, p))
        return length*n - (a+c+2*d) - cost

    equal = (all(i*j == 0 for i, j in rows)
             and max(sum(map(bool, x)), sum(map(bool, y))) <= 2)
    if equal:
        assert gap(0) <= 0 <= gap(1)
    else:
        assert gap(0) > 0
    return equal


def main():
    # Quotient by row signs and permutations, retaining multiplicities.
    types = [(0, 0), (0, 1), (1, -1), (1, 0), (1, 1)]
    cases = Counter(tuple(sorted(rows)) for rows in product(types, repeat=4))
    total = equal = 0
    for rows, count in cases.items():
        count *= 2**sum(bool(i or j) for i, j in rows)
        total += count
        equal += count*check(rows)
    assert (total, equal) == (3**8, 401)
    print("ternary 4 by 2", total, "row classes", len(cases), "equality", equal)

    assert not check([(4, 8), (3, 6)])
    assert not check([(4, 3), (3, -4)])
    for m in (10, 10**6, 10**12):
        assert check([(m, 0), (1, 0), (0, 3), (0, 4)])
        assert not check([(m, m), (1, 0), (0, 1)])
        u, v = m*m - 1, 2*m
        assert not check([(4*u, 4*v), (3*u, 3*v), (-5*v, 5*u), (-12*v, 12*u)])
    print("repeated, overlapping, separated, nearly parallel and rotated columns passed")

    assert 3*h(F(2, 3))[0]/2 > F(549, 1000)
    assert (root(13)[1]+1)/root(6)[0] - F(3, 2) < F(381, 1000)
    assert sum(F(i, 25)*h(F(i, 25))[0] for i in (9, 16)) == F(2, 5)
    print("plane charge > 0.549, row excess < 0.381, line charge 2/5")


if __name__ == "__main__":
    main()
