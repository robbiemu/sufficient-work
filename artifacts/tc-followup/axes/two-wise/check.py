"""Enumerate every coupled state on K4 in the field Q(sqrt(2))."""
from fractions import Fraction as F
from itertools import combinations, product
from typing import NamedTuple


class Q(NamedTuple):
    a: F
    b: F

    def __add__(x, y):
        return Q(x.a+y.a, x.b+y.b)

    def __sub__(x, y):
        return Q(x.a-y.a, x.b-y.b)

    def __mul__(x, y):
        return Q(x.a*y.a+2*x.b*y.b, x.a*y.b+x.b*y.a)

    def inverse(x):
        den = x.a*x.a-2*x.b*x.b
        return Q(x.a/den, -x.b/den)

    def positive(x):
        if x.a >= 0 and x.b >= 0:
            return bool(x.a or x.b)
        if x.a <= 0 and x.b <= 0:
            return False
        return (x.a*x.a > 2*x.b*x.b) == (x.a > 0)


ONE = Q(F(1), F(0))
ZERO = Q(F(0), F(0))
EDGES = tuple(combinations(range(4), 2))


def law(p):
    q = p*(ONE-p).inverse()
    for gates in product((0, 1), repeat=4):
        prior = ONE
        for bit in gates:
            prior = prior*(p if bit else ONE-p)
        choices = []
        for i, j in EDGES:
            u, v = gates[i], gates[j]
            if u or v:
                choices.append([((u*v, u*v), ONE)])
            else:
                choices.append([((0, 0), ONE-q-q), ((1, 0), q), ((0, 1), q)])
        for draws in product(*choices):
            letters, probability = list(gates), prior
            for values, prob in draws:
                letters.extend(values)
                probability = probability*prob
            if probability != ZERO:
                yield letters, probability


def check(p):
    mass = ZERO
    first = [ZERO]*16
    second = {(i, j): ZERO for i, j in combinations(range(16), 2)}
    triple = ZERO
    n = 0
    for word, q in law(p):
        assert q.positive()
        n += 1
        mass += q
        active = [i for i, a in enumerate(word) if a]
        for i in active:
            first[i] += q
        for i, j in combinations(active, 2):
            second[i, j] += q
        for k, (i, j) in enumerate(EDGES):
            # Signs in the private column are opposite.
            assert word[i]*word[4+2*k] == word[j]*word[5+2*k] == word[i]*word[j]
        if word[0]*word[1]*word[4]:
            triple += q
    assert mass == ONE and all(x == p for x in first)
    assert all(x == p*p for x in second.values())
    assert triple == p*p != p*p*p
    print("squared magnitude", (p*p).a, "states", n,
          "pairs", len(second), "zero sums", len(EDGES)*n, "triple differs")


if __name__ == "__main__":
    assert __debug__
    check(Q(F(0), F(1, 16)))       # sqrt(1/128)
    check(Q(F(1, 16), F(0)))       # sqrt(1/256)
    check(Q(F(1, 3), F(0)))        # exact feasibility boundary
    for x, y in [(F(1, 8), F(1, 16)), (F(1, 16), F(1, 8)), (F(17, 50), F(17, 50))]:
        assert x*y > min(x*x, y*y) or x == y and 4*x-3*x*x > 1
        print("local obstruction", x, y)
