"""Exact finite checks for rank-tail, product-lower and signed-lower.

Matrices use raw integer entries. These examples do not test asymptotic tails.
"""

from fractions import Fraction
from math import gcd, isqrt
from random import Random


def transpose(a):
    return list(zip(*a))


def multiply(a, b):
    out = []
    for row in a:
        acc = [0] * len(b[0])
        for x, other in zip(row, b):
            if x:
                acc = [y + x*z for y, z in zip(acc, other)]
        out.append(acc)
    return out


def subtract(a, b):
    return [[x-y for x, y in zip(r, s)] for r, s in zip(a, b)]


def inner(a, b):
    return sum(x*y for r, s in zip(a, b) for x, y in zip(r, s))


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def rank(a):
    # Integer elimination over Q, removing common factors to limit growth.
    pivots = {}
    for row in a:
        for i in range(len(row)):
            x = row[i]
            if not x:
                continue
            if i not in pivots:
                pivots[i] = row
                break
            p = pivots[i]
            row = [p[i]*y - x*z for y, z in zip(row, p)]
            d = gcd(*row)
            if d > 1:
                row = [y//d for y in row]
    return len(pivots)


def tree(m, rng):
    if m == 1:
        return [[1]]
    b = m//4
    children = [tree(b, rng) for _ in range(4)]
    perm = [range(b)] + [rng.sample(range(b), b) for _ in range(3)]
    return [[(1-2*(a == j))*x for j in range(4) for x in children[j][perm[j][u]]]
            for u in range(b) for a in range(4)]


def regular(a):
    n = len(a)
    assert all(abs(x) == 1 for row in a for x in row)
    assert all(sum(row) == isqrt(n) for row in a + transpose(a))
    assert multiply(a, transpose(a)) == [[n*(i == j) for i in range(n)] for j in range(n)]


def stage(n, digit, rng):
    blocks = [tree(n, rng) for _ in range(n)]
    for block in blocks:
        regular(block)
    coords = [divmod(i, n) for i in range(n*n)]
    return [[blocks[p[1-digit]][p[digit]][q[digit]] if p[1-digit] == q[1-digit] else 0
             for q in coords] for p in coords]


def trace_check(f, g, fp, gp):
    m, mp = multiply(g, f), multiply(gp, fp)
    regular(m)
    regular(mp)
    n = len(m)
    # O and UV both carry a factor n. Compute E from the difference Gram.
    o = multiply(transpose(mp), m)
    uv = multiply(multiply(f, transpose(fp)), multiply(transpose(gp), g))
    t, t2 = trace(uv), inner(uv, transpose(uv))
    assert (t, t2) == (trace(o), inner(o, transpose(o)))
    delta = subtract(m, mp)
    e = multiply(transpose(delta), delta)
    assert trace(e) == 2*n*n - 2*t
    assert inner(e, e) == 6*n**3 - 8*n*t + 2*t2
    bound = Fraction(trace(e)**2, inner(e, e))
    actual = rank(delta)
    assert 0 < bound <= actual < n
    print("grid", n, "trace bound", bound, "rank", actual)


def crossed():
    r = tree(4, Random(0))
    pr = [r[1], r[0], r[2], r[3]]
    # The input is I_4, so the first intermediates are R and PR themselves.
    y = multiply(r, transpose(r))
    assert y == multiply(pr, transpose(pr))
    for a, b in [(r, pr), (pr, r)]:
        z = multiply(a, transpose(b))
        assert inner(z, z) == inner(y, y) == 64
        assert inner(z, y) == 32
    print("order 4 matched projection", inner(y, y), "crossed", inner(z, y))


def signed(n, a, b, ap, bp):
    # Coordinates (Alice, Bob). U carries a factor n and X a factor sqrt(n).
    u = multiply(transpose(ap), a)
    x = subtract(b, bp)

    def cut(left):
        return [[v if left(i//n) and not left(j//n) else 0 for j, v in enumerate(row)]
                for i, row in enumerate(u)]

    c = cut(lambda i: i % 2 == 0)
    cx = multiply(c, x)
    weights = [sum(v*v for v in col) for col in transpose(c)]
    diagonal = sum(w * sum(v*v for v in row) for w, row in zip(weights, x))
    assert inner(cx, cx) == diagonal > 0
    energy = Fraction(diagonal, n**3)
    projected = rank(cx)
    assert energy <= 4*projected
    # Splitting between whole root children retains no off-diagonal mass.
    bad = cut(lambda i: i < n//2)
    assert inner(bad, bad) == 0
    print("signed energy", energy, "projected rank", projected, "half cut", inner(bad, bad))


def projection():
    f = [[1, 1], [1, -1]]
    jf = multiply([[0, -1], [1, 0]], f)
    assert multiply(transpose(jf), f) == [[0, -2], [2, 0]]
    # Equation (7) with B_L = F and w'_L = -w_R. Clear sqrt(2).
    for w, count in [([1, 2], 1), ([0, 0], 2)]:
        rhs = multiply([[-v for v in w]], transpose(f))[0]
        images = [multiply([w], transpose(b))[0] for b in (f, jf)]
        if count == 1:
            assert images == [[3, -1], [1, 3]]
        assert sum([-v for v in image] == rhs for image in images) == count
        print("w_R", w, "compatible letters", count)


if __name__ == "__main__":
    rng = Random(37)
    n = 16
    a, b, ap, bp = [stage(n, i, rng) for i in (0, 1, 0, 1)]
    trace_check(a, b, ap, bp)
    crossed()
    signed(n, a, b, ap, bp)
    projection()
