"""Small independent exact checks for the pointwise direction bound."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, comb, floor


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def key(q, g):
    # Signed square, omitting only the common query normalization.
    t = dot(q, g)
    return Q(t * abs(t), dot(g, g))


def result(q, rows, k=1, visible=2):
    n = len(rows)

    def pick(d):
        order = sorted(range(n), key=lambda i: (-key(q[:d], rows[i][:d]), i))
        return frozenset(order[:k])

    def update(ids):
        # n times the centered update by subtracting two means.
        return tuple(n * sum(col[i] for i in ids) - k * sum(col)
                     for col in zip(*rows, strict=True))

    head, full = pick(visible), pick(len(q))
    x, y = update(head), update(full)
    a, b, c = dot(x, x), dot(y, y), dot(x, y)
    return head, full, (a, b, c), passes(a, b, c)


def passes(a, b, c):
    return a * b > 0 and c >= 0 and 25 * c * c >= 16 * a * b


def two_rows():
    q = (1, 0, 1)
    for heads, swaps in [
        (((1, 2), (1, 3)), [(-2, 0), (0, 2)]),
        (((1, 0), (1, 2)), [(0, 3)]),
        (((-1, 2), (-1, 0)), [(-3, 0)]),
    ]:
        for u, v in [(0, 0)] + swaps:
            g = (heads[0] + (u,), heads[1] + (v,))
            s, f, (a, b, c), good = result(q, g)
            assert good == (s == f) == (u == v == 0)
            assert a == b == abs(c) > 0

    # At |u| = 2 the outsider can tie exactly and wins only with priority.
    for reverse, u in product((False, True), (-2, 2)):
        g = [(1, 0, 0), (1, 2, u)]
        if reverse:
            g.reverse()
        assert result(q, g)[-1] == (u < 0 or not reverse)
    assert result(q, [(1, 0, 1), (1, 0, -1)])[-1]
    assert result(q, [(1, 0, 1)] * 2)[2:] == ((0, 0, 0), False)
    assert passes(1, 25, 4)
    print("strict cut, both endpoints, priority, zero update, cosine equality passed")


def fixed_length():
    q = (1, 0, Q(1, 8), 0)
    first = [(1, 0, -1, 6), (1, 1, 1, 6)]
    for u in [(6, 0), (-6, 0), (0, -6), (0, 6)]:
        g = first + [(-1, 0) + u]
        s, f, gram, good = result(q, g)
        assert s == {0} and f == {1} and good == (u != (0, 6))
        assert key(q, g[2]) < 0
        if not u[0]:
            assert key(q, g[2]) == Q(-1, 37)
        print("hidden", u, "Gram", gram, "pass", good)

    for u in (-7, 7):
        g = [row[:3] for row in first] + [(-1, 0, u)]
        s, f, gram, good = result(q[:3], g)
        assert s == {0} and f == {1} and good
        assert gram == (63 + 6 * u, 66 - 6 * u, 42)
    assert not passes(63, 66, 42)
    print("one-dimensional sphere passes both signs, ball admits a false failure")


def gap(n, k, v, size):
    # Enumerate a finite subfamily of completions without assuming a bad pair.
    q = (1, v)
    h = [1] * k + [-1] * (n - k)
    bad = set()
    for u in product((-size, 0, size), repeat=n):
        rows = list(zip(h, u, strict=True))
        if not result(q, rows, k, 1)[-1]:
            bad.add(frozenset(i for i, x in enumerate(u) if x))
    minimal = {d for d in bad if not any(t < d for t in bad)}
    assert minimal == {frozenset((i, j)) for i in range(k) for j in range(k, n)}
    hset = range(k) if 2 * k <= n else range(k, n)
    m = len(hset)
    # Check the omission LP primal and the disjoint-pair upper bound.
    for alpha, cap in product((Q(0), Q(1, 20), Q(3, 4), Q(1)), range(m + 1)):
        p = min(Q(1), alpha * m / (m - cap)) if cap < m else Q(1)
        probes = m * max(Q(0), 1 - alpha / p) if p else Q(0)
        assert ceil(probes) <= cap
        mass = {}
        for b in {floor(probes), ceil(probes)}:
            prob = p * (1 - abs(probes - b)) / comb(m, b)
            for ids in combinations(hset, b):
                mass[frozenset(range(n)) - set(ids)] = prob
        assert sum(mass.values()) == p
        assert all(sum(x for o, x in mass.items() if d <= o) <= alpha for d in bad)
        saved = sum(len(o) * x for o, x in mass.items())
        assert saved == min(n * p, alpha * m + (n - m) * p)
        if cap == m and alpha == Q(1, 20):
            print("gap", n, k, "minimal supports", len(minimal), "max saved", saved)


if __name__ == "__main__":
    two_rows()
    fixed_length()
    gap(2, 1, Q(1, 4), 5)
    gap(4, 2, 1, 2)
    gap(5, 2, Q(1, 4), 5)
    gap(5, 3, Q(1, 4), 5)
    risk = Q(1, 20)
    assert 64 * (1 - risk) == Q(304, 5) and 64 * risk / (64 - 32) == Q(1, 10)
    print("64 rows, full J, min expected paid 304/5, max approval at cap 32 is 1/10")
