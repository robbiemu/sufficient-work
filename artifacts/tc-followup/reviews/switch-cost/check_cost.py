"""Independent rational price bounds, finite witnesses and a guarded regression."""

import sys
from fractions import Fraction as Q
from functools import cache
from itertools import pairwise, product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'exact-set-random'))
from check import Reader, oracle
from general import clone


def nonnegative(f, breaks):
    """Test a continuous piecewise quadratic at knots and interior minima."""
    knots = sorted(set(map(Q, breaks)))
    assert all(f(x) >= 0 for x in knots)
    for x, y in pairwise(knots):
        left, mid, right = f(x), f((x+y)/2), f(y)
        # Express f(x+t*(y-x)) as left + linear*t + square*t*t.
        square = 2*(left + right - 2*mid)
        linear = right - left - square
        if square > 0 and -2*square < linear < 0:
            assert 4*square*left >= linear**2


@cache
def threshold(s, cap):
    high = s-cap
    width = cap*(cap-1)/(2*s)

    def reaches(x):
        if width == 0:
            assert s == cap == 1
            return int(x == 0)
        return max(0, min(1, (high-x)/width))

    knots = (0, max(0, high-width), high)

    def margin(z):
        h = int(s-z)
        saved = (h*(s-z) - Q(h*(h+1), 2))/s
        return cap - (s-z) + reaches(z)*saved

    nonnegative(margin, (*knots, *range(1, int(high)+1)))
    return knots, reaches


def bounds(a, b):
    ca, cb = Q(a+1, 2), max(Q(b+1, 2), Q(b-a))
    ka, fa = threshold(a, ca)
    kb, fb = threshold(b, cb)
    r = 1/(b/ca + a/cb)
    p = r*b/ca
    assert p*ca/b == (1-p)*cb/a == r
    h = int(ca)
    if a > 1:
        assert Q(sum(a-i for i in range(1, h+1)), a*(a-1)) >= Q(1, 4)

    # Beyond the upper threshold the respective switching term vanishes.
    assert kb[-1] <= a and ka[-1] < cb
    nonnegative(lambda x: r*(a+b-x) - p*(ca-(a-x)/4) - (1-p)*(x+1)*fb(x)/2, kb)
    nonnegative(lambda y: r*(a+b-y) - p*y*fa(y) - (1-p)*min(y, cb), ka)


def report(q, v):
    return sum(x*y for x, y in zip(q, v)), sum(y*y for y in v)


def witnesses(q, row, side):
    """Score actual completions, including long tails and attained extrema."""
    def score(v):
        dot, norm = report(q, v)
        return Q(side*dot*abs(dot), norm)

    values = []
    for k in range(1, len(q)+1):
        prefix = row[:k]
        dot, norm = report(q, prefix)
        scales = [10_000]
        if dot:
            scales.append(Q(norm, abs(dot)))
        options = [score(row)] + [score(prefix + tuple(t*m*x for x in q[k:]))
                                  for m in scales for t in (-1, 1)]
        values.append((min(options), max(options)))
    return values


def finite(q, alphabet):
    n = 3
    levels = range(len(q))
    tails = [sum(x*x for x in q[h+1:]) for h in levels]
    depths = list(product(levels, repeat=n))
    schedules = [(0, 1)] if len(q) == 2 else [(0, 0, 1), (0, 1, 1), (0, 1, 100)]
    totals = [[sum(c[h] for h in d) for d in depths] for c in schedules]
    cases = strict = 0
    for side in (-1, 1):
        menu = {v: witnesses(q, v, side) for v in alphabet}
        for rows in product(alphabet, repeat=n):
            def read(i, h):
                return report(q, rows[i][:h+1])

            def key(i, h, end):
                return menu[rows[i]][h][end], -side*i

            true = sorted(range(n), key=lambda i: key(i, -1, 0), reverse=True)
            for s in (1, 2):
                wins, rest, _, cut, need = oracle(n, s, side, tails, read)
                w, o = (key(i, -1, 0) for i in true[s-1:s+1])
                assert wins == set(true[:s]) and rest == set(true[s:])
                assert (cut[0], cut[2]) == w
                for i in wins:
                    assert need[i] == next(h for h in levels if key(i, h, 0) > o)
                for i in rest:
                    assert need[i] == next(h for h in levels if key(i, h, 1) < w)
                safe = [j for j, d in enumerate(depths)
                        if min(key(i, d[i], 0) for i in wins) >
                        max(key(i, d[i], 1) for i in rest)]
                first = next(h for h in levels if h == levels[-1] or tails[h] <= w[0])
                for c, costs in zip(schedules, totals):
                    x, y = (sum(c[-1]-c[need[i]] for i in ids) for ids in (wins, rest))
                    z = (n-s)*(c[-1]-c[first])
                    assert min(costs[j] for j in safe) == n*c[-1]-max(x, y)
                    assert y <= z and max(0, x-y) <= max(0, s*c[-1]-z)
                    if y < z:
                        assert (n-s)*x <= s*y
                        strict += 1
                    if q == (0, 1):
                        assert x == y == 0
                    cases += 1
    return cases, strict


def regression():
    """Exercise the archived reader with next-prefix-only callbacks."""
    q = (1, 1, 1)
    rows = [(1, 1, 1)]*6 + [(1, 0, -1)] + [(-1, 0, -2)]*15
    prices = [0, 1, 100]

    def guarded(depth):
        def read(i, h):
            assert 0 <= i < 22 and h == depth[i]+1 <= 2
            depth[i] = h
            return report(q, rows[i][:h+1])
        return read

    def copy_at(reader, flip=False):
        r = clone(reader, flip)
        r.read = guarded(r.depth[:])
        return r

    def cost(reader):
        return sum(prices[h] for h in reader.depth)

    for first in [None, *range(7, 22)]:
        large = first is not None
        start = Reader(22, 15 if large else 7, -1 if large else 1, [2, 1, 0],
                       guarded([-1]*22))
        if large:
            assert start.bound(prices) == 700
            assert start.designate(first) == first
            assert start.depth[:7] == [1]*7 and start.bound(prices) == 693
            stay = copy_at(start)
            for i in range(7, 22):
                if i != first:
                    assert stay.designate(i) == i and stay.bound(prices) == 693
            assert cost(stay) == 1507
        for rank in range(7):
            reader = copy_at(start, flip=large)
            order = list(range(6))
            order.insert(rank, 6)
            for j, i in enumerate(order):
                if j <= rank:
                    assert reader.bound(prices) == 1500
                assert reader.designate(i) == i
                if i == 6:
                    assert reader.bound(prices) == 0
                    stop = copy_at(reader)
                    assert stop.finish_other() == set(range(7))
                    assert cost(stop) == 1507 + 99*(rank+1)
            assert cost(reader) == 2200

    switch = Q(7, 100)/Q(28, 15)
    mean = Q(sum(99*i for i in range(1, 8)), 7)

    def ratio(extra):
        return 1 + (30*mean + 7*switch*extra)/(37*1507)

    assert ratio(mean) == Q(123169, 101380) < Q(45, 37)
    assert ratio(693) == Q(493243, 405520) > Q(45, 37)
    print('7 of 22', ratio(mean), '<', Q(45, 37), '<', ratio(693))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    sizes = [(a, b) for b in range(1, 65) for a in range(1, b+1)]
    sizes += [(1, 10000), (7, 10000), (999, 1999), (1000, 1000)]
    for pair in sizes:
        bounds(*pair)
    print(len(sizes), 'size pairs checked over continuous threshold ranges')
    menu = [(s, s*u, s*v) for s in (-1, 1) for u, v in ((1, 1), (-3, -3), (0, 0), (0, -1))]
    for query in [(1, 1, 1), (1, 0, 1), (0, 1)]:
        print(query, 'cut-schedule cases and strict y < z',
              finite(query, menu if len(query) == 3 else list(product((-1, 1), (-1, 0, 1)))))
    regression()
