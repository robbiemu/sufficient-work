"""Independent one-step certificates by enumerating completions and revealed sets."""
from itertools import product, permutations
from fractions import Fraction
from scan import front, high, reverse


def actual(x, y, i):
    return Fraction((x+y)*abs(x+y), x*x+y*y), -i


def drive(xs, ys, k, sign):
    def read(i, j):
        x, y = xs[i], ys[i] if j else 0
        return x+y, x*x+y*y
    return front(len(xs), k, [1, 2], read, sign)


def exhaustive():
    # For the allowed original rows, these alternatives suffice to witness
    # every ambiguous comparison, including equality and priority at zero.
    n = 4
    indices = range(n)
    options = {-1: (-8, -1, 0, 1, 8), 1: (-8, -1, 0, 1, 8)}
    checks = 0
    for x in product((-1, 1), repeat=n):
        attain = [[actual(x[i], r, i) for r in options[x[i]]] for i in indices]
        for y in product((-1, 0, 1), repeat=n):
            scores = [actual(x[i], y[i], i) for i in indices]
            order = sorted(indices, key=scores.__getitem__, reverse=True)
            for k in range(1, n):
                prices = []
                for mask in range(1 << n):
                    rows = [[scores[i]] if (mask>>i)&1 else attain[i] for i in indices]
                    if min(min(rows[i]) for i in order[:k]) > max(max(rows[i]) for i in order[k:]):
                        prices.append(mask.bit_count())
                answers = [drive(x, y, k, sign) for sign in (1, -1)]
                assert all(r['winners'] == sorted(order[:k]) for r in answers)
                p, m = [len(r['path']) for r in answers]
                assert min(p, m) == min(prices)
                for t, other in zip(answers, (m, p)):
                    lo, hi = t['opposite']
                    assert lo <= other <= hi
                assert p*(n-k) <= n*min(prices) and m*k <= n*min(prices)
                checks += 1
    print(checks, 'one-step panels. Costs, winners, bracket, and ratios reproduced')


def adversary():
    # On the all-extreme transcript pick the first side a deterministic
    # algorithm would finish. Make its last purchased score zero instead.
    count = 0
    for k in range(1, 6):
        n = 6
        xs = [1]*k + [-1]*(n-k)
        for order in permutations(range(n)):
            first = min(max(order.index(i) for i in group) for group in
                        (range(k), range(k, n)))
            j = order[first]
            ys = xs.copy()
            ys[j] *= -1
            s = sorted([actual(xs[i], ys[i], i) for i in range(n)], reverse=True)
            assert [z for z, i in s].count(0) == 1
            assert set(-i for z, i in s[:k]) == set(range(k))
            remaining = order[first+1:]
            assert remaining and all(xs[i] == -xs[j] for i in remaining)
            # Its true tie at zero can be crossed by any unqueried opposite row.
            for i in remaining:
                assert xs[j]*(xs[i]+3*xs[j]) > 0
            opp = n-k if j < k else k
            assert min(len(drive(xs, ys, k, side)['path']) for side in (1, -1)) == opp
            count += 1
    print(count, 'six-row first-completion paths challenged')
    x = [1]*16 + [-1]*48
    y = x[:]
    y[15] = -1
    a, b = [drive(x, y, 16, side) for side in (1, -1)]
    assert len(a['path']) == 64 and len(b['path']) == 48
    print('16 of 64 sharp example, upper 64 and lower 48')
    # A single threshold exactly at a proper endpoint. Positive interior
    # maxima are attained. At nonpositive visible dot the endpoint is open.
    assert high(1, 1, 1, 0, 1) == (2, 0, 0)
    assert high(-1, 1, 1, 0, 1) < (1, 0, -99)
    assert reverse(high(1, 1, 1, 1, -1)) > (-1, 0, 0)
    assert drive([1, 1], [1, 1], 1, 1)['depths'] == [1, 0]
    assert drive([-1, 1], [0, 0], 1, 1)['depths'] == [0, 1]
    # A later report that violates a former interval must fail closed.
    for energy, f in [([1, 1], lambda i, j: (1, 1)),
                      ([1, 2], lambda i, j: (0, 0)),
                      ([1, 2], lambda i, j: (1., 1)),
                      ([1, 2], lambda i, j: (-1, 1) if j == 0 else (2, 2))]:
        try:
            front(2, 1, energy, f)
        except ValueError:
            pass
        else:
            raise AssertionError('unsupported data')
    print('closed endpoint, open endpoint, priority tie, and four rejection controls checked')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    adversary()
    exhaustive()
