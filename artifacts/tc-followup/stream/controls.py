"""All permutations and chunks on small exact problems."""
from fractions import Fraction
from itertools import permutations, product
from math import factorial
from replay import exact, high, cutoff_stream, waves, uniform, once


def run(xs, ys, k):
    n = len(xs)
    keys = [(high(x, 1, 1, i, 1), exact(x+y, 1+y*y, i, 1))
            for i, (x, y) in enumerate(zip(xs, ys))]
    truth = sorted(range(n), key=lambda i: keys[i][-1], reverse=True)
    f = sorted(truth[:k])
    def read(i, h):
        return keys[i][h]
    visits, rows = uniform(keys, k)
    summed = 0
    for order in permutations(range(n)):
        for size in (1, 2, 3, 4):
            r = cutoff_stream(order, k, 1, read, size)
            assert r['ids'] == f
            if size == 1:
                assert r['visits'] == r['dense'] == r['full']
                summed += r['visits']
            assert r['visits'] <= r['dense'] <= n
    assert Fraction(summed, factorial(n)) == visits == rows
    best = waves(n, k, 1, read)
    assert best['ids'] == f == once(n, k, 1, read, 1)['ids']
    fixed = once(n, k, 1, read, 0)
    assert fixed['ids'] == f and best['visits'] == fixed['visits']
    return visits


if __name__ == '__main__':
    assert __debug__
    # By symmetry this subset includes both signs, ties and interior scores.
    count = 0
    for x in product((-1, 1), repeat=4):
        for y in product((-1, 1), repeat=4):
            for k in (1, 2, 3):
                run(x, y, k)
                count += 1
    print(count, 'panels. All 24 orders, four chunk sizes, two single depths, waves, and uniform formula')
    assert run((-1, -1, -1, 1), (-1, -1, -1, 1), 1) == Fraction(5, 2)
    print('one large winner at a uniform rank among four costs exactly 5/2')
