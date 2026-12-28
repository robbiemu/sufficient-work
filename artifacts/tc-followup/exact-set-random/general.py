"""Integrate the all-sizes policy over thresholds and label choices."""

from copy import copy
from fractions import Fraction as Q
from itertools import pairwise, product
from random import Random

from check import Reader, inputs, oracle, reverse


def thresholds(s, t, cap, prices):
    """Partition the continuous law at every possible observed Z."""
    high = s - cap
    width = cap * (cap-1) / (2*s)
    if not width:
        yield high, Q(1)
        return
    low = high - width
    points = {low, high}
    for c in prices:
        z = t * (1 - Q(c, prices[-1]))
        if low < z < high:
            points.add(z)
    for u, v in pairwise(sorted(points)):
        yield (u+v)/2, (v-u)/width


def clone(reader, flip=False):
    result = copy(reader)
    result.depth = reader.depth[:]
    if flip:
        result.s, result.t = reader.t, reader.s
        result.side = -reader.side
        result.paid = [[(reverse(u), reverse(l)) for l, u in row]
                       for row in reader.paid]
    else:
        result.paid = [row[:] for row in reader.paid]
    return result


def expected(query, rows, a, prices, *, boundary=False, allow_return=True):
    n, b = len(rows), len(rows)-a
    assert 1 <= a <= b
    ca, cb = Q(a+1, 2), max(Q(b+1, 2), Q(b-a))
    r = 1 / (b/ca + a/cb)
    tails, read = inputs(query, rows)
    # Full data here supply the answer and price only to the terminal check.
    winners, losers, _, _, need = oracle(n, a, 1, tails, read)
    x, y = (sum(1-Q(prices[need[i]], prices[-1]) for i in group)
            for group in (winners, losers))
    opt = n - max(x, y)

    def terminal(reader, answer):
        assert answer == (winners if reader.side == 1 else losers)
        cost = sum(Q(prices[h], prices[-1]) for h in reader.depth)
        assert opt <= cost <= n
        return cost

    def trace(reader, threshold, done, returning, pivot_rank):
        bound = Q(reader.bound(prices), prices[-1])
        if bound <= threshold and (returning or len(done) <= reader.s-bound):
            if reader.side == -1 and allow_return:
                return trace(clone(reader, flip=True), cb, set(), True, pivot_rank)
            return terminal(reader, reader.finish_other())
        if len(done) == reader.s:
            return terminal(reader, done)
        labels = sorted(reader.sets(reader.depth)[0] - done)
        if boundary:
            # In the 22-row regression the two ordinary types are identical
            # within each side. The exceptional label is 6. Enumerate its
            # uniform rank, taking the other labels in increasing order.
            if reader.side == 1 and len(done) == pivot_rank:
                labels = [6]
            else:
                labels = labels[:1]
        total = Q(0)
        for label in labels:
            branch = clone(reader)
            i = branch.designate(label)
            if boundary:
                assert i == label
            total += trace(branch, threshold, done | {i}, returning, pivot_rank)
        return total/len(labels)

    result = Q(0)
    for s, cap, side in ((a, ca, 1), (b, cb, -1)):
        probability = r*(n-s)/cap
        mass = Q(0)
        ranks = range(a) if boundary else [None]
        for threshold, weight in thresholds(s, n-s, cap, prices):
            mass += weight
            for rank in ranks:
                reader = Reader(n, s, side, tails, read)
                cost = trace(reader, threshold, set(), False, rank)
                result += probability*weight*cost/len(ranks)
        assert mass == 1
    if allow_return:
        assert result <= (1+r)*opt
    return result/opt


def boundary_case():
    rows = [(1, 1, 1)]*6 + [(1, 0, -1)] + [(-1, 0, -2)]*15
    args = (1, 1, 1), rows, 7, [0, 1, 100]
    actual = expected(*args, boundary=True)
    shortcut = expected(*args, boundary=True, allow_return=False)
    assert actual == Q(123169, 101380) < Q(45, 37)
    assert shortcut == Q(493243, 405520) > Q(45, 37)
    print('7 of 22 with return', actual, 'without return', shortcut, 'target', Q(45, 37))


def controls():
    # Include the balanced two-row boundary, unequal sides, and all
    # rank choices for both passes of the return rule.
    records = [(1, 1, 1), (-1, -1, -1), (-1, 0, -2), (1, 0, -1)]
    count = 0
    for n in (2, 3, 4):
        for rows in product(records, repeat=n):
            for a in range(1, n//2+1):
                expected((1, 1, 1), rows, a, [0, 1, 100])
                count += 1
    print(count, 'small panels and cuts with exact threshold and rank probabilities')
    rng = Random(437)
    for j in range(48):
        rows = [(rng.choice((-1, 1)), *(rng.randrange(-2, 3) for _ in range(3)))
                for _ in range(5)]
        prices = [0, *sorted(rng.choices(range(6), k=2)), 5]
        expected((1, 2, 0, 1), rows, 1+j % 2, prices)
    print('48 more five-row panels with three purchases per row')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    boundary_case()
    controls()
