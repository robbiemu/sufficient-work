"""Exact checks of the label procedure, switch and two tight inputs."""

import sys
from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path
from random import Random

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'exact-set'))
from scan import exact, high, reverse


class Reader:
    """Only read(i, h) for the next prefix has access to the underlying row."""

    def __init__(self, n, size, side, tails, read):
        self.ids = tuple(range(n))
        self.s = size
        self.t = n - size
        self.side = side
        self.tails = tails
        self.last = len(tails) - 1
        self.read = read
        self.paid = [[] for _ in self.ids]
        self.depth = [-1] * n
        self.changes = 0
        for i in self.ids:
            self.buy(i)
        self.close(self.depth)

    def buy(self, i):
        h = self.depth[i] + 1
        dot, norm = self.read(i, h)
        if h == self.last:
            lo = up = exact(dot, norm, i, self.side)
        else:
            up = high(dot, norm, self.tails[h], i, self.side)
            lo = reverse(high(dot, norm, self.tails[h], i, -self.side))
        self.paid[i].append((lo, up))
        self.depth[i] = h

    def sets(self, depths):
        low = sorted(self.ids, key=lambda i: self.paid[i][depths[i]][0])
        top = sorted(self.ids, key=lambda i: self.paid[i][depths[i]][1])
        return set(top[self.t:]), set(low[:self.t])

    def close(self, depths):
        while True:
            a, b = self.sets(depths)
            if not a & b:
                return a
            i = min(a & b)
            if depths is self.depth:
                self.buy(i)
            else:
                assert depths[i] < self.depth[i]
                depths[i] += 1

    def designate(self, label):
        ref = self.depth[:]
        a, _ = self.sets(ref)
        labels = {i: i for i in a}
        while True:
            possible = [i for i in a if ref[i] < self.last]
            if possible:
                d = min(possible, key=lambda i: self.paid[i][ref[i]][0])
                if ref[d] < self.depth[d]:
                    ref[d] += 1
                    new = self.close(ref)
                    lost = sorted(labels.pop(i) for i in a - new)
                    labels.update(zip(sorted(new - a), lost, strict=True))
                    self.changes += len(lost)
                    a = new
                    continue
            assert a == self.sets(self.depth)[0]
            i, = [i for i in a if labels[i] == label]
            if self.depth[i] == self.last:
                return i
            self.buy(i)
            self.close(self.depth)

    def bound(self, prices):
        a, _ = self.sets(self.depth)
        upper = min(self.paid[i][-1][1] for i in a)
        return savings(self.tails, prices, self.t, upper)

    def finish_other(self):
        while True:
            _, b = self.sets(self.depth)
            todo = [i for i in b if self.depth[i] < self.last]
            if not todo:
                return set(self.ids) - b
            self.buy(min(todo))


def savings(tails, prices, t, key):
    # First fields are signed squares. The last depth is the fallback.
    h = next((h for h, v in enumerate(tails[:-1]) if v <= key[0]),
             len(tails) - 1)
    return t * (prices[-1] - prices[h])


def inputs(query, rows):
    tails = [sum(x*x for x in query[h+1:]) for h in range(len(query))]

    def read(i, h):
        row = rows[i][:h+1]
        return sum(a*b for a, b in zip(row, query)), sum(x*x for x in row)
    return tails, read


def oracle(n, s, side, tails, read):
    """Separate full-data calculation of the mandatory lengths."""
    last = len(tails) - 1
    scores = [exact(*read(i, last), i, side) for i in range(n)]
    order = sorted(range(n), key=scores.__getitem__, reverse=True)
    winners, losers = set(order[:s]), set(order[s:])
    pivot = order[s-1]
    w, o = scores[pivot], scores[order[s]]
    needed = [last] * n
    for i in range(n):
        for h in range(last):
            dot, norm = read(i, h)
            if i in winners:
                ok = reverse(high(dot, norm, tails[h], i, -side)) > o
            else:
                ok = high(dot, norm, tails[h], i, side) < w
            if ok:
                needed[i] = h
                break
    return winners, losers, pivot, w, needed


def small(query, rows, s, side, prices):
    n = len(rows)
    tails, read = inputs(query, rows)
    winners, losers, pivot, w, need = oracle(n, s, side, tails, read)
    price = prices[-1]
    x = sum(price - prices[need[i]] for i in winners)
    y = sum(price - prices[need[i]] for i in losers)
    z = savings(tails, prices, n-s, w)
    assert y <= z and max(0, x-y) <= max(0, s*price-z)
    orders = set()
    replacements = 0
    for choices in product(*(range(s-j) for j in range(s))):
        reader = Reader(n, s, side, tails, read)
        order = []
        previous = reader.bound(prices)
        assert all(h <= k for h, k in zip(reader.depth, need))
        for pos in choices:
            a, _ = reader.sets(reader.depth)
            label = sorted(a - set(order))[pos]
            winner = reader.designate(label)
            assert winner in winners and winner not in order
            order.append(winner)
            assert all(h <= need[i] or i in order
                       for i, h in enumerate(reader.depth))
            bound = reader.bound(prices)
            assert previous >= bound >= z
            if pivot in order:
                assert bound == z
            previous = bound
        orders.add(tuple(order))
        replacements += reader.changes
        assert all(reader.depth[i] == need[i] for i in losers)
        assert sum(prices[h] for h in reader.depth) == n*price-y
    assert len(orders) == factorial(s)
    return len(orders), replacements


def controls():
    query = (1, 2, 1)
    records = [(1, -2, -1), (-1, 2, 1), (-1, -1, 0), (1, 1, 0),
               (1, 0, -1), (-1, 0, 1)]
    example = small(query, records[:2], 1, 1, [0, 1, 2])
    assert example == (1, 1)
    orders = changes = panels = 0
    for rows in product(records, repeat=4):
        for side in (-1, 1):
            size = 2
            r, c = small(query, rows, size, side, [0, 1, 2])
            orders += r
            changes += c
            panels += 1
    print(panels, 'two-block oriented panels,', orders, 'orders,',
          changes, 'reference label transfers')
    rng = Random(171209)
    orders = changes = 0
    for trial in range(256):
        n = 5
        query = (1, rng.randrange(-2, 3), rng.randrange(-2, 3), 1)
        rows = [(rng.choice((-1, 1)), *(rng.randrange(-3, 4) for _ in range(3)))
                for _ in range(n)]
        prices = ([0, 0, 1, 3], [0, 1, 3, 3], [0, 2, 2, 3])[trial % 3]
        r, c = small(query, rows, 1 + trial % 4, rng.choice((-1, 1)), prices)
        orders += r
        changes += c
    print('256 three-block oriented panels with free blocks,', orders,
          'orders,', changes, 'reference label transfers')


def switch_case(query, rows, size, side, prices, picks, threshold):
    tails, read = inputs(query, rows)
    n = len(rows)
    reader = Reader(n, size, side, tails, read)
    order = []
    switched = False
    for j in range(size+1):
        zbar = Q(reader.bound(prices), prices[-1])
        if zbar <= threshold and j <= size - zbar:
            answer = reader.finish_other()
            switched = True
            break
        if j == size:
            answer = set(order)
            break
        a, _ = reader.sets(reader.depth)
        label = sorted(a - set(order))[picks[j]]
        order.append(reader.designate(label))
    winners, losers, pivot, w, need = oracle(n, size, side, tails, read)
    assert answer == winners
    cost = sum(prices[h] for h in reader.depth)
    full = prices[-1]
    if switched:
        assert all(reader.depth[i] == reader.last for i in losers)
        assert all(reader.depth[i] == need[i] for i in winners - set(order))
    else:
        assert all(reader.depth[i] == need[i] for i in losers)
    return Q(cost, full)


def big():
    # With fixed labels in these examples only the defect's rank matters.
    query = (1, 0, 1)
    prices = [0, 1, 3]
    base = [(1, 0, 1)]*16 + [(-1, 0, -1)]*48
    extra = Q(34, 209)
    p = Q(192, 209)

    def run(rows, side):
        s, threshold = (16, 6) if side == 1 else (48, 10)
        return switch_case(query, rows, s, side, prices, [0]*s, threshold)

    assert run(base, 1) == 16 and run(base, -1) == 48
    assert (p*16 + (1-p)*48)/16 == 1+extra
    upper = []
    for d in range(16):
        defect = base[:]
        defect[d] = (1, 0, -1)
        upper.append(run(defect, 1))
    assert upper == list(range(49, 65))
    assert run(defect, -1) == 48
    assert (p*sum(upper)/16 + (1-p)*48)/48 == 1+extra
    print('16 of 64 base and small-group defect both attain', 1+extra)
    rng = Random(4875)
    for k in range(10):
        rows = [(rng.choice((-1, 1)), rng.randrange(-5, 6), rng.randrange(-4, 5))
                for _ in range(64)]
        for s, side in ((16, 1), (48, -1)):
            thresholds = (Q(11, 2), Q(15, 2)) if side == 1 else (Q(6), Q(16))
            picks = [rng.randrange(s-j) for j in range(s)]
            switch_case((1, 2, 1), rows, s, side, prices, picks, thresholds[k % 2])
    print('20 additional 64-row paths checked against the full oracle')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    controls()
    big()
