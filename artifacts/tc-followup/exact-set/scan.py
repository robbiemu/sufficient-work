"""Progressive exact top sets without a stored candidate record.

The reader receives only the query energy schedule and a callback for
successive prefixes. All Gram data share one integer unit.
"""
from fractions import Fraction
from heapq import heapify, heappop, heappush
from keys import key


def high(dot, norm2, tail, i, side):
    """Ordered upper bound on the signed square, with open-end and ID tags."""
    if (type(dot) is not int or type(norm2) is not int or norm2 <= 0
            or type(tail) is not int or tail <= 0):
        raise ValueError('proper prefix requires integral data and positive energies')
    a = side*dot
    return (Fraction(a*a, norm2) if a > 0 else 0) + tail, 0 if a > 0 else -1, -side*i


def exact(dot, norm2, i, side):
    return key(side*dot, norm2, i)[0], 0, -side*i


def reverse(bound):
    return tuple(-x for x in bound)


def front(n, k, energy, read, side=1):
    """side=+1 finds k winners, side=-1 finds n-k losers.

    read(i,h) returns the cumulative dot and norm at depth h, 0=head.
    Every non-final depth must leave positive query energy in the tail.
    """
    if (type(k) is not int or type(n) is not int or not 0 < k < n
            or type(side) is not int or side not in (-1, 1)):
        raise ValueError('bad selection')
    if (len(energy) < 2 or any(type(a) is not int or a < 0 for a in energy)
            or any(a > b for a, b in zip(energy, energy[1:]))
            or energy[-2] >= energy[-1]):
        raise ValueError('bad query energy or unsupported zero tail')
    q, layers = energy[-1], len(energy)-1
    goal = k if side == 1 else n-k
    depths = [-1]*n
    upper = [[] for _ in range(n)]
    lower = [[] for _ in range(n)]
    path = []

    def advance(i):
        h = depths[i] + 1
        a, d = read(i, h)
        if (type(a) is not int or type(d) is not int or d <= 0
                or a*a > d*energy[h]):
            raise ValueError('invalid prefix data')
        if h == layers:
            u = lo = exact(a, d, i, side)
        else:
            tail = q-energy[h]
            u = high(a, d, tail, i, side)
            lo = reverse(high(a, d, tail, i, -side))
        if h:
            if lo < lower[i][-1] or u > upper[i][-1]:
                raise ValueError('non-nested evidence')
            path.append(i)
        upper[i].append(u)
        lower[i].append(lo)
        depths[i] = h
        return reverse(u), i

    queue = [advance(i) for i in range(n)]
    heapify(queue)
    finished = []
    while len(finished) < goal:
        _, i = heappop(queue)
        if depths[i] == layers:
            finished.append(i)
        else:
            heappush(queue, advance(i))

    # The maximum competing key belongs to this bracket. Even if every
    # other unfinished row suddenly received its best possible reply,
    # the lower bound on the opposite policy would remain valid.
    other = {i for _, i in queue}
    least = max(lower[i][-1] for i in other)
    most = max(upper[i][-1] for i in other)
    def reverse_cost(level):
        return layers*len(other) + sum(
            next(h for h, x in enumerate(lower[i]) if x > level) for i in finished)
    lower_cost = reverse_cost(least)
    upper_cost = reverse_cost(most)
    return dict(winners=sorted(finished if side == 1 else other),
                path=path, depths=depths, opposite=(lower_cost, upper_cost),
                ordered=finished)
