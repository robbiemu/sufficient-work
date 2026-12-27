"""Exact recovery of the requested k largest rows with synchronized groups."""
from heapq import heapify, heappop, heappush


def _largest(k, complete, updates):
    """Emit from a full heap only when no unresolved group can beat its top."""
    winners = []
    while len(winners) < k:
        if complete and (not updates or complete[0][0] < updates[0][0]):
            winners.append(heappop(complete)[1])
        else:
            yield None
    yield sorted(winners)


def _neg(bound):
    return tuple(-x for x in bound)


def fixed(order, k, depth, width, first, read):
    n = len(order)
    if n % width or not 0 < k < n or not 0 <= first <= depth:
        raise ValueError('unsupported contract')
    groups = [order[i:i+width] for i in range(0, n, width)]
    levels = [first]*len(groups)
    complete, updates = [], []
    def offer(g):
        h = levels[g]
        if h == depth:
            for i in groups[g]:
                heappush(complete, (_neg(read(i, h)), i))
        else:
            heappush(updates, (_neg(max(read(i, h) for i in groups[g])), g))
    for g in range(len(groups)):
        offer(g)
    for winners in _largest(k, complete, updates):
        if winners is not None:
            return winners, levels
        _, g = heappop(updates)
        levels[g] += 1
        offer(g)


def regroup(n, k, depth, width, read):
    if n % width or not 0 < k < n:
        raise ValueError('unsupported contract')
    active = [ [(_neg(read(i, 0)), i) for i in range(n)] ] + [
        [] for _ in range(depth)]
    heapify(active[0])
    queue = [(active[0][0][0], 0)]
    counts = [0]*depth
    mixed = [0]*depth
    last = [None]*n
    for winners in _largest(k, active[-1], queue):
        if winners is not None:
            return winners, counts, mixed
        _, h = heappop(queue)
        assert len(active[h]) >= width
        rows = [heappop(active[h])[1] for _ in range(width)]
        counts[h] += 1
        mixed[h] += int(len({last[i] for i in rows}) > 1)
        for i in rows:
            heappush(active[h+1], (_neg(read(i, h+1)), i))
            last[i] = (h, counts[h])
        # Only current maximum keys matter for scheduling across depths.
        queue[:] = [(pool[0][0], j) for j, pool in enumerate(active[:-1]) if pool]
        heapify(queue)
