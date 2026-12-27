"""One active chunk, or a stored bank of unfinished tapes."""
from heapq import heappush, heapreplace


def cutoff_stream(order, k, depth, read, chunk=1, screened=False):
    """Consume every candidate once, always respecting backward order."""
    if type(chunk) is not int or chunk < 1 or not 0 < k < len(order):
        raise ValueError('invalid sizes')
    winners = []
    costs = []
    comparisons = 0
    for start in range(0, len(order), chunk):
        group = order[start:start+chunk]
        boundary = winners[0][0] if len(winners) == k else None
        for i in group:
            for h in range(depth+1):
                u = read(i, h)
                if h == depth:
                    if len(winners) < k:
                        heappush(winners, (u, i))
                    elif u > winners[0][0]:
                        heapreplace(winners, (u, i))
                    break
                if boundary is not None:
                    comparisons += 1
                    if u < boundary:
                        break
            costs.append(h)
    # In the separately charged two-stage variant every head was read
    # once in advance and a second forward may be needed for survivors.
    return dict(ids=sorted(i for _, i in winners), visits=sum(costs),
                full=costs.count(depth), checks=comparisons,
                dense=sum(len(p)*max(p) for start in range(0, len(order), chunk)
                          for p in [costs[start:start+chunk]]),
                forwards=len(order) + (sum(z > 0 for z in costs) if screened else 0))


def waves(n, k, depth, read):
    """Pay one next step for every unfinished row in the current top k upper keys."""
    widths = []
    h = [0]*n
    upper = [read(i, 0) for i in range(n)]
    while True:
        winners = sorted(range(n), key=upper.__getitem__, reverse=True)[:k]
        updates = [i for i in winners if h[i] < depth]
        if not updates:
            return dict(ids=sorted(winners), visits=sum(h), full=h.count(depth),
                        rounds=len(widths), groups=sum(widths), peak=max(widths))
        widths.append(len({h[i] for i in updates}))
        for i in updates:
            h[i] += 1
            upper[i] = read(i, h[i])


def once(n, k, depth, read, first):
    """Screen all rows to one query-chosen depth, then complete by upper order."""
    if first == depth:
        rows = [read(i, depth) for i in range(n)]
        return dict(ids=sorted(sorted(range(n), key=rows.__getitem__, reverse=True)[:k]),
                    visits=n*depth, restart=n*depth, forwards=n, full=n, start=depth)
    keys = [read(i, first) for i in range(n)]
    winners = []
    paid = 0
    for i in sorted(range(n), key=keys.__getitem__, reverse=True):
        if len(winners) == k and keys[i] < winners[0][0]:
            break
        item = (read(i, depth), i)
        paid += 1
        if len(winners) < k:
            heappush(winners, item)
        elif item[0] > winners[0][0]:
            heapreplace(winners, item)
    return dict(ids=sorted(i for _, i in winners), visits=n*first+paid*(depth-first),
                restart=n*first+paid*depth, forwards=n+paid, full=paid, start=first)
