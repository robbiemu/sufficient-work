"""Check each label from every closed prefix on two five-row panels."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "exact-set-random"))
from check import Reader


query = (1, 2, 1, 1)
transfers = [(1, -1, -2, -1), (-1, 0, 0, -2), (-1, 1, 2, -2),
             (1, -2, 2, -1), (-1, 1, -1, 0)]
contacts = [(1, 0, 0, 0), (-1, 0, 0, 0), (1, 0, 0, 0),
            (-1, -2, -1, -1), (1, 2, 1, 1)]
ids = range(5)
last = len(query) - 1


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


tails = [dot(query[h+1:], query[h+1:]) for h in range(last+1)]


def audit(rows, side, size):
    def score(i, row):
        a = side * dot(row, query)
        return F(a*abs(a), dot(row, row)), 0, -side*i

    def interval(i, h):
        # Actual vector, two long tails, and the finite stationary point.
        x = rows[i][:h+1]
        a = dot(x, query)
        cs = (-128, 128, F(dot(x, x), a) if a else 0)
        values = [score(i, rows[i])]
        values.extend(score(i, x + tuple(c*y for y in query[h+1:])) for c in cs)
        lo, hi = min(values), max(values)
        if h == last:
            return lo, hi, lo, hi
        # Only the exact interval uses the two limits at infinity.
        return lo, hi, min(lo, (-tails[h], 1, -side*i)), max(hi, (tails[h], -1, -side*i))

    order = sorted(ids, key=lambda i: score(i, rows[i]), reverse=True)
    winners, losers = set(order[:size]), set(order[size:])
    ends = [[interval(i, h) for h in range(last+1)] for i in ids]
    front, sufficient = {}, []
    for d in product(range(last+1), repeat=len(ids)):
        low, high, lower, upper = zip(*(ends[i][d[i]] for i in ids))
        finite = min(low[i] for i in winners) > max(high[i] for i in losers)
        assert finite == (min(lower[i] for i in winners) > max(upper[i] for i in losers))
        if finite:
            sufficient.append(d)
        a = set(sorted(ids, key=upper.__getitem__, reverse=True)[:size])
        b = set(sorted(ids, key=lower.__getitem__, reverse=True)[size:])
        front[d] = a, a & b
    need = tuple(map(min, zip(*sufficient)))
    for d in front:
        enough = all(d[i] >= need[i] for i in ids)
        full = {i for i in ids if d[i] == last}
        assert (d in sufficient) == (enough and (winners <= full or losers <= full))

    def sweep(start):
        # Full-information reference. Close in reverse ID order to test confluence.
        a, _ = front[start]
        labels = {i: i for i in a}
        d = list(start)
        while todo := [i for i in a if d[i] < last]:
            i = min(todo, key=lambda i: ends[i][d[i]][2])
            d[i] += 1
            while forced := front[tuple(d)][1]:
                d[max(forced)] += 1
            new, _ = front[tuple(d)]
            lost = sorted(labels.pop(i) for i in a - new)
            labels.update(zip(sorted(new - a), lost, strict=True))
            a = new
        assert set(labels) == winners
        return {label: i for i, label in labels.items()}

    def probe(start, label, target):
        depths = [-1]*len(ids)
        running = False

        def read(i, h):
            assert h == depths[i]+1 <= last
            if running:
                a, forced = front[tuple(depths)]
                assert i in (forced or a)
                if forced or i != target:
                    assert h <= need[i]
            depths[i] = h
            x = rows[i][:h+1]
            return dot(x, query), dot(x, x)

        reader = Reader(len(ids), size, side, tails, read)
        for i in ids:
            while depths[i] < start[i]:
                reader.buy(i)
        assert tuple(depths) == start
        running = True
        assert reader.designate(label) == target
        assert depths == reader.depth and depths[target] == last
        assert not front[tuple(depths)][1]
        if start[label] == last:
            assert target == label
        if rows is transfers and side == 1 and size == 3 and not any(start):
            print("label", label, "designates", target, "at", depths)

    starts = 0
    for d, (a, forced) in front.items():
        if forced:
            continue
        starts += 1
        targets = sweep(d)
        assert set(targets) == a
        for label in sorted(a):
            probe(d, label, targets[label])
    return len(front), starts, starts*size


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    counts = [audit(*args) for args in product((transfers, contacts), (1, -1), range(1, 5))]
    profiles, starts, labels = map(sum, zip(*counts))
    print(profiles, "oriented depth profiles,", starts, "closed starts,", labels, "label choices")
