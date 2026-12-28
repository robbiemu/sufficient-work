"""Exact interval certificates for scalar coarse shifts. Run with Python 3.11."""
from fractions import Fraction as Q
from itertools import combinations
from random import Random


def intervals(costs, x, b, stochastic):
    """Each row of costs contains a pair for each available lift in order."""
    for state, row in enumerate(costs):
        if not stochastic:
            yield state, None, [i for i, (f, s) in enumerate(row) if f <= x and s <= b]
            continue
        events = {Q(0), Q(1)}
        for f, s in row:
            if f-x != s-b:
                t = Q(x-f, s-b-f+x)
                if 0 <= t <= 1:
                    events.add(t)
        grid = sorted(events)
        for t in grid+[(u+v)/2 for u, v in zip(grid, grid[1:])]:
            yield state, t, [i for i, (f, s) in enumerate(row) if (1-t)*(f-x)+t*(s-b) <= 0]


def stab(costs, x, b, stochastic):
    ranges = []
    for u, t, ids in intervals(costs, x, b, stochastic):
        if not ids:
            return None, [(u, t, None, None)]
        if ids != list(range(ids[0], ids[-1]+1)):
            raise ValueError("a required set has a hole")
        ranges.append((ids[-1], ids[0], u, t))
    witness, used = [], []
    for end, start, u, t in sorted(ranges):
        if not used or used[-1] < start:
            used.append(end)
            witness.append((u, t, start, end))
    assert all(any(a <= i <= z for i in used) for z, a, _, _ in ranges)
    assert all(i[3] < j[2] for i, j in zip(witness, witness[1:]))
    return tuple(used), witness


def rules(row, ids, b, stochastic):
    for i in ids:
        if row[i][1] <= b:
            yield Q(row[i][0]), i, i, Q(1)
    if stochastic:
        for i, j in combinations(ids, 2):
            f, s = row[i]
            g, t = row[j]
            if min(s, t) < b < max(s, t):
                p = Q(b-t, s-t)
                yield p*f+(1-p)*g, i, j, p


def solve(costs, b, capacity, stochastic):
    all_ids = range(len(costs[0]))
    assert capacity > 0 and costs and all(len(v) == len(all_ids) for v in costs)
    values = sorted({e[0] for r in costs for e in rules(r, all_ids, b, stochastic)})
    low, high = -1, len(values)
    lower = None
    while low+1 < high:
        mid = (low+high)//2
        ids, cert = stab(costs, values[mid], b, stochastic)
        if ids is None or len(ids) > capacity:
            low, lower = mid, (values[mid], cert)
        else:
            high = mid
    if high == len(values):
        # A price concentrating on task two suffices for infeasibility.
        ids, cert = stab(costs, max(f for r in costs for f, _ in r), b, False)
        assert ids is None or len(ids) > capacity
        return None, None, cert
    value = values[high]
    book, hits = stab(costs, value, b, stochastic)
    assert book is not None and len(book) <= capacity
    selected = [min(rules(row, book, b, stochastic)) for row in costs]
    assert max(e[0] for e in selected) == value
    for row, (f, i, j, p) in zip(costs, selected):
        assert i in book and j in book and 0 <= p <= 1
        assert p*row[i][0]+(1-p)*row[j][0] == f
        assert p*row[i][1]+(1-p)*row[j][1] <= b
    return value, (book, selected), lower


def enumerate_books(costs, b, size, stochastic):
    """Independent search, minimizing the worst of the one-state envelopes."""
    best = None
    for ids in combinations(range(len(costs[0])), size):
        worst = Q(0)
        for row in costs:
            permitted = [row[i][0] for i in ids if row[i][1] <= b]
            if not permitted:
                break
            if stochastic:
                for i in ids:
                    for j in ids:
                        f, s = row[i]
                        g, t = row[j]
                        if s < b < t:
                            permitted.append(Q(f*(t-b)+g*(b-s), t-s))
            worst = max(worst, min(permitted))
        else:
            best = worst if best is None else min(worst, best)
    return best


def test():
    example = [[((2*j-w)**2, (2*j-2*w)**2) for j in range(1, 5)] for w in (2, 4)]
    for m, ans in enumerate(((None, None), (16, 14), (16, 10), (16, 10)), 1):
        vals = tuple(solve(example, 2, m, random)[0] for random in (False, True))
        assert vals == ans
        print("B=2 M", m, "deterministic and randomized", *vals)
    hole = [[(4*(min(2*j, 2)-j)**2, 0) for j in range(3)]]
    try:
        stab(hole, 0, 0, False)
    except ValueError:
        print("post-clipped hole detected")
    else:
        raise AssertionError
    rng = Random(1103)
    cases = 0
    for i in range(118):
        q = 1+i % 7
        xs = sorted(rng.sample(range(-7, 10), q))
        rows = []
        for _ in range(1+i % 4):
            p, v, a, b, c, d = (rng.randint(-3,3) for _ in range(6))
            rows.append([((p+x*v)**2+c*c, (a+b*x)**2+d*d) for x in xs])
        if i % 10 == 0:
            rows.append([(4, 9)]*q)
        bound = Q(rng.randint(0, 80), 2)
        for size in range(1, q+1):
            for mixing in (False, True):
                ref = enumerate_books(rows, bound, size, mixing)
                sol = solve(rows, bound, size, mixing)
                assert ref == sol[0]
                cases += 1
    print("all-subset comparisons", cases)


if __name__ == "__main__":
    test()
