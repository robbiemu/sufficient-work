"""Boundary cases for recovering approximate classes and signing a grid."""

from collections import Counter
from itertools import combinations, product

from blocks import dot, select, walsh


def flipped(row, positions):
    return [-v if j in positions else v for j, v in enumerate(row)]


def distance(x, y):
    return sum(a != b for a, b in zip(x, y))


def ambiguous():
    # The same 64 physical pilot rows have two incompatible partitions at t=8e.
    q = [[walsh(i, j) * (1 if i < 4 else -1) for j in range(8)] for i in range(8)]
    columns = {0, 3}
    other = [flipped(row, columns) for row in q]
    assert all(dot(x, y) == 0 for table in (q, other) for x, y in combinations(table, 2))
    rows = []
    for i in range(4):
        rows.extend([flipped(q[i + (j//2)*4], {j}) for j in range(4)] * 4)

    def labels(table):
        out = []
        for row in rows:
            candidates = [j for j, basis in enumerate(table) if abs(dot(row, basis)) >= 6]
            assert len(candidates) == 1
            out.append(candidates[0])
        assert Counter(out) == {i: 8 for i in range(8)}
        return out

    left, right = labels(q), labels(other)
    assert left[:4] == [0, 0, 4, 4] and right[:4] == [0, 4, 0, 4]
    print("t=8, e=1, first four labels", left[:4], "or", right[:4])


def sharp():
    t = 16
    coords = list(product(range(t), repeat=2))
    table = []
    reps = []
    for y, a in coords:
        ideal = [walsh(a, b) * walsh(y, v) for b, v in coords]
        row = ideal.copy()
        for v, w, sign in ((1, 2, -1), (5, 6, 1)):
            row[t+v], row[2*t+w] = sign * row[2*t+w], sign * row[t+v]
        edits = [j//t for j in range(t*t) if row[j] != ideal[j]]
        assert sorted(edits) == [1, 2]
        table.append(row)
    assert all(dot(x, y) == 0 for x, y in combinations(table, 2))

    # For this small instance read the full pilot and group by distance up to sign.
    for p, row in enumerate(table):
        pilot = row[t:2*t]
        near = []
        for q in reps:
            dist = distance(pilot, table[q][t:2*t])
            if min(dist, t-dist) <= 2:
                near.append(q)
        if not near:
            reps.append(p)
            near = [p]
        assert near == [p//t*t]
    assert reps == list(range(0, t*t, t))
    s = select(reps, lambda p, j: table[p][j])
    peak = max(abs(dot(row, s)) for row in table)
    assert peak == dot(table[0], s) == t + 4*2
    print("t=16, pilot 1, classes", len(reps), "peak", peak)


def four_wise():
    # First eight greedy labels, restricted to their six active bits.
    labels = []
    for _ in range(8):
        forbidden = {0}
        for length in (1, 2, 3):
            for subset in combinations(labels, length):
                value = 0
                for a in subset:
                    value ^= a
                forbidden.add(value)
        labels.append(next(a for a in range(64) if a not in forbidden))
    assert labels == [1, 2, 4, 8, 15, 16, 32, 51]
    directions = [[walsh(x, j) for j in labels] for x in range(64)]
    minimum = 64
    for delta in product((-1, 0, 1), repeat=8):
        q = dot(delta, delta)
        if not q:
            continue
        squares = [dot(delta, s)**2 for s in directions]
        assert sum(squares) == 64*q
        assert sum(a*a for a in squares) == 64*(3*q*q-2*q)
        minimum = min(minimum, sum(2*a >= q for a in squares))
    assert minimum == 16
    print("four-wise projection, minimum count", minimum, "of", len(directions))


if __name__ == "__main__":
    ambiguous()
    sharp()
    four_wise()
