"""Exact private-law replays and the all-angle mixed-sign certificate."""
from fractions import Fraction as F
from itertools import product
from math import floor
from mixed import certificate, gap_table, ordered_table


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def adjacent(x, y):
    return floor(x) <= y <= -floor(-x) and int(y) == y


def sign(x):
    return int(x > 0) - int(x < 0)


def turn(v):
    return -v[1], v[0]


def weights(a, b, mixed):
    # Both examples have angles in the canonical order.
    ca, sa = a
    cb, sb = b
    assert dot(a, a) == dot(b, b) == 1
    assert min(*a, *b) >= 0 and ca >= cb >= sa
    if mixed:
        z = (1-ca)*(4-3*cb-sa)/4
        counts = gap_table(1, sa, ca, sb, cb, 1-dot(a, b), z)
        b = turn(b)
    else:
        counts = ordered_table(1, sa, ca, sb, cb, ca*sb-sa*cb)
    labels = ((1, 0), (1, 1), (0, 1))
    states = {}
    for i, j in product(range(3), repeat=2):
        if counts[i][j]:
            states[labels[i], turn(labels[j]) if mixed else labels[j]] = counts[i][j]
    assert sum(states.values()) == 1 and min(states.values()) > 0
    for i, row in enumerate((a, b)):
        for j, target in enumerate(row):
            assert all(adjacent(target, w[i][j]) for w in states)
            assert sum(p*w[i][j] for w, p in states.items()) == target
    return (a, b), states


def solve(columns, rhs):
    """A small phase-I simplex for nonnegative equality systems, Bland pivots."""
    n, m = len(columns), len(rhs)
    table = []
    for i, y in enumerate(rhs):
        row = [F(col[i]) * (-1 if y < 0 else 1) for col in columns]
        table.append(row + [F(i == j) for j in range(m)] + [abs(F(y))])
    basis = list(range(n, n + m))
    while True:
        artificial = [row for j, row in zip(basis, table) if j >= n]
        enter = next((j for j in range(n + m)
                      if sum(row[j] for row in artificial) > (j >= n)), None)
        if enter is None:
            break
        index = min((row[-1]/row[enter], basis[i], i)
                    for i, row in enumerate(table) if row[enter] > 0)[2]
        basis[index] = enter
        pivot = table[index] = [x/table[index][enter] for x in table[index]]
        for i, row in enumerate(table):
            if i != index and row[enter]:
                table[i] = [u - row[enter]*v for u, v in zip(row, pivot)]
    x = [F(0)]*(m + n)
    for j, row in zip(basis, table):
        x[j] = row[-1]
    assert min(x) >= 0 and not any(x[n:])
    assert all(dot(row, x[:n]) == y for row, y in zip(zip(*columns), rhs, strict=True))
    return x[:n]


def private(centers, states, pair, gate):
    if not gate:
        assert pair == (0, 0)
        return [((w, pair, pair), p) for w, p in states.items()]
    pair = tuple(x/gate for x in pair)
    assert dot(pair, pair) == 1
    targets = tuple(dot(row, pair) for row in centers)
    labels, columns = [], []
    for w in states:
        for v in product(*(sorted({0, sign(x)}) for x in pair)):
            out = tuple(dot(row, v) for row in w)
            if all(adjacent(x, y) for x, y in zip(pair + targets, v + out)):
                columns.append(tuple(int(w == u) for u in states) + v + out)
                labels.append((w, v, out))
    law = solve(columns, tuple(states.values()) + pair + targets)
    active = [(label, p*gate) for label, p in zip(labels, law) if p]
    return active + [((w, (0, 0), (0, 0)), p*(1-gate)) for w, p in states.items()]


def given_sum(group, chosen):
    sums = [F(0)]
    for x in group:
        sums.append(sums[-1] + x)
    points = sorted({0, 1, *((-s) % 1 for s in sums)})
    cases = []
    for lo, hi in zip(points, points[1:]):
        rounded = [floor(s + lo) for s in sums]
        if rounded[-1] == chosen:
            cases.append((tuple(y-x for x, y in zip(rounded, rounded[1:])), F(hi-lo)))
    mass = sum(p for word, p in cases)
    assert mass
    return [(word, p/mass) for word, p in cases]


def example(mixed):
    centers, states = weights((F(12, 13), F(5, 13)), (F(4, 5), F(3, 5)), mixed)
    zero = (0,)*4
    masks = [tuple(F(x, 10) for x in row) for row in
             ((7, -1, 1, -7), (-1, -7, 7, 1), (5, -5, -5, 5))]
    high = [(0, 0) + x + zero for x in masks] + [(0, 0) + zero + x for x in masks]

    def hub(x, y, d):
        pair = F(x, d), F(y, d)
        return pair + sum(((dot(row, pair)/4,)*4 for row in centers), ())

    one = high + [hub(7, 0, 10), hub(0, 7, 10)]
    two = [high[0], hub(3, 4, 20), hub(5, -12, 52), hub(-5, 12, 52),
           hub(4, 3, 20), hub(-3, 4, 20)]
    assert all(dot(x, y) == int(i == j) for i, x in enumerate(high)
               for j, y in enumerate(high))
    for cols, count in ((one, 6), (two, 1)):
        assert all(not dot(x, y) for x in high for y in cols[count:])
        rest = cols[count:]
        if count == 6:
            a, b = rest
            assert max(dot(a, a), dot(b, b)) + abs(dot(a, b)) <= 1
        else:
            assert sum(dot(y, y) for y in rest) <= 1

    # Whatever two output rows are chosen, each must fire on more than half the draws.
    peaks = sorted(max(map(abs, row)) for row in zip(*one))
    assert peaks == [F(7, 10)]*10
    overlap = peaks[0]+peaks[1]-1
    assert overlap == F(2, 5) and F(1, 4) <= overlap

    # A private word stores the two hubs and the first three entries in each group.
    def decoded(w, v):
        left, right = v[2:5], v[5:8]
        return (v[:2] + left + (dot(w[0], v[:2])-sum(left),)
                + right + (dot(w[1], v[:2])-sum(right),))

    counts = 0

    def loss(cols, gate):
        nonlocal counts
        price = 0
        for target in cols:
            inputs = target[:5] + target[6:9]
            assert decoded(centers, inputs) == target
            total = [0]*18
            shared = dict.fromkeys(states, 0)
            rate = gate if any(target[:2]) else F(0)
            for (w, pair, (s, t)), q in private(centers, states, target[:2], rate):
                for (u, p), (v, r) in product(given_sum(target[2:6], s),
                                               given_sum(target[6:], t)):
                    counts += 1
                    mass = p*q*r
                    shared[w] += mass
                    word = pair + u[:-1] + v[:-1]
                    out = decoded(w, word)
                    assert out == pair + u + v
                    for j, (a, x) in enumerate(zip(inputs+target, word+out, strict=True)):
                        assert adjacent(a, x) and -1 <= x <= 1
                        total[j] += mass*x
                    price += mass*sum((a-x)**2 for a, x in zip(target, out))
            assert shared == states and tuple(total) == inputs + target
        assert price == sum(abs(a)-a*a for col in cols for a in col)
        return price

    d1, d2 = loss(one, F(7, 10)), loss(two, F(1, 4))
    (a, b), (c, d) = centers
    det = abs(a*d-b*c)
    assert det == F(63 if mixed else 16, 65)
    print("mixed" if mixed else "same", "states", len(states), "column atoms", counts,
          "bits", 2*8*(10+len(one)+len(two)), "losses", d1, d2, "overlap", overlap)


def large_group():
    # Each tuple gives the second weight row, group totals and mass in twentieths.
    atoms = [((0, -1), 2, -1, 1), ((1, 0), 1, -1, 6), ((0, -1), 1, -1, 6),
             ((1, 0), 1, 0, 4), ((0, -1), 1, 0, 3)]
    groups = [(F(21, 320),)*16, (F(-13, 320),)*16]
    target = sum(groups, ()) + (F(2, 5), F(17, 20))
    assert dot(target, target) < 1
    assert sum(n for w, x, y, n in atoms) == 20
    means = [0]*36
    count = 0
    for w, x, y, n in atoms:
        for (u, p), (v, q) in product(given_sum(groups[0], x), given_sum(groups[1], y)):
            out = u + v + (x+y, dot(w, (x, y)))
            assert all(adjacent(a, b) for a, b in zip(target, out, strict=True))
            for i, b in enumerate(out + w):
                means[i] += F(n, 20)*p*q*b
            count += 1
    assert tuple(means) == target + (F(1, 2), F(-1, 2))
    print("large group", "atoms", count, "squared length", dot(target, target),
          "group means", *map(sum, groups))


if __name__ == "__main__":
    certificate()
    example(False)
    example(True)
    large_group()
