"""Exact square-block replay. Only calls to read() count as selector probes."""

from itertools import combinations
from random import Random


def recover(t, pilot, read):
    """Public pilot block with hidden signed, permuted Walsh factor."""
    d = t*t
    base = pilot*t
    anchor = [read(p, base) for p in range(d)]
    strip = [read(0, base+v) for v in range(t)]
    columns = [0]*t
    rows = [0]*d
    for bit in range(t.bit_length()-1):
        # Choose a column colliding with the anchor on all previous rows.
        if 0 not in columns[1:]:
            raise ValueError("no anchor collision", bit)
        v = columns.index(0, 1)
        diff = [read(p, base+v)*anchor[p]*strip[v]*strip[0] for p in range(d)]
        p = diff.index(-1)
        # The chosen columns already form a basis: the new column difference
        # vanishes on earlier row differences and pairs to one with this one.
        for r, x in enumerate(diff):
            if x < 0:
                rows[r] |= 1 << bit
        for j in range(t):
            if read(p, base+j)*anchor[p]*strip[j]*strip[0] < 0:
                columns[j] |= 1 << bit
    assert sorted(columns) == list(range(t))
    return rows


def select(reps, read):
    """reps[b] is the physical representative assigned to public block b."""
    t = len(reps)
    return [read(p, b*t+v) for b, p in enumerate(reps) for v in range(t)]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def walsh(i, j):
    return (-1)**((i & j).bit_count() % 2)


def switched(i, j):
    return walsh(i, j)*(-1 if i < 4 and j % 4 == 0 else 1)


def factor(t, rng, switch):
    # At 16, switching a closed quadruple gives a non-Walsh factor.
    perm = lambda: rng.sample(range(t), t)
    cols = perm()
    signs = [rng.choice((-1, 1)) for _ in cols]
    entry = switched if switch else walsh
    table = []
    for i in perm():
        s = rng.choice((-1, 1))
        table.append([s*x*entry(i, j) for j, x in zip(cols, signs)])
    assert all(dot(x, y) == 0 for x, y in combinations(table, 2))
    if switch:
        # In every signed, permuted Walsh table any triple product is ± a row.
        lines = {tuple(s*x for x in row) for s in (-1, 1) for row in table}
        assert any(tuple(a*b*c for a, b, c in zip(*triple)) not in lines
                   for triple in combinations(table, 3))
    return table


def replay(t, pilot):
    d = t*t
    rng = Random(20261228+t)
    P = [factor(t, rng, t == 16) for _ in range(t)]
    Q = [factor(t, rng, t == 16 and b != pilot) for b in range(t)]
    order = rng.sample(range(d), d)
    table = [[P[y][a][b]*Q[b][y][v] for b in range(t) for v in range(t)]
             for y, a in (divmod(p, t) for p in order)]
    assert all(dot(x, y) == 0 for x, y in combinations(table, 2))
    probes = 0

    def read(p, j):
        nonlocal probes
        probes += 1
        return table[p][j]

    physical_types = [p//t for p in order]
    if pilot is None:
        reps = [order.index(t*y) for y in range(t)]
    else:
        labels = recover(t, pilot, read)
        assert probes == t.bit_length()*(d+t)
        assert len(set(zip(labels, physical_types))) == t
        reps = [-1]*t
        for p, y in enumerate(labels):
            reps[y] = p
        assert -1 not in reps
    setup = probes
    rng.shuffle(reps)
    masks = []
    for shift in range(t):
        masks.append(select(reps[shift:] + reps[:shift], read))
        assert probes == setup + (shift+1)*d

    # Exhaustive validation uses the table directly, outside selection.
    assert all(dot(x, y) == 0 for x, y in combinations(masks, 2))
    assert all(abs(dot(row, mask)) == t for row in table for mask in masks)
    signs = [rng.choice((-1, 1)) for _ in range(d)]
    shared = [s*x for s, x in zip(signs, masks[0])]
    for beta in [[0]*t, [1]+[0]*(t-1), [b-3 for b in range(t)]]:
        x = [s*beta[j//t] for j, s in enumerate(signs)]
        masked = [a*b for a, b in zip(shared, x)]
        assert max(abs(dot(row, masked)) for row in table) == t*max(map(abs, beta))
    print("t", t, "pilot", pilot, "setup", setup, "one mask total", setup+d,
          "all masks total", probes)


def malformed():
    # Standard order-four product, physical representatives (0, 2).
    for cols, reps, peak in [([0, 1, 2, 3], [0, 2], 2),
                             ([3, 1, 2, 0], [0, 2], 4),
                             ([0, 1, 2, 3], [0, 1], 4)]:
        table = [[walsh(p % 2, j//2)*walsh(p//2, j % 2) for j in cols]
                 for p in range(4)]
        mask = select(reps, lambda p, j: table[p][j])
        assert max(abs(dot(row, mask)) for row in table) == peak
    print("order 4 peaks: correct 2, wrong blocks 4, repeated type 4")


def stalled():
    # Outside the Walsh pilot promise. The first three pivots give the
    # identity on their own columns, but leave the anchor in a singleton.
    rows, cols = [0, 4, 8, 12], [0, 9, 5, 13]
    rows += [i for i in range(16) if i not in rows]
    cols += [j for j in range(16) if j not in cols]
    q = [[switched(i, j) for j in cols] for i in rows]
    assert all(dot(x, y) == 0 for x, y in combinations(q, 2))
    labels = [sum(1 << (i-1) for i in (1, 2, 3)
                  if q[i][j]*q[i][0] != q[0][j]*q[0][0]) for j in range(16)]
    assert labels[:4] == [0, 1, 2, 4] and labels.count(0) == 1
    assert labels.count(1) == 3  # Even one more binary test cannot separate these.
    try:
        recover(16, 0, lambda p, j: q[p//16][j])
    except ValueError as error:
        assert error.args == ("no anchor collision", 3)
    else:
        raise AssertionError("unexpected fourth pivot")
    print("switched pilot: no anchor collision after 3 pivots")


if __name__ == "__main__":
    replay(16, None)
    for t in (1, 2, 4, 8, 16):
        replay(t, t//2)
    malformed()
    stalled()
