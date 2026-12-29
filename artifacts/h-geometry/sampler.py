"""Exact pilot replay. The sparse plan relies on a shifted row order.

Run python3 -B artifacts/h-geometry/sampler.py from the repository root.
Neither finite plan implements a general extractor. Only read() probes the
input during selection. The independent checks have full fixture access.
"""

from fractions import Fraction
from random import Random

from blocks import dot, factor, select, walsh


def weights(i, width, sparse, denominator):
    # Uniform plan has total width. Sparse plan has total denominator, with 5 eta
    # on the first column and 1 - 5 eta on the physical residue.
    if not sparse:
        return [(j, 1) for j in range(width)]
    j = i % width
    return [(0, 5), (j, denominator - 5)] if j else [(0, denominator)]


def recover(t, read, sparse):
    denominator = 2048 * t.bit_length()  # reciprocal of eta
    anchor = [read(i, 0) for i in range(t*t)]
    trace = []

    def visit(rows):
        k, remainder = divmod(len(rows), t)
        assert not remainder and k
        if k == 1:
            return [rows[0]]
        start, width = 0, 1
        while width < t and width*k < 8*t:
            width *= 2
        while width > 1:
            mass = [0] * width
            for i in rows:
                for j, w in weights(i, width, sparse, denominator):
                    mass[j] += w * anchor[i] * read(i, start+j)
            # Both halves have the same scale.
            half = width // 2
            right = sum(map(abs, mass[half:])) < sum(map(abs, mass[:half]))
            trace.append((rows, start, mass, right))
            if right:
                start += half
            width = half
        children = [[], []]
        for i in rows:
            children[anchor[i] * read(i, start) > 0].append(i)
        return visit(children[0]) + visit(children[1])

    return visit(list(range(t*t))), trace


def audit(t, types, q, sparse, trace):
    eta = Fraction(1, 2048 * t.bit_length())
    probes = t*t  # normalization
    for rows, start, mass, right in trace:
        width = len(mass)
        unit = eta if sparse else Fraction(1, width)
        labels = {types[i] for i in rows}
        k = len(labels)
        assert len(rows) == k*t
        for y in labels:
            total = [0] * width
            for i in rows:
                if types[i] == y:
                    for j, w in weights(i, width, sparse, eta.denominator):
                        total[j] += w
                        probes += 1
            assert sum(total) == t * unit.denominator
            tv = sum(abs(x*unit/t - Fraction(1, width)) for x in total) / 2
            assert tv <= 5*eta
        bias = [Fraction(sum(q[y][0]*q[y][start+j] for y in labels), k)
                for j in range(width)]
        error = sum(abs(x*unit/len(rows) - b/width) for x, b in zip(mass, bias))
        assert error <= 10*eta
        keep = bias[width//2:] if right else bias[:width//2]
        assert 2*sum(map(abs, keep)) <= sum(map(abs, bias)) + width*10*eta
        if width == 2:
            assert abs(keep[0]) <= Fraction(3, 4)
            probes += len(rows)  # split
    return probes


def replay(t, sparse):
    rng = Random(20261228+t)
    p = [factor(t, rng, t == 16) for _ in range(t)]
    q = [factor(t, rng, t == 16) for _ in range(t)]
    # In the shifted order each type occurs once per physical residue mod t.
    order = [((a+b) % t, b) for a in range(t) for b in range(t)]
    if not sparse:
        rng.shuffle(order)
    types = [y for y, _ in order]
    table = [[p[y][a][b]*q[b][y][v] for b in range(t) for v in range(t)]
             for y, a in order]
    probes = []

    def read(i, j):
        probes.append((i, j))
        return table[i][j]

    reps, trace = recover(t, read, sparse)
    setup, distinct = len(probes), len(set(probes))
    mask = select(reps, read)
    assert sorted(types[i] for i in reps) == list(range(t))
    assert setup == audit(t, types, q[0], sparse, trace)
    assert len(probes) == setup + t*t
    assert all(abs(dot(row, mask)) == t for row in table)
    if sparse:
        assert distinct < t**3
    print("t", t, "shifted sparse" if sparse else "shuffled full",
          "setup", setup, "distinct", distinct, "one mask total", len(probes))


def unshifted():
    # If the hidden type is i mod 4, all rows of type 0 sample only column 0.
    denominator = 2048 * (4).bit_length()
    assert all(weights(i, 4, True, denominator) == [(0, denominator)]
               for i in range(0, 16, 4))
    tv = 1 - Fraction(1, 4)
    assert tv > Fraction(5, denominator)
    print("unshifted sparse type 0 TV", tv)


def one_shot():
    # Walsh types 0 and 2 agree on column 1. Omit it on every row,
    # distributing its mass equally over all other columns. Aggregate
    # identical copies symbolically. Minimize absolute mass, ties to the left.
    t = 1 << 15
    eta = Fraction(1, 2048 * t.bit_length())
    tv = (Fraction(1, t) + (t-1)*(Fraction(1, t-1) - Fraction(1, t))) / 2
    assert tv == eta
    bias = [(walsh(0, j) + walsh(2, j)) // 2 for j in range(t)]
    mass = [0 if j == 1 else b for j, b in enumerate(bias)]  # units 1/(t-1)
    j = min(range(t), key=lambda j: abs(mass[j]))
    assert j == 1 and bias[j] == 1 and bias[2] == 0
    print("one-shot TV", tv, "chosen", j, "true bias", bias[j])


if __name__ == "__main__":
    for t in (4, 16):
        for sparse in (False, True):
            replay(t, sparse)
    unshifted()
    one_shot()
