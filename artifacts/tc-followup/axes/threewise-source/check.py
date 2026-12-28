"""Exact supplied spaces, independent lists and a three-wise collision."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'dependence'))
from check import identity, mat, mul, points, rank


n, s, a, b = 5, 10, F(1, 2), F(1, 128)
edges = list(combinations(range(1, n+1), 2))
u, v, j, h, t = [edges.index(edge) for edge in [(1, 2), (1, 3), (2, 3), (2, 4), (4, 5)]]
inc = mat(n, s, lambda i, z: int(i+1 == edges[z][0])-int(i+1 == edges[z][1]))
d = [F(i+2) for i in range(s)]
d[j], d[h] = 1-b, 1-3*b
c = [a/q for q in d]
target = mat(s, 2*s, lambda i, z: a if i == z else c[i] if z == i+s else F(0))
target += [[b*q for q in row]+[F(0)]*s for row in inc]


def unit(i, w=1, size=s):
    return [F(w)*int(z == i) for z in range(size)]


def source(cycle):
    assert mul(inc, [[x] for x in cycle]) == [[0]]*n
    normal = cycle+[-x*y for x, y in zip(cycle, d)]
    # Delete the first column, then reconstruct it from the hyperplane equation.
    rows = [[-normal[i+1]/normal[0]]+row for i, row in enumerate(identity(2*s-1, 2*s-1))]
    columns = [row[1:] for row in target]
    assert mul(columns, rows) == target
    assert (rank(columns), rank(rows)) == (14, 19)
    return rows


def witnesses(rows, shifts):
    inputs = [[x+y for x, y in zip(unit(i, b), row)]+row for i, row in enumerate(shifts)]
    assert all(shifts[i][i] in (0, -1) for i in range(s))
    assert all(x in (-1, 0, 1) for row in shifts for x in row)
    assert rank(rows+inputs) == 19
    return inputs


def blocks(slots, rows, width):
    # Take the outer products as the list, then recover bounded factors afresh.
    xs, ys = [], []
    total = mat(s+n, 2*s, lambda i, z: F(0))
    active = mat(s+n, 2*s, lambda i, z: 0)
    for x, y in slots:
        q = [[xx*yy for yy in y] for xx in x]
        assert rank(q) == 1 and all(sum(col) == 0 for col in zip(*q[s:]))
        _, p, r = max((abs(w), i, z) for i, row in enumerate(q) for z, w in enumerate(row))
        xx, yy = [row[r] for row in q], [F(w)/q[p][r] for w in q[p]]
        assert max(map(abs, xx+yy)) == 1
        assert q == [[l*w for w in yy] for l in xx]
        xs.append(xx)
        ys.append(yy)
        for i, row in enumerate(q):
            for z, value in enumerate(row):
                total[i][z] += value
                if value not in (-1, 0, 1):
                    w = target[i][z]
                    assert w and value in (w, w-(1 if w > 0 else -1))
                    active[i][z] += 1
    assert total == target and rank(xs) == 14 and rank(ys+rows) == rank(rows)
    assert active == [[int(x != 0) for x in row] for row in target]
    assert len(slots)+rank(rows)-rank(ys) == width
    assert mul(list(zip(*xs)), ys) == target
    return sum(map(sum, active))


def success():
    cycle = [x-y+z for x, y, z in zip(unit(u), unit(v), unit(j))]
    rows = source(cycle)
    shifts = [unit(j, -w) for w in cycle]
    private = witnesses(rows, shifts)
    assert mul(inc, shifts) == [[0]*s]*n
    slots = []
    for i in range(s):
        edge = [row[i] for row in inc]
        if i == j:
            slots.append((unit(i, c[i])+[-w for w in edge], unit(i, 1-b)+unit(i)))
        else:
            slots.append((unit(i)+[0]*n, target[i]))
            slots.append(([0]*s+edge, private[i]))
    assert blocks(slots, rows, 19) == blocks(slots, identity(20, 20), 20) == 40
    print('success, ranks 14 and 19, 19 blocks, 40 fractional entries, prices', *points(target, s))
    return rows, slots


def failure():
    cycle = [2*x+y+z-l-w for x, y, z, l, w in
             zip(unit(u), unit(j), unit(h), unit(v), unit(edges.index((1, 4))))]
    rows = source(cycle)
    shifts = [unit(j, -x) if abs(x) <= 1 else [q-w for q, w in zip(unit(j), unit(h))]
              for x in cycle]
    witnesses(rows, shifts)
    digits = list(product((-1, 0, 1), repeat=2))
    assert all(q.denominator == 1 for i, q in enumerate(d) if i not in (j, h))
    assert cycle[j] == cycle[h] == 1
    # The other terms of the row-space equation are integers.
    def allowed(value):
        return [(q, w) for q, w in digits if (b*value-d[j]*q-d[h]*w) % 1 == 0]
    assert allowed(0) == [(0, 0)]
    assert all(allowed(x) == [(row[j], row[h])] for x, row in zip(cycle, shifts))
    forced = [[allowed(x)[0][1]] for x in cycle]
    assert forced == [[-q] for q in unit(u)]
    residual = [int(row[0]) for row in mul(inc, forced)]
    assert residual == [-1, 1, 0, 0, 0]
    print('failure, ranks 14 and 19, 10 local witnesses, forced column 24', residual)


def collision(rows, slots):
    assert edges[-1] == (4, 5)
    edge = [row[t] for row in inc]
    copy = (unit(t)+[0]*n, [0]*s+unit(t, c[t]))
    repeated = (unit(t, a)+[b*x for x in edge], unit(t, a)+[0]*s)
    altered = slots[:-2]+[copy, repeated, repeated]
    xs, ys = map(list, zip(*altered))
    assert mul(list(zip(*xs)), ys) == target and rank(xs) == 14
    assert rank(ys) == rank(ys+rows) == 19
    # Two fair private letters, then the three weight pairs sharing them.
    means = [a, a, a, a, b, b, b, b]
    law = {}
    independent_excess = F(0)
    for bits in product((0, 1), repeat=8):
        mass = independent = F(1, 4)
        for i in (2, 4, 6):
            p = means[i]
            base = (p if bits[i] else 1-p)*(p if bits[i+1] else 1-p)
            odd = (sum(bits[:2])+sum(bits[i:i+2])) % 2
            conditional = base+(1 if odd else -1)*p*p
            assert conditional >= 0
            mass *= conditional
            independent *= base
        law[bits] = mass
        hits = [bits[0]*bits[i]+bits[1]*bits[i+1] for i in (2, 4, 6)]
        assert not mass or max(hits) <= 1
        independent_excess += independent*sum(q*q-q for q in hits)
    assert sum(law.values()) == 1 and independent_excess == F(1, 8)+b*b
    tests = 0
    for triple in combinations(range(8), 3):
        for word in product((0, 1), repeat=3):
            expected = F(1)
            for i, bit in zip(triple, word):
                expected *= means[i] if bit else 1-means[i]
            assert expected == sum(p for bits, p in law.items() if tuple(bits[i] for i in triple) == word)
            tests += 1
    fixed = (unit(t, a)+[b*x for x in edge], unit(t)+[0]*s)
    assert blocks(slots[:-2]+[copy, fixed], rows, 19) == 40
    print('width 20 collision, triple atoms', tests, 'independent excess before repair', independent_excess)


if __name__ == '__main__':
    assert __debug__ and len(set(c)) == s and 0 < min(c) <= max(c) < 1
    assert points(target, s) == (s*a*(1-a)+2*s*b*(1-b), sum(x*(1-x) for x in c))
    good_rows, good_slots = success()
    failure()
    collision(good_rows, good_slots)
