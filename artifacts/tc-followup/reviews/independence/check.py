"""Independent rational replay of the simplex endpoint and two boundary laws."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, floor, lcm


def rank(rows):
    basis = {}
    for row in rows:
        v = list(map(Q, row))
        for i in sorted(basis):
            if v[i]:
                v = [x - v[i]*z for x, z in zip(v, basis[i], strict=True)]
        pivot = next((i for i, x in enumerate(v) if x), None)
        if pivot is not None:
            basis[pivot] = [x / v[pivot] for x in v]
    return len(basis)


def multiply(x, y):
    assert len(x[0]) == len(y)
    rows = [[(k, a) for k, a in enumerate(row) if a] for row in x]
    return [[sum(a*v[k] for k, a in row) for v in zip(*y, strict=True)] for row in rows]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def instance(n, p, changed=False):
    edges = list(combinations(range(n), 2))
    s = len(edges)
    d = [[(i == u) - (i == v) for u, v in edges] for i in range(n)]
    c = [Q(j, 1 << s.bit_length()) for j in range(1, s+1)]
    if changed:
        c[7] = Q(64, 127)
    assert c == sorted(set(c)) and 0 < min(c) and max(c) < 1
    t = [[Q(z, 2) for z in row] + [v*z for v, z in zip(c, row)] for row in identity(s)]
    t += [[Q(z, 1 << p) for z in row] + [0]*s for row in d]
    assert rank(t) == s+n-1
    return d, c, t


def project(y, c):
    return [[row[j] - row[len(c)+j]/(2*v) for j, v in enumerate(c)] for row in y]


def shared(n, p):
    _, c, t = instance(n, p)
    s, m = len(c), len(t)
    # Omit the first vertex instead of the last. Compare every decoded entry
    # against directly thresholding the entire target with the same draw.
    keep = [i for i in range(m) if i != s]
    x = [[(i == j) - (i == s and j > s) for j in keep] for i in range(m)]
    y = [t[j] for j in keep]
    assert multiply(x, y) == t and rank(x) == rank(y) == m-1
    q = lcm(*(z.denominator for row in y for z in row))
    assert q == max(1 << p, 1 << s.bit_length())
    scaled = [[int(q*z) for z in row] for row in t]
    assert all(a == q*z for u, v in zip(scaled, t) for a, z in zip(u, v))
    costs = [0, 0]
    for h in range(1, q+1):
        w = [[(z >= h) - (z <= -h) for z in row] for row in scaled]
        assert multiply(x, [w[j] for j in keep]) == w
        for row, target in zip(w, scaled):
            for j, z in enumerate(row):
                costs[j//s] += (q*z - target[j])**2
    losses = [Q(cost, q**3) for cost in costs]
    b = Q(1, 1 << p)
    assert losses == [s*(Q(1, 4) + 2*b*(1-b)), sum(v*(1-v) for v in c)]
    print("n p draws bits losses", n, p, q, 2*(m-1)*(m+2*s), *losses)
    if (n, p) == (5, 7):
        assert losses == [Q(10875, 4096), Q(495, 256)]
        ranks(x, y, c, t)


def ranks(x, y, c, t):
    for extra in range(7):
        # The six edges away from the omitted vertex are the free chords.
        rows = y + identity(20)[4:4+extra]
        assert rank(rows) == 14+extra and rank(project(rows, c)) == 4+extra
        if extra in (0, 5):
            for k in ([14, 15] if extra == 0 else [20]):
                u = [row + [0]*(k-14) for row in x]
                v = rows + [[0]*20 for _ in range(k-len(rows))]
                assert multiply(u, v) == t
                print("deficient bits ranks", 70*k, rank(u), rank(v))
    for u, v in [(identity(15), t), (t, identity(20))]:
        assert multiply(u, v) == t
        print("copy bits ranks", 70*len(v), rank(u), rank(v))


def shifted(j, changed):
    d, c, t = instance(5, 7, changed)
    triangle = [0, 1, -1, 0, 0, 0, 0, 1, 0, 0]
    cycle = [a*triangle[j] for a in triangle]
    assert cycle[j] == 1 and multiply(d, [[z] for z in cycle]) == [[0]]*5
    x = identity(20)[:10] + [[0]*10 + row for row in d]
    y = t[:10]
    for i, a in enumerate(cycle):
        correction = [-a*z for z in identity(10)[j]]
        y.append([z + Q(i == k, 128) for k, z in enumerate(correction)] + correction)
    assert multiply(x, y) == t and rank(x) == 14
    assert all(abs(z) <= 1 for row in x+y for z in row)
    # Exact extrema over every independent draw since x is deterministic.
    for row, target in zip(x, t):
        for col, z in zip(zip(*y, strict=True), target, strict=True):
            ends = [(a*floor(v), a*ceil(v)) for a, v in zip(row, col)]
            assert sum(map(min, ends)) == floor(z)
            assert sum(map(max, ends)) == ceil(z)
    w = project(y[10:], c)
    assert rank(project(y[:10], c)) == 0
    ratio = 1/(2*c[j])
    assert w == [[Q(i == k, 128) + (ratio-1)*a*(j == k)
                  for k in range(10)] for i, a in enumerate(cycle)]
    assert rank(w) == 10-changed and rank(y) == 20-changed
    parity = [[int(128*315*z) % 2 for z in row] for row in w]
    assert all((128*315*z).denominator == 1 for row in w for z in row)
    assert (parity == identity(10)) == (not changed)
    print("shift edge c ratio ranks second", j+1, c[j], ratio, rank(x),
          rank(y), sum(z*(1-z) for z in c))


def pairwise():
    atoms = []
    for i in range(4):
        rest = [((0, 0),)*3]*4 + list(product(((0, 1), (1, 0)), repeat=3))
        for pairs in rest:
            atom = sum(pairs[:i] + ((1, 1),) + pairs[i:], ())
            assert sum(a*b for a, b in zip(atom[::2], atom[1::2])) - 1 == 0
            atoms.append(atom)
    fields = list(zip(*atoms))
    assert len(atoms) == 48 and all(sum(u) == 24 for u in fields)
    assert all(sum(a*b for a, b in zip(u, v)) == 12 for u, v in combinations(fields, 2))
    triple = Q(sum(a*b*c for a, b, c, *_ in atoms), len(atoms))
    assert triple == Q(1, 12) != Q(1, 8)
    print("pairwise zero atoms pairs triple", len(atoms), 28, triple)


if __name__ == "__main__":
    assert __debug__
    # An unrestricted real exponent permits this nonintegral threshold count.
    scale = Q(25, 2)
    assert scale > 10 and max(16, scale)/scale == Q(32, 25)
    assert (315*scale).denominator == 2
    for n, p in [(5, 7), (6, 7), (7, 7), (8, 7), (5, 4), (7, 4)]:
        shared(n, p)
    shifted(2, False)
    shifted(7, False)
    shifted(7, True)
    pairwise()
