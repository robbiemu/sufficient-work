"""Exact checks for W1. Run with python3 -B check.py."""

from fractions import Fraction as Q
from itertools import combinations, product


def unit(n, j):
    return [int(i == j) for i in range(n)]


def scale(c, v):
    return [c * x for x in v]


def tr(m):
    return [list(r) for r in zip(*m, strict=True)]


def mul(x, y):
    cols = tr(y)
    return [[sum(a * b for a, b in zip(r, c, strict=True)) for c in cols] for r in x]


def rank(rows):
    basis = {}
    for row in rows:
        v = list(map(Q, row))
        for j in sorted(basis):
            if v[j]:
                v = [a - v[j] * b for a, b in zip(v, basis[j], strict=True)]
        if any(v):
            i = next(j for j, x in enumerate(v) if x)
            basis[i] = scale(1 / v[i], v)
    return len(basis)


def width(r, size, common=False):
    return r if r <= 3 else min(size, r * (r + 1) // 2 + common)


def tests(t, split, image, rows, k):
    m, n = len(t), len(t[0])
    a, b, r = rank(image), rank(rows), rank(t)
    p = width(r, m, True)
    w, second = 0, True
    for block in (range(split), range(split, n)):
        embedded = [[x if j in block else 0 for j, x in enumerate(row)] for row in t]
        dim = b - rank([[x for j, x in enumerate(row) if j not in block] for row in rows])
        wi = width(rank(embedded), len(block))
        second &= dim >= wi and rank(rows + embedded) == b
        w += wi
    threshold = a + b + 2 * r + 4 * min(p, w)
    return (a >= p, second, k >= threshold), threshold


def sign(x):
    return (x > 0) - (x < 0)


def draw(v, z):
    return v if z is None else [sign(x) * (z < abs(x)) for x in v]


def ordinary(slots):
    return lambda z=None, j=None: [(draw(x, z), draw(y, z)) for x, y in slots]


def random_rows(t, z, j):
    for i, row in enumerate(t):
        if not any(row):
            continue
        c = max(range(len(row)), key=lambda h: abs(row[h]))
        x = scale(sign(row[c]) * Q(1, 2), tr(t)[c])
        for side, pos in product((0, 1), repeat=2):
            s = (-1) ** side
            if z is None:
                yield x, scale(s * Q(1, 2), row)
            else:
                u = draw(x, z)
                u[i] = int(pos == j and z < abs(row[c]))
                yield u, scale(s * (pos == (j ^ side)), draw(row, z))


def lift(t, basis, dual, extra_x=(), extra_y=()):
    left, right = [0] * len(t), [0] * len(t[0])

    def slots(z=None, j=None):
        for f, y in zip(basis, mul(basis, t), strict=True):
            for _ in range(4):
                if z is None:
                    yield scale(Q(1, 2), f), scale(Q(1, 2), y)
                elif j:
                    yield draw(f, z), right
                else:
                    yield left, draw(y, z)
        if dual:
            for y, x in random_rows(tr(t), z, j):
                yield x, y
        else:
            yield from random_rows(t, z, j)
        for x in extra_x:
            yield draw(x, z), right
        for y in extra_y:
            yield left, draw(y, z)

    return slots


def flatten(rows):
    return [v for row in rows for v in row]


def audit(name, t, split, image, rows, slots, expected):
    xs, ys = map(list, zip(*slots(), strict=True))
    k = len(xs)
    assert mul(tr(xs), ys) == t
    assert rank(xs) == rank(image) == rank(image + xs)
    assert rank(ys) == rank(rows) == rank(rows + ys)
    flags, threshold = tests(t, split, image, rows, k)
    assert flags == expected
    # Each example exercising test 3 uses its exact sufficient width.
    if flags[2]:
        assert k == threshold
    # One uniform variable and one independent bit are shared by every slot.
    centers = flatten(xs + ys)
    assert max(map(abs, centers)) <= 1
    cuts = sorted({Q(0), Q(1)} | {Q(abs(x)) * a for x in centers for a in (1, 2)
                                 if a * abs(x) < 1})
    means = [0] * len(centers)
    outputs = [0] * len(flatten(t))
    losses = [0, 0]
    for lo, hi in zip(cuts, cuts[1:]):
        for j in (0, 1):
            prob = (hi - lo) / 2
            u, v = map(list, zip(*slots((lo + hi) / 2, j), strict=True))
            for i, (x, y) in enumerate(zip(centers, flatten(u + v), strict=True)):
                assert y in (0, sign(x))
                means[i] += prob * y
            decoded = mul(tr(u), v)
            for i, (x, y) in enumerate(zip(flatten(t), flatten(decoded), strict=True)):
                assert y in (0, sign(x))
                outputs[i] += prob * y
                losses[i % len(t[0]) >= split] += prob * (x - y) ** 2
    assert means == centers and outputs == flatten(t)
    for task, part in enumerate(([r[:split] for r in t], [r[split:] for r in t])):
        assert losses[task] == sum(abs(x) - x * x for x in flatten(part))
    print(name, "k", k, "tests", *map(int, flags), "threshold", threshold,
          "atoms", 2 * (len(cuts) - 1), "losses", *losses)
    return losses


def deletion():
    # v/sqrt(6) is a frame. Vary the squared row factors to (1+t*s)/6.
    v, s = [], []
    for i, j in combinations(range(4), 2):
        for side in (-1, 1):
            v.append([int(i == k) + side * (j == k) for k in range(4)])
            s.append({1: 1, 2: 0, 3: -1}[i ^ j])
    constraints = []
    for i in range(4):
        for j in range(i, 4):
            row = [x[i] * x[j] for x in v]
            constraints.append(row)
            assert sum(row) == 6 * (i == j)
            assert sum(a * b for a, b in zip(s, row)) == 0
    assert rank(constraints) == 10
    gradients = []
    for j in (1, 2):
        # Z_j = (I + e_j e_0^T)/4 in zero-based indices.
        z = [unit(4, i) for i in range(4)]
        z[j][0] += 1
        cost = [sum(map(abs, x)) for x in mul(v, z)]
        gradients.append(cost)
        slope = sum(a * b for a, b in zip(cost, s))
        assert slope == (-2 if j == 1 else 0)
        plus, flat = [sum(a for a, b in zip(cost, s) if b == d) for d in (1, 0)]
        assert 2 * plus ** 2 < (sum(cost) - flat) ** 2
        print("frame task", j, "slope times 8 sqrt(6)", slope,
              "cost times 4 sqrt(6)", sum(cost), "to", flat, "+", plus, "sqrt(2)")
    assert rank(constraints + gradients[1:]) == 11
    assert rank(constraints + gradients) == 12
    assert s.count(-1) == 4


def test_lifts():
    # A rational reflection supplies non-coordinate orthonormal vectors.
    f = [[Q(i == j) - Q(1, 3) for i in range(6)] for j in range(6)]
    assert mul(f, tr(f)) == [unit(6, i) for i in range(6)]
    g, zero = f[4], [0] * 6
    h = [0, 0, 0, Q(3, 5), 0, 0, Q(4, 5), 0]
    t = tr([f[0], f[1], scale(Q(-1, 2), f[2]), zero,
            f[2], scale(Q(-1, 4), f[3]), zero, zero])
    left = [(unit(6, i), row) for i, row in enumerate(t)]
    right = [(tr(t)[i], unit(8, i)) for i in (0, 1, 2, 4, 5)]
    right += [(zero, h), (g, [0] * 8)]
    one = audit("partial identity", t, 4, f, t, ordinary(left), (1, 0, 0))
    two = audit("private axes", t, 4, f[:5], [y for x, y in right],
                ordinary(right), (0, 1, 0))
    three = audit("transposed lift", t, 4, f[:5], t + [h],
                  lift(t, f[:4], True, [g], [h]), (0, 0, 1))
    assert one == two == three
    wide = tr(f[:4] + [scale(Q(-1, 2), v) for v in f[:4]])
    audit("row lift", wide, 4, f[:4], wide, lift(wide, f[:4], False), (0, 0, 1))
    empty = [[0, 0], [0, 0]]
    extras = [[Q(3, 5), Q(4, 5)]]
    audit("rank zero", empty, 1, extras, extras,
          lift(empty, [], False, extras, extras), (1, 1, 1))


def simplex_bounds():
    # Compare sqrt(a) + sqrt(b) with a nonnegative rational c.
    def at_most(a, b, c):
        d = c * c - a - b
        return d >= 0 and d * d >= 4 * a * b

    knots = list(map(Q, ("0", ".015", ".04", ".05")))
    values = list(map(Q, ("4.47", "5", "5.26", "5.32")))
    for j, (x, y) in enumerate(zip(knots, values), 1):
        assert not at_most(20 * (1 - x) ** 2, 12 * x * (2 - x), y)
        bound = j - sum(knots[:j])
        assert at_most(Q(5 * (j - 1) ** 2, 4), Q(5 - j, 4), bound)
        assert j * (j - 1) <= bound ** 2
    slopes = [(values[i] - values[i - 1]) / (knots[i] - knots[i - 1]) for i in range(1, 4)]
    assert slopes[0] > slopes[1] > slopes[2] > 0
    assert (2 * values[-1] - 5) ** 2 < 33 and sum(values) == Q("20.05")
    # Five-axis row estimate and matching-permutation constants.
    gap = Q(180, 31)
    assert 11 - gap > 0 and (11 - gap) ** 2 > 4 * gap
    assert Q(15, 16) * Q(4, 5) ** 2 > Q(1, 2) > Q(25, 2) * Q(".11") ** 2
    assert Q(5, 2) * Q(11, 169) * 4 < 1
    a, b = Q(1, 2), Q(1, 128)
    assert 2 * a * a > (a + sum(values) * b) ** 2 and a * a > 90 * b * b
    assert a * a + 5 * b * b < 1
    print("simplex four-axis bound", sum(values), "additional cost", (sum(values) - 20) * b)


def simplex():
    edges = list(combinations(range(5), 2))
    d = [[int(i == j) - int(i == h) for j, h in edges] for i in range(5)]
    assert mul(d, tr(d)) == [[5 * (i == j) - 1 for j in range(5)] for i in range(5)]
    t = [scale(Q(1, 2), unit(10, i)) + scale(Q(i + 1, 16), unit(10, i))
         for i in range(10)] + [scale(Q(1, 128), row) + [0] * 10 for row in d]
    assert rank(t) == 14 and rank([r[:10] for r in t]) == rank([r[10:] for r in t]) == 10
    x = [unit(15, i) for i in range(10)] + [unit(14, i) + [-1] for i in range(10, 14)]
    slots = ordinary(list(zip(x, t[:14], strict=True)))
    loss = audit("simplex", t, 10, tr(t), t, slots, (0, 0, 0))
    assert loss == [Q(10875, 4096), Q(495, 256)]
    for k in (14, 115, 116):
        assert tests(t, 10, tr(t), t, k) == ((False, False, k >= 116), 116)
        print("simplex k", k, "bits", 2 * k * 35)


if __name__ == "__main__":
    deletion()
    test_lifts()
    simplex_bounds()
    simplex()
