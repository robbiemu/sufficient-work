"""Independent finite checks of weighted-planes.md. Python 3.11, no dependencies."""

from fractions import Fraction as F
from itertools import product


def circle(x, y, z):
    assert x * x + y * y == z * z
    return F(x, z), F(y, z)


def half(n):
    return circle(n * n - 1, 2 * n, n * n + 1)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def turn(a, i, j, pair):
    c, s = pair
    a[i][i], a[j][i], a[i][j], a[j][j] = c, s, -s, c


def tr(a):
    return [list(col) for col in zip(*a, strict=True)]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def mul(a, b):
    columns = tr(b)
    return [[dot(x, y) for y in columns] for x in a]


def norm1(a):
    return sum(abs(x) for row in a for x in row)


def pivot():
    # The third column has the same direction as the second but smaller leverage.
    c, s = half(200)
    u, v = half(80)
    j = [[c, -s], [s * u, c * u], [s * v, c * v]]
    f = [[F(60, 61), 0], [0, F(12, 13)], [F(11, 61), 0], [0, F(5, 13)]]
    assert mul(tr(j), j) == mul(tr(f), f) == eye(2)
    m = mul(mul(f, [[F(3, 4), 0], [0, F(1, 4)]]), tr(j))
    y = mul(f, tr(j))
    kept = []
    slopes = []
    for i, (x, w) in enumerate(zip(tr(m), tr(y), strict=True)):
        n = sum(map(abs, x))
        if n * n < 2 * dot(x, w) ** 2:
            k = max(range(4), key=lambda r: abs(x[r]))
            kept.append((i, k))
            slopes.append(n / abs(x[k]) - 1)
    assert kept == [(0, 0), (1, 1)]
    assert slopes[0] < F(1, 3) < slopes[1] < 1
    assert m[0][1] and m[1][0]
    assert mul([[F(11, 60), 0], [0, F(5, 12)]], m[:2]) == m[2:]
    # Enclose f(arctan r) by squaring positive quantities.
    for r, lo in zip(slopes, [16, 32], strict=True):
        z = (1 + r) ** 2 / (1 + r * r)
        assert (1 + F(lo, 100)) ** 2 < z < (1 + F(lo + 1, 100)) ** 2
    e = norm1(m) - 1
    assert F(3 * 17 + 33, 400) < e < F(16 + 3 * 32, 400)
    print(f"pivot columns {kept}, excess {e}, opposite pairing < 21/100, same pairing > 7/25")


def loss(u, y, t):
    # Integrate one uniform draw for all scalar entries, including the kernel.
    points = sorted({0, 1} | {abs(x) for row in y for x in row})
    assert points[-1] == 1
    mean = [[0] * len(row) for row in y]
    d = 0
    for left, right in zip(points, points[1:]):
        mid = F(left + right, 2)
        v = [[int(x > mid) - int(x < -mid) for x in row] for row in y]
        z = mul(u, v)
        for i, row in enumerate(v):
            for j, x in enumerate(row):
                mean[i][j] += (right - left) * x
                d += (right - left) * (z[i][j] - t[i][j]) ** 2
    assert mean == y and mul(u, mean) == t
    return d


def case_a():
    # A has rank seven. Two planes, two extra active axes, one idle image axis.
    a = eye(8)
    a[0][7], a[5][7], a[7][7] = 2, -3, 0
    kernel = [-2, 0, 0, 0, 0, 3, 0, 1]
    assert [dot(row, kernel) for row in a] == [0] * 8
    right = [eye(4), eye(3)]
    turn(right[0], 0, 1, circle(3, 4, 5))
    turn(right[1], 0, 1, circle(5, -12, 13))
    z1, z2 = [[0] * 4 for _ in a], [[0] * 3 for _ in a]
    z1[0][0], z1[2][1], z1[4][2], z1[5][3] = F(3, 4), F(1, 3), F(3, 4), 1
    z2[0][0], z2[1][0] = F(1, 5), F(3, 20)
    z2[2][1], z2[3][1], z2[4][2] = F(2, 5), F(8, 15), F(2, 3)
    inputs = []
    for z, r, h in zip([z1, z2], right, [-5, 7], strict=True):
        c = mul(z, r)
        b = [[x + h * k for x in row] for row, k in zip(c, kernel, strict=True)]
        assert mul(a, b) == c
        inputs.append(b)
    # The middle distance is p - arctan(5/12) for p = arctan(3/4).
    residual = [circle(4, 3, 5), circle(63, 16, 65), (1, 0)]
    points = []
    for i, j in [(0, 0), (1, 0), (2, 0), (2, 1), (2, 2)]:
        l = eye(8)
        c, s = residual[i]
        turn(l, 0, 1, (c, -s))
        turn(l, 2, 3, residual[j])
        g = tr(l)
        for row, k in zip(g, kernel, strict=True):
            row[7] = 10 * k
        inverse = mul(l, a)
        inverse[7][7] = F(1, 10)
        assert mul(inverse, g) == eye(8)
        u = mul(mul(l, a), g)
        assert u == eye(8)[:7] + [[0] * 8]
        costs = []
        for r, b, floor in zip(right, inputs, [F(43, 72), F(91, 144)], strict=True):
            y = mul(mul(inverse, b), tr(r))
            t = mul(mul(l, mul(a, b)), tr(r))
            assert max(map(abs, y[7])) > F(1, 10)
            costs.append(loss(u, y, t) - floor)
        points.append(costs)
    assert points == [[F(13, 30), 0], [F(23, 78), F(1, 13)], [F(2, 15), F(1, 10)],
                      [F(14, 195), F(119, 390)], [0, F(11, 30)]]
    gaps = []
    for i in [1, 3]:
        mix = [(3 * x + 10 * y) / 13 for x, y in zip(points[i - 1], points[i + 1], strict=True)]
        assert mix[1] == points[i][1]
        gaps.append(points[i][0] - mix[0])
    assert gaps == [F(6, 65), F(8, 195)]
    print(f"Case A checked {len(points)} policies, randomized improvements {gaps[0]} and {gaps[1]}")


def at_least_root(x, square):
    assert x >= 0 and x * x >= square >= 0
    return x * x == square


def branch(value, angle, share):
    # value >= f(angle - I(share))
    c, s = angle
    h = 1 + share
    return at_least_root(value + 1 - s * h, c * c * (2 - h * h))


def case_b():
    q, p = circle(12, 5, 13), circle(4, 3, 5)
    a, b = [F(7, 8), F(1, 2)], [F(13, 20), F(1)]
    w1, w2 = F(4, 13), F(2, 5)
    unit = (1, 0)
    motions = [(unit, unit), (half(41), half(55)), (half(41), half(-55))]
    for c, s in (circle(60, 11, 61), q, p):
        motions.extend([((c, s), unit), ((c, -s), unit)])
    bases = [unit, (0, 1), p]
    checked = first = second = cross = two_tilts = 0
    tight = set()
    for directions in [(q, p[::-1]), (q[::-1], p)]:
        c, s = tr(directions)
        assert b[1] * c[1] >= b[0] * c[0] and b[1] * s[1] >= b[0] * s[0]
        assert b[1] * c[1] == b[0] * c[0] or b[1] * s[1] == b[0] * s[0]
        assert b[1] * abs(c[1] - s[1]) / a[1] == b[0] * abs(c[0] - s[0]) / a[0]
        v = eye(4)
        turn(v, 0, 2, directions[0])
        turn(v, 1, 3, directions[1])
        for side, k, n, (t, r) in product([0, 1], bases, bases, motions):
            base = eye(4)
            turn(base, 0, 1, k)
            turn(base, 2, 3, n)
            w = eye(4)
            turn(w, 0, 2, t)
            turn(w, 1, 3, r)
            w = mul(mul(base, w), tr(base))
            l = tr(w) if side == 0 else mul(tr(w), tr(v))
            assert mul(l, tr(l)) == eye(4)
            e1, e2 = [sum(scales[i] * (sum(abs(row[i]) for row in y) - 1) for i in range(2))
                      for y, scales in [(l, a), (mul(l, v), b)]]
            checked += 1
            if e2 <= b[0] * w1:
                first += 1
                eq = branch((e1 - a[1] * w2) / a[0], q, e2 / b[0])
                if eq and 0 < e2 < b[0] * w1:
                    tight.add((directions, 1))
            if e1 > a[1] * w2:
                continue
            second += 1
            eq = branch((e2 - b[0] * w1) / b[1], p, e1 / a[1])
            if eq and 0 < e1 < a[1] * w2:
                tight.add((directions, 2))
            if side:
                continue
            # Test (7) and both dual bounds, including two simultaneous tilts.
            cross += 1
            h = 1 + e1 / a[1]
            rad = 2 - h * h
            d = [1 - w[i][i] for i in range(4)]
            assert sum(d[:2]) == sum(d[2:])
            at_least_root(2 - h - 2 * dot(a, d[:2]) / a[1], rad)
            x = [[w[i + 2][j] * a[j] for j in range(2)] for i in range(2)]
            det = x[0][0] * x[1][1] - x[0][1] * x[1][0]
            two_tilts += int(det != 0)
            nuc_sq = sum(dot(row, row) for row in x) + 2 * abs(det)
            at_least_root(1 - 2 * nuc_sq / a[1]**2, h * h * rad)
            gain = sum(b[i] * (c[i] * d[i] + s[i] * d[i + 2] + (c[i] - s[i]) * w[i + 2][i])
                       for i in range(2))
            assert e2 >= b[0] * w1 + b[1] * w2 - gain
            branch(w2 - gain / b[1], p, e1 / a[1])
    assert len(tight) == 4 and 0 < two_tilts < cross
    print(f"Case B checked {checked} settings, {first} first bounds, {second} reverse bounds, "
          f"{cross} rotation bounds ({two_tilts} with two tilts), interior equalities on both arcs for both sign choices")


if __name__ == "__main__":
    pivot()
    case_a()
    case_b()
