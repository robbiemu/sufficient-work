"""Exact small cases for weighted-planes.md. Standard library only."""

from fractions import Fraction as F
from itertools import combinations


def circle(c, s, n):
    assert c * c + s * s == n * n
    return F(c, n), F(s, n)


def half_angle(n):
    return circle(n * n - 1, 2 * n, n * n + 1)


def subtract(t, x):
    c, s = t
    u, v = x
    assert c * v <= s * u
    return c * u + s * v, s * u - c * v


def f(t):
    c, s = t
    assert c >= s >= 0 and c * c + s * s == 1
    return c + s - 1


def delta(t, x):
    return f(t) - f(subtract(t, x))


def integrate(targets):
    """Partial identity decoder. Partition one common uniform draw exactly."""
    points = sorted({F(0), F(1)} | {abs(x) for t in targets for x in t})
    assert points[0] == 0 and points[-1] == 1
    means = [[F(0)] * len(t) for t in targets]
    losses = [F(0)] * len(targets)
    for left, right in zip(points, points[1:]):
        for task, entries in enumerate(targets):
            for j, x in enumerate(entries):
                z = int(x > left) - int(x < -left)
                means[task][j] += (right - left) * z
                losses[task] += (right - left) * (z - x) ** 2
    assert means == targets
    return losses


def candidates(folds, a, b, budget, optimum):
    """Compare every valid whole-subset and split by rational squaring."""
    n = len(folds)
    weights = [f(t) for t in folds]
    valid = equal = 0
    for i, (c, s) in enumerate(folds):
        rest = [j for j in range(n) if j != i]
        for size in range(n):
            for full in combinations(rest, size):
                share = (budget - sum(b[j] * weights[j] for j in full)) / b[i]
                if not 0 <= share <= weights[i]:
                    continue
                valid += 1
                offset = sum(a[j] * weights[j] for j in rest if j not in full)
                # f(t-I(share)) = c sqrt(2-(1+share)^2) + s(1+share) - 1
                rad = 2 - (1 + share) ** 2
                threshold = optimum - offset - a[i] * (s * (1 + share) - 1)
                square = (a[i] * c) ** 2 * rad
                assert rad >= 0 and (threshold <= 0 or square >= threshold**2)
                equal += int(threshold >= 0 and square == threshold**2)
    assert equal >= 1
    return valid, equal


def replay(label, folds, a, b, shares, complementary=(), extra=()):
    """Build two orthogonal-column products and check both losses."""
    one = []
    two = []
    for j, (t, x) in enumerate(zip(folds, shares)):
        u = subtract(t, x)
        v = (x[1], x[0]) if j in complementary else (x[0], -x[1])
        assert u[0] * v[0] + u[1] * v[1] == t[int(j in complementary)]
        one.extend(z * a[j] for z in u)
        two.extend(z * b[j] for z in v)
    floors = [sum(z - z**2 for z in scales) for scales in (a, b)]
    if extra:
        for j, scale in enumerate(extra):
            assert scale >= max((a, b)[j])
            (one, two)[j].append(scale)
            floors[j] += scale - scale**2
    # The omitted matrix entries are all zero and round to zero.
    losses = integrate([one, two])
    e1 = sum(z * f(subtract(t, x)) for t, x, z in zip(folds, shares, a))
    e2 = sum(z * f(x) for x, z in zip(shares, b))
    assert losses == [floors[0] + e1, floors[1] + e2]
    valid, equal = candidates(folds, a, b, e2, e1)
    print(f"{label} D=({losses[0]},{losses[1]}) candidates={valid} equal={equal}")
    return e1, e2


def main():
    zero = circle(1, 0, 1)
    q, p = circle(40, 9, 41), circle(4, 3, 5)
    a, b = (F(4, 5), F(2, 5)), (F(2, 5), F(4, 5))
    assert b[1] * p[0] >= b[0] * q[0]
    assert b[1] * p[1] >= b[0] * q[1]
    assert b[1] * (p[0] - p[1]) / a[1] >= b[0] * (q[0] - q[1]) / a[0]
    x, y = circle(60, 11, 61), circle(84, 13, 85)
    costs = []
    for j, shares in enumerate(((zero, zero), (x, zero), (q, zero), (q, y), (q, p))):
        e1, e2 = replay(f"two-{j}", (q, p), a, b, shares)
        costs.append((e1 / a[1], e2 / b[0]))
    assert costs == [
        (F(162, 205), 0),
        (F(2, 5) + 2 * F(98, 2501), F(10, 61)),
        (F(2, 5), F(8, 41)),
        (F(6, 17), F(1664, 3485)),
        (0, F(204, 205)),
    ]

    # Four distinct scales on each side, with two complementary angles.
    aa = [F(i, 7) for i in (6, 5, 3, 1)]
    bb = [F(i, 9) for i in (2, 3, 5, 8)]
    for j in range(4):
        shares = [p] * j + [y] + [zero] * (3 - j)
        replay(f"four-{j}", [p] * 4, aa, bb, shares, (0, 2), (F(1), F(1)))

    # A shorter first share improves on shortening only the second share.
    q, p = circle(4, 3, 5), circle(21, 20, 29)
    x, y = half_angle(400), half_angle(180)
    assert 2 * delta(p, y) == F(884, 939629) < F(814, 800005) == delta(q, x)
    assert f(y) == F(358, 32401) > F(1596, 160001) == 2 * f(x)
    replay("reverse", (q, p), a, b, (subtract(q, x), p))
    print("exact shared draws and all plane candidates passed")


if __name__ == "__main__":
    main()
