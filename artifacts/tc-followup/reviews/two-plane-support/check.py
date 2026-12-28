"""Independent rational checks of contact, scalar forms and the row counterexample."""

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def sparse_pairs():
    # Each image has a coordinate and a disjoint two-row line.
    basis = [tuple(int(i == j) for j in range(6)) for i in range(6)]
    lines = [(1, 1), (3, 4), (4, 3), (5, 12), (12, 5)]
    cases = positive = 0
    for i in range(6):
        for j, k in combinations(sorted(set(range(6)) - {i}), 2):
            for (a, b), (c, d), sign in product(lines, lines, (-1, 1)):
                u = (0, a, b, 0, 0, 0)
                v = tuple(c * x + sign * d * y for x, y in zip(basis[j], basis[k]))
                cross = [dot(x, y) for x in (basis[0], u) for y in (basis[i], v)]
                m, n = dot(u, u), dot(v, v)
                # For the two squared principal cosines, clear denominators by mn.
                p, q, r, s = cross
                det = (p * s - q * r) ** 2
                trace = m * n * p**2 + m * q**2 + n * r**2 + s**2
                two = det > 0 and m * n - trace + det > 0
                separate = {j, k}.isdisjoint({1, 2})
                assert two == (separate and i in (1, 2) and 0 in (j, k))
                cases += 1
                positive += two
    assert (cases, positive) == (3000, 300)
    print("support patterns", cases, "two positive folds", positive)


def ties():
    w = F(2, 5)
    scales = (1, F(1, 2))
    costs = sorted(sum(t * z * w for t, z in zip(mask, scales))
                   for mask in product((0, 1), repeat=2))
    assert costs == [0, F(1, 5), F(2, 5), F(3, 5)]
    mixed = (costs[1] + costs[2]) / 2
    # A simultaneous 45-degree change of basis on both isoclinic images.
    squared_length = sum(z**2 for z in scales) / 2
    row_bound_squared = (2 * (2 + w)) ** 2 * squared_length
    assert row_bound_squared == F(72, 5) > (2 * sum(scales) + costs[-1]) ** 2
    print("tied price budget", mixed, "between contacts", costs[1], costs[2])


def circle(t):
    return (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)


def forms():
    tests = 0
    for t in (F(1, 100), F(1, 4), F(1, 3), F(2, 5), F(7, 17), F(70, 169)):
        C, S = circle(t)
        c, s = circle(S / C)
        w, ratio = c + s - 1, 2 / (1 + C + S)
        assert 0 < c < 1 and ratio == (1 + t*t) / (1 + t)
        assert 2*C + 2*S*(1 - S)/C == 2 + w * ratio
        rays = {circle(F(i, 40)) for i in range(-40, 41)} | {(s, -c), (S, -C)}
        for x, y in rays:
            X, Y = C*x + S*y, C*y - S*x
            equal = 2*C*X*X + 2*S*(1 - S)*Y*Y/C
            threshold = (1 + s + c)*x*x + s*y*(x + y)
            for level in (0, F(1, 2), 1, 2):
                A = 1 + level*s
                q = (A + c)*x*x + s*y*(x + y)
                bound = equal + level*(threshold - equal) if level < 1 else q
                assert bound <= A*abs(x) + abs(c*x + s*y)
                if (x, y) == (s, -c):
                    assert q - A*s == s*(1 - s)*(1 + s - A)
                tests += 1
    print("quadratic tests", tests)


def contrasts():
    # Four rows per block, three mutually orthogonal zero-sum contrasts per block.
    low = None
    count = 0
    for subset in combinations(range(12), 7):
        occupancies = [sum(i // 3 == j for i in subset) for j in range(4)]
        # The revised contribution of each block is sqrt(1 + 4k).
        floor = sum(isqrt(1 + 4*k) for k in occupancies)
        gap = F(1, 40) + F(floor - 4 - 14, 1024)
        low = min(gap, low) if low is not None else gap
        count += 1
    assert count == 792 and low == F(83, 5120) > F(29, 2560)
    print("paddings", count, "row integral gap at least", low)


if __name__ == "__main__":
    sparse_pairs()
    ties()
    forms()
    contrasts()
