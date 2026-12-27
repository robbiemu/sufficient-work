"""Exact scalar comparisons and two common-axis examples. No input files."""

from fractions import Fraction as F
from math import isqrt


def root_bounds(x):
    n = 10**12
    k = isqrt(int(n * n * x))
    return F(k, n), F(k + 1, n)


def cutoffs():
    # q0 = atan(3/8), L0 = pi/6. The endpoints all round outwards.
    a, b = root_bounds(2)
    c, e = root_bounds(3)
    h, k = root_bounds(73)
    v_min, v_max = 11 / k - 1, 11 / h - 1
    w_min = (c - 1) / 2
    r_min = (11 + 5 * c) / (2 * k) - 1
    r_max = (11 + 5 * e) / (2 * h) - 1
    assert F(3, 8) < a - 1  # q0 < pi/8
    assert F(3, 8) > 2 - c  # q0 > pi/12
    assert root_bounds(F(3, 2))[0] - 1 > (b - 1) / 2
    assert v_min + r_min > b - 1
    assert w_min - v_max + r_min > 2 * root_bounds(1 + 1 / a)[1] - 1 - a
    assert r_max < 2 * (w_min - v_max)
    print("First range scalar inequalities verified")


def direction(c, s, d):
    assert 0 <= min(c, s) and c * c + s * s == d * d
    return F(c, d), F(s, d)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def cost(t):
    return sum(t) - 1


def excess(matrix, ratio):
    # I_4 is the deterministic shared weight. Round adjacent input values
    # using the same uniform draw in both tasks and integrate exactly.
    entries = sum(matrix, ())
    assert all(abs(z) <= 1 for z in entries)
    edges = sorted({F(0), F(1)} | {abs(z) for z in entries})
    means = [F(0)] * len(entries)
    loss = F(0)
    for left, right in zip(edges, edges[1:]):
        for j, value in enumerate(entries):
            draw = (1 if value > 0 else -1) if left < abs(value) else 0
            means[j] += (right - left) * draw
            loss += (right - left) * (draw - value) ** 2
    assert tuple(means) == entries
    floor = F(1, ratio) - F(1, ratio * ratio)
    return ratio * (loss - floor)


def above(q, spend, comparator):
    # F_q(spend) > comparator by comparing the two nonnegative sides.
    c, s = q
    right = comparator + 1 - s * (1 + spend)
    assert 0 <= spend <= cost(q) and right >= 0
    assert c * c * (1 - 2 * spend - spend * spend) > right * right


def example(alpha, beta, ratio, x, budget, answer):
    q = tuple(sorted(alpha, reverse=True))
    v, w = cost(q), cost(beta)
    c, s = dot(q, x), q[1] * x[0] - q[0] * x[1]
    assert s >= 0 and c * c + s * s == 1
    if alpha == q:
        h1, h2 = (c, -s), x
    else:
        h1, h2 = (c, s), x[::-1]
    assert dot(h1, h2) == alpha[0]
    first = (h1 + (0, 0), (0, 0, F(1, ratio), 0))
    second = (h2 + (0, 0), (0, 0, beta[0] / ratio, beta[1] / ratio))
    for m in (first, second):
        assert dot(*m) == 0 and dot(m[0], m[0]) == 1
        assert dot(m[1], m[1]) == F(1, ratio * ratio)
    assert dot(first[1], second[1]) * ratio * ratio == beta[0]
    assert answer == ratio * cost((c, s)) == excess(first, ratio)
    assert budget == w + ratio * cost(x) == excess(second, ratio)
    assert w < min(budget, answer) <= max(budget, answer) < ratio * v
    # Only the two middle candidates apply. Exchange the tasks as well.
    above(q, budget / ratio, (answer - w) / ratio)
    above(q, (answer - w) / ratio, budget / ratio)
    print(f"A = {ratio}, B = {budget}, minimum = {answer}, strict in both orders")


if __name__ == "__main__":
    cutoffs()
    small = direction(35, 12, 37)
    large = direction(3, 4, 5)
    assert small[1] / small[0] < F(3, 8)
    assert cost(small) < cost(large)
    example(small, large, 2, direction(2303, 96, 2305), F(222, 461), F(41496, 85285))
    limit = direction(105, 88, 137)
    assert cost(large) < cost(limit) and limit[0] > limit[1]
    assert 256 * (cost(limit) - cost(large)) >= cost(small) + cost(limit)
    assert 256 * (limit[0] - limit[1]) * large[1] >= 24
    print("Second range thresholds verified")
    example(large, small, 256, direction(24, 7, 25), F(57082, 925), F(9216, 125))
