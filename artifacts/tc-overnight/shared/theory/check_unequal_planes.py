"""Exact small cases accompanying unequal-planes.md. No random inputs."""

from fractions import Fraction as F


def direction(a, b, n):
    """A unit direction represented by its cosine and sine."""
    assert a * a + b * b == n * n and n > 0
    return (F(a, n), F(b, n))


def rotate(u, v):
    c, s = u
    a, b = v
    return (c * a - s * b, s * a + c * b)


def subtract(u, v):
    return rotate(u, (v[0], -v[1]))


def cost(u):
    c, s = u
    assert c * c + s * s == 1 and 0 <= s <= c
    return c + s - 1


def inner(x, y):
    return sum(a * b for a, b in zip(x, y))


def embed(pair, i, count, scale):
    column = [F(0)] * (2 * count)
    column[2 * i:2 * i + 2] = [a * scale for a in pair]
    return column


def integrate(tasks):
    """Identity weight. One common uniform draw for every input coefficient."""
    flat = [[x for col in columns for x in col] for columns in tasks]
    cuts = sorted({F(0), F(1)} | {abs(x) for task in flat for x in task})
    assert cuts[0] == 0 and cuts[-1] == 1
    means = [[F(0)] * len(task) for task in flat]
    losses = [F(0)] * len(tasks)
    for lo, hi in zip(cuts, cuts[1:]):
        for t, task in enumerate(flat):
            for j, x in enumerate(task):
                sign = (x > 0) - (x < 0)
                z = sign if abs(x) >= hi else 0
                means[t][j] += (hi - lo) * z
                losses[t] += (hi - lo) * (z - x) ** 2
    assert means == flat
    return losses


def policy(label, planes, expected, scales=(F(1), F(1))):
    """Each plane states a folded angle, task 2's share and complement flag."""
    count = len(planes)
    tasks = [[], []]
    expenses = [F(0), F(0)]
    for i, (p, x, complementary) in enumerate(planes):
        y = subtract(p, x)
        expenses[0] += cost(y)
        expenses[1] += cost(x)
        tasks[0].append(embed(y, i, count, scales[0]))
        second = (x[1], x[0]) if complementary else (x[0], -x[1])
        tasks[1].append(embed(second, i, count, scales[1]))
    assert tuple(expenses) == expected
    for t, task in enumerate(tasks):
        for i, u in enumerate(task):
            for j, v in enumerate(task):
                assert inner(u, v) == (i == j) * scales[t] ** 2
    for i, u in enumerate(tasks[0]):
        for j, v in enumerate(tasks[1]):
            p, _, complementary = planes[i]
            dot = p[1] if complementary else p[0]
            assert inner(u, v) == (i == j) * dot * scales[0] * scales[1]
    losses = integrate(tasks)
    for scale, e, loss in zip(scales, expected, losses):
        floor = count * scale * (1 - scale)
        assert loss == floor + scale * e
    print(label, "E", *expenses, "D", *losses)


def vector_check():
    """Simply projecting the vector onto its two largest entries is too costly."""
    alpha = direction(12, 5, 13)
    delta = direction(2499, 100, 2501)
    shortening = direction(39999, 400, 40001)
    eta = direction(2303, 96, 2305)
    axis = subtract(alpha, shortening)
    v = (alpha[0] * delta[0], alpha[1] * delta[0], delta[1])
    assert inner(v, v) == 1
    D = sum(v) - 1
    assert (1 + D) ** 2 < 2
    # sin(theta) > D + D^2/4 implies f(theta/2) > D/2.
    assert 1 - v[0] ** 2 > (D + D ** 2 / 4) ** 2
    assert cost(alpha) + cost(delta) > D
    assert inner(v, axis + (0,)) >= eta[0]
    assert cost(eta) <= cost(axis)
    assert cost(axis) + cost(eta) <= D
    print("vector", "E", D, "projected", cost(alpha) + cost(delta),
          "shortened upper bound", cost(axis) + cost(eta))


def scalar_checks():
    # f(arctan(1/4)) > (sqrt(2)-1)/2.
    assert (F(100, 17) - 3) ** 2 > 8 and F(100, 17) > 3
    assert (2 + F(1, 4)) ** 2 > 5
    assert (3 + F(1, 6)) ** 2 > 10
    x = F(3, 16)
    assert 1 - x / 2 - x ** 2 / 6 >= F(9, 10)
    assert F(9, 10) * x > F(1, 6)
    assert x * (1 + x / 3) == F(51, 256) < F(1, 5)
    assert F(27, 25) >= 1 + x / 3
    assert x * (1 + F(3, 2)) < 1
    # 3(2+A^2)/4 - (1+A) = 3(A-2/3)^2/4 + 1/6.
    assert F(3, 4) * F(2, 3) ** 2 + F(1, 6) == F(1, 2)
    print("scalar comparisons passed")


def main():
    p, q = direction(4, 3, 5), direction(40, 9, 41)
    x, z = direction(84, 13, 85), direction(1, 0, 1)
    y = subtract(p, x)
    assert y == direction(15, 8, 17)
    assert cost(x) < cost(q) < cost(p)
    full, low, high = F(122, 205), F(12, 85), F(1622, 3485)
    budget, answer = F(1172, 3485), F(6, 17)
    assert cost(q) < budget < answer < cost(p)
    assert cost(q) + cost(x) == budget and cost(y) == answer
    policy("floor 2", [(p, z, False), (q, z, False)], (full, 0))
    policy("lower outer", [(p, z, False), (q, x, False)], (high, low))
    policy("small whole", [(p, z, False), (q, q, False)], (F(2, 5), F(8, 41)))
    policy("middle", [(p, x, False), (q, q, False)], (answer, budget))
    policy("middle reversed", [(p, y, True), (q, z, False)], (budget, answer))
    policy("large whole", [(p, p, False), (q, z, False)], (F(8, 41), F(2, 5)))
    policy("upper outer", [(p, p, False), (q, subtract(q, x), True)], (low, high))
    policy("floor 1", [(p, p, False), (q, q, False)], (0, full))
    extra = direction(12, 5, 13)
    policy("three scaled", [(p, z, True), (extra, z, False), (q, x, True)],
           (high + F(4, 13), low), (F(2, 3), F(1, 2)))
    beta = direction(77, 36, 85)
    # Both sums are acute. Twice beta exceeds p+q, certifying all clips.
    assert rotate(beta, beta)[0] > 0 and rotate(p, q)[0] > 0
    assert rotate(beta, beta)[1] > rotate(p, q)[1]
    assert cost(beta) == F(28, 85) < budget < answer
    print("clipped witness", cost(beta), cost(beta), "budget", budget, "optimum", answer)
    vector_check()
    scalar_checks()


if __name__ == "__main__":
    main()
