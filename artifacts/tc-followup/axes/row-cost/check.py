"""Exact witnesses for the weighted plane support inequalities."""

from fractions import Fraction as F
from itertools import pairwise, product


def frame_cost(axes, a, b, mask):
    """Place the uncharged line on an axis, then integrate one common draw."""
    entries = [[], []]
    for i, (c, s) in enumerate(axes):
        assert c * c + s * s == 1
        for task, amplitude in enumerate((a[i], b[i])):
            values = (c, s) if task == mask[i] else (1, 0)
            entries[task].extend(amplitude * v for v in values)
    knots = sorted({F(0), F(1), *entries[0], *entries[1]})
    assert knots[0] == 0 and knots[-1] == 1
    excesses = []
    for task, amplitudes in enumerate((a, b)):
        means = [F(0)] * len(entries[task])
        loss = F(0)
        for left, right in pairwise(knots):
            for j, value in enumerate(entries[task]):
                draw = int(value > left)
                means[j] += (right - left) * draw
                loss += (right - left) * (draw - value) ** 2
        assert means == entries[task]
        excesses.append(loss - sum(z - z * z for z in amplitudes))
    return tuple(reversed(excesses))


def supports(axes, a, b):
    return {
        frame_cost(axes, a, b, mask)
        for mask in product((0, 1), repeat=len(axes))
    }


def check_two():
    axes = [(F(4, 5), F(3, 5)), (F(5, 13), F(12, 13))]
    a = [F(4, 5), F(3, 5)]
    b = [F(3, 4), F(1, 2)]
    points = supports(axes, a, b)
    corners = [(0, F(164, 325)), (F(2, 13), F(8, 25)), (F(59, 130), 0)]
    assert all(corner in points for corner in corners)
    for i, price in enumerate((F(6, 5), F(16, 15))):
        paid = [price * x for x in b]
        knots = sorted({F(0), *a, *paid})
        threshold_cost = F(0)
        for low, high in pairwise(knots):
            for j, (c, s) in enumerate(axes):
                if low < a[j] and low < paid[j]:
                    threshold_cost += (high - low) * (c + s - 1)
        assert min(price * x + y for x, y in points) == threshold_cost
        assert {p for p in points if price * p[0] + p[1] == threshold_cost} == set(
            corners[i:i + 2]
        )
        print(f"Two planes at price {price} give support {threshold_cost}")


def check_threshold_failure():
    # The example has squared row lengths 5/2 and row excess sqrt(10) - 3.
    assert 2 * (F(3, 2) ** 2 + F(1, 2) ** 2) == 5
    assert 2 * (F(3, 2) + F(1, 2)) - 3 == 1
    # sqrt(10) < 2 + sqrt(2) by squaring both positive sides twice.
    assert (10 - 4 - 2) ** 2 < 16 * 2
    print("The single-task row excess falls strictly below the line charge")


def check_relaxed():
    c, s = F(7, 25), F(24, 25)
    lines = [
        (F(25, 32), (0, 1)),
        (F(25, 32), (-s, c)),
        (F(7, 16), (F(4, 5), F(3, 5))),
    ]
    for i, j in product(range(2), repeat=2):
        assert sum(t * z[i] * z[j] for t, z in lines) == int(i == j)
    total = sum(t * (abs(x) + abs(c * x + s * y)) for t, (x, y) in lines)
    assert total == F(11, 5) < 1 + c + s == F(56, 25)
    assert (total - 2) / (c + s - 1) == F(5, 6)
    print(f"Relaxed equal-scale support {total - 2}, orthogonal support {c + s - 1}")


def check_separated():
    axes = [(F(4, 5), F(3, 5)), (F(5, 13), F(12, 13)), (F(7, 25), F(24, 25))]
    a = [F(4, 5), F(2, 5), F(4, 5)]
    b = [F(1, 2), F(4, 5), F(2, 5)]
    for x, y, (_, s) in zip(a, b, axes):
        assert max(x, y) >= (1 + s) * min(x, y)
    target = sum(min(x, y) * (c + s - 1) for x, y, (c, s) in zip(a, b, axes))
    assert min(x + y for x, y in supports(axes, a, b)) == target
    print(f"Three separated planes give support {target}")


if __name__ == "__main__":
    check_two()
    check_threshold_failure()
    check_relaxed()
    check_separated()
