#!/usr/bin/env python3
"""Check exact fixed-grid moment scoring and the four-coordinate Walsh witness."""

from fractions import Fraction
from itertools import product
import json


WALSH = ((1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1))
INPUTS = ((1, 1, 1, 1), (1, 1, 1, -1))
HALF = Fraction(1, 2)


def transform(x, mask):
    return [sum(HALF * u * v * s for u, v, s in zip(row, x, mask)) for row in WALSH]


def direct(y):
    return sum((value - max(-1, min(1, round(value)))) ** 2 for value in y)


def moments(y):
    magnitude = [abs(v) for v in y]
    active = [v for v in magnitude if v > HALF]
    return sum(v * v for v in magnitude) + len(active) - 2 * sum(active)


def main():
    assert tuple(map(abs, INPUTS[0])) == tuple(map(abs, INPUTS[1]))
    losses = []
    for mask in product((-1, 1), repeat=4):
        values = [transform(x, mask) for x in INPUTS]
        loss = [direct(y) for y in values]
        assert loss == [moments(y) for y in values]
        assert sorted(loss) == [0, 1]
        assert all(sum(v * v for v in y) == 4 for y in values)
        losses.append([int(v) for v in loss])
    expected = [str(Fraction(sum(row[j] for row in losses), 16)) for j in range(2)]
    assert expected == ["1/2", "1/2"]
    print(json.dumps({"masks": len(losses), "losses": losses,
                      "expected_loss": expected, "same_raw_magnitudes": True}, indent=2))


if __name__ == "__main__":
    main()
