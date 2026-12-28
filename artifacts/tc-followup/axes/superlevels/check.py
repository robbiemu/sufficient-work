"""Exact witnesses for the two-plane and quadratic support arguments."""

import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tc-overnight/shared/theory"))
from check_weighted_planes import circle, f, integrate, subtract


def endpoints():
    angles = circle(21, 20, 29), circle(4, 3, 5)
    a = F(4, 5), F(3, 5)
    b = F(3, 5), F(1, 2)
    weights = tuple(map(f, angles))
    zero = circle(1, 0, 1)
    floors = [sum(v - v**2 for v in scales) for scales in (a, b)]
    points = {}
    for choice in product((0, 1), repeat=2):
        first, second = [], []
        for i, paid_by_second in enumerate(choice):
            turn = angles[i] if paid_by_second else zero
            u = subtract(angles[i], turn)
            v = turn[0], -turn[1]
            assert sum(x * y for x, y in zip(u, v)) == angles[i][0]
            first.extend(a[i] * x for x in u)
            second.extend(b[i] * y for y in v)
        losses = integrate([first, second])
        e1, e2 = [v - floor for v, floor in zip(losses, floors)]
        assert e1 == sum((1 - k) * a[i] * weights[i] for i, k in enumerate(choice))
        assert e2 == sum(k * b[i] * weights[i] for i, k in enumerate(choice))
        points[choice] = e2, e1
    polygon = [points[i] for i in ((0, 0), (1, 0), (1, 1))]
    assert polygon == [(0, F(414, 725)), (F(36, 145), F(6, 25)), (F(13, 29), 0)]
    middle = tuple((x + y) / 2 for x, y in zip(*polygon[:2]))
    assert middle == (F(18, 145), F(294, 725)) and middle not in points.values()
    for i in range(2):
        price = a[i] / b[i]
        minimum = min(y + price * x for x, y in points.values())
        assert minimum == sum(min(ai, price * bi) * w for ai, bi, w in zip(a, b, weights))
        assert all(y + price * x == minimum for x, y in polygon[i : i + 2])
        print("price", price, "support", minimum)
    print("mixed budget", middle[0], "first excess", middle[1])


def raw_integral():
    top = [F(3, 20)] * 16 + [F(4, 5), 0]
    next_line = [-F(1, 5)] * 16 + [F(3, 5), 0]
    frame = [top, next_line]
    for i in range(7):
        v = [F(0)] * 18
        start = 4 * (i // 3)
        pattern = [(1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1)][i % 3]
        v[start : start + 4] = [F(x, 2) for x in pattern]
        frame.append(v)
    for i, v in enumerate(frame):
        for j, w in enumerate(frame):
            assert sum(x * y for x, y in zip(v, w)) == (i == j)
    small = F(9, 16)
    first = [F(4, 5) * x - F(3, 5) * small * y for x, y in zip(top, next_line)]
    second = [F(3, 5) * x + F(4, 5) * small * y for x, y in zip(top, next_line)]
    assert first == [F(3, 16)] * 16 + [F(7, 16), 0]
    assert second == [0] * 16 + [F(3, 4), 0]
    base = sum(map(abs, first + second))
    full_rows = [F(1, 4)] * 16 + [1, 0]
    assert all(x*x + y*y == z*z for x, y, z in zip(top, next_line, full_rows))
    integral = (1 - small) * sum(map(abs, top)) + small * sum(full_rows)
    assert integral == F(337, 80) > base == F(335, 80)
    padded = base + sum(abs(x) for v in frame[2:] for x in v) / 1024
    assert integral - padded == F(29, 2560) > 0
    print("raw row integral gap", integral - base, "padded gap at least", integral - padded)


def quadratic():
    c, s = circle(7, 24, 25)
    C, S = circle(4, 3, 5)
    assert (C*C - S*S, 2*C*S) == (c, s)
    t = S / (1 + C)
    r = (1 + t*t) / (1 + t)
    w = c + s - 1
    lower = 2*C + 2*S*(1 - S)/C
    assert r == F(5, 6) and lower == 2 + r*w == F(11, 5) < 2 + w == F(56, 25)
    for A in (1, 1 + s):
        q = (A + c)*s*s - s*s*c + s*c*c
        assert q - A*s == s*(1 - s)*(1 + s - A)
    print("best equal-weight quadratic trace", lower, "full trace", 2 + w)


if __name__ == "__main__":
    endpoints()
    raw_integral()
    quadratic()
