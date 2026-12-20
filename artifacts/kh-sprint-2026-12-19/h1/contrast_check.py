"""Exact small signed-permutation and rotation checks for contrast.md."""

from fractions import Fraction as F
from itertools import product


def rotate(u, w, s, t, b):
    def sign(j):
        return (-1) ** ((t & j).bit_count() % 2)

    c = F(4, 5)
    h = F(3, 5)
    p = range(len(u))
    x = [c * u[i] + b * h * sign(i ^ s) * w[i ^ s] for i in p]
    y = [c * w[i] - b * h * sign(i) * u[i ^ s] for i in p]
    return x, y


def norm2(v):
    return sum(x * x for x in v)


def moment(u, w, s, t):
    return 2 * sum(
        u[j ^ s] * w[j] * (-1) ** ((j & t).bit_count() % 2) for j in range(len(u))
    )


def check(blocks):
    g = len(blocks[0][0])
    e = sum(norm2(u) + norm2(w) for u, w in blocks)
    z = sum(norm2(u) - norm2(w) for u, w in blocks)
    e2 = 0
    for s, t in product(range(g), repeat=2):
        v = sum(moment(u, w, s, t) for u, w in blocks)
        e2 += v * v
        assert abs(v) <= e
        for b in [-1, 1]:
            after = [rotate(u, w, s, t, b) for u, w in blocks]
            assert e == sum(norm2(u) + norm2(w) for u, w in after)
            zn = sum(norm2(u) - norm2(w) for u, w in after)
            assert zn == F(7, 25) * z + b * F(24, 25) * v
            assert e + zn == 2 * sum(norm2(u) for u, w in after)
    assert e2 <= e * e * g
    if len(blocks) == 1:
        u, w = blocks[0]
        assert e2 == 4 * norm2(u) * norm2(w) * g
    return F(e2, g * g * e * e) if e else 0


def pair(v):
    return (v[:2], v[2:])


data = list(product([-1, 0, 1], repeat=4))
for raw in data:
    check([pair(raw)])
for raw, other in product(data, repeat=2):
    check([pair(raw), pair(other)])
assert check([([1, 0], [1, 0])] * 3) == F(1, 2)
assert check([([1, 0, 0, 0], [1, 0, 0, 0])] * 2) == F(1, 4)
print(
    "rotation, signed-permutation variance and rescaling passed on",
    len(data) + len(data) ** 2 + 2,
    "instances",
)
