"""Rational replays of shared factors with several extra output rows."""

from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, floor
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "hyperplane"))
from law import rounds

if not __debug__:
    raise RuntimeError("checks require assertions")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def identity(d):
    return [tuple(int(i == j) for j in range(d)) for i in range(d)]


def outputs(weight, columns):
    return [tuple(dot(row, v) for row in weight) for v in columns]


def scales(rows, scale):
    return [tuple(a * b for a, b in zip(row, scale, strict=True)) for row in rows]


def threshold(entries):
    cuts = sorted({F(0), F(1)} | set(map(abs, entries)))
    assert cuts[0] == 0 and cuts[-1] == 1
    for l, h in zip(cuts, cuts[1:]):
        yield l, h - l


def check(name, extra, columns, split, alpha, probs, samples):
    """The samples supply both transmitted factors. Decode all products."""
    k = len(alpha)
    base = identity(k) + extra
    X = scales(base, alpha)
    Y = scales(columns, [1 / a for a in alpha])
    T = outputs(base, columns)
    assert T == outputs(X, Y)
    assert sum(probs) == 1 and len(extra) == len(probs)
    bound = max(dot(y, y) + (t[k+i] / p)**2
                for y, t in zip(Y, T) for i, p in enumerate(probs))
    assert bound <= 1
    assert all(abs(a) <= p for row, p in zip(X[k:], probs) for a in row)
    assert all(abs(t) <= 1 for row in X + Y + T for t in row)
    cells = [(floor(t), ceil(t), t) for row in X + Y + T for t in row]
    means = [F(0)] * len(cells)
    losses = [F(0), F(0)]
    total = F(0)
    count = 0
    for w, U, V in samples(extra, Y, alpha, probs):
        assert type(w) is F and w > 0
        total += w
        count += 1
        assert len(U) == len(X) and len(V) == len(Y)
        Z = outputs(U, V)
        flat = [v for row in U + V + Z for v in row]
        for i, ((lo, hi, _), v) in enumerate(zip(cells, flat, strict=True)):
            assert type(v) is int and lo <= v <= hi
            means[i] += w * v
        for j, (t, z) in enumerate(zip(T, Z)):
            losses[int(j >= split)] += w * sum((a - b)**2 for a, b in zip(t, z))
    assert total == 1 and means == [c[-1] for c in cells]
    assert losses == [sum(abs(v) - v*v for t in block for v in t)
                      for block in (T[:split], T[split:])]
    print(name, "charges", 2*k*(len(X) + len(Y)), "bits, draws", count,
          "max squared test", bound, "losses", *losses)
    return tuple(losses)


def sampler(extra, Y, alpha, probs):
    """Use the checked one-row sampler on small examples with rational masses."""
    k = len(alpha)
    for j, p in enumerate(probs):
        center = tuple(a*x/p for a, x in zip(alpha, extra[j]))
        for u, V, weight in rounds(center, Y):
            assert set(weight.v) == {1}
            for point, mass in threshold(alpha):
                pivots = [tuple(bit * int(point < a) for bit in row)
                          for row, a in zip(identity(k), alpha)]
                tail = [u if i == j else (0,)*k for i in range(len(extra))]
                yield p * weight.v[1] * mass, pivots + tail, list(V)


def small():
    extra = [(1, 1), (1, -1)]
    H = identity(2) + extra
    Y0 = scales(H, [F(1, 5)]*2)
    assert F(6, 25) < F(1, 4)
    t = outputs(H, Y0)[2]
    assert [v for v in product(range(2), repeat=2)
            if all(floor(s) <= dot(row, v) <= ceil(s) for row, s in zip(H, t))
            ] == [(0, 0)]
    half = [F(1, 2)]*2
    assert check("cross", extra, Y0, 2, half, half, sampler) == (F(24, 25), F(28, 25))

    extra = [(F(3, 4), F(-1, 2)), (F(1, 4), F(1, 8))]
    Y0 = [(F(7, 10), 0), (F(1, 10), F(3, 20)),
          (0, F(7, 10)), (F(1, 10), F(-1, 5))]
    T = outputs(identity(2) + extra, Y0)
    assert T[0][2] == F(21, 40) > F(1, 2)
    assert T[1][2] == T[3][3] == 0
    norms = [sum(dot(t, t) for t in block) for block in (T[:2], T[2:])]
    assert norms == [F(4253, 5120), F(897, 1280)] and max(norms) < 1
    assert min(dot(T[i], T[i]) for i in (0, 2)) > F(1, 4)
    price = check("unequal", extra, Y0, 2, [F(1)]*2, [F(3, 4), F(1, 4)], sampler)
    assert price == (F(4419, 5120), F(1167, 1280))


def edge_sampler(extra, Y, alpha, probs):
    """Equal scale and a common threshold suffice for the incidence columns."""
    k = len(alpha)
    assert len(set(alpha + probs)) == 1
    for j, p in enumerate(probs):
        tail = [x if i == j else (0,)*k for i, x in enumerate(extra)]
        for point, w in threshold(v for y in Y for v in y):
            V = [tuple(int(v > point) - int(v < -point) for v in y) for y in Y]
            for on, mass in [(1, p), (0, 1 - p)]:
                pivots = scales(identity(k), [on]*k)
                yield p * w * mass, pivots + tail, V


def duplicate():
    edges = list(combinations(range(5), 2))
    D = [tuple(int(i == j) - int(i == l) for j, l in edges) for i in range(5)]
    assert all(dot(x, y) == 5*int(i == j) - 1
               for i, x in enumerate(D) for j, y in enumerate(D))
    d = 2
    a, b = F(1, 2*d), F(1, 128*d*d)
    assert a*a + 5*b*b < F(1, d*d) and F(10*d, 10*d*d) == F(1, d)
    assert a*a > 25*d*b*b and b/20 == F(1, 10240)
    k = 14*d
    extra = [tuple(-int(10*d + 4*i <= j < 10*d + 4*i + 4) for j in range(k))
             for i in range(d)]
    first, second = [], []
    for h in range(10*d):
        group, e = divmod(h, 10)
        top = identity(10*d)[h]
        bottom = tuple(b*D[i][e]*int(group == g) for g in range(d) for i in range(4))
        first.append(tuple(a*x for x in top) + bottom)
        second.append(tuple(F(h+1, 10*d*d)*x for x in top) + (0,)*(4*d))
    T = outputs(identity(k) + extra, first + second)
    assert all(t[k+g] == b*D[4][j % 10]*int(g == j//10)
               for j, t in enumerate(T[:10*d]) for g in range(d))
    price = check("two copies", extra, first + second, 10*d, [F(1, d)]*k,
                  [F(1, d)]*d, edge_sampler)
    assert price == (F(125435, 32768), F(553, 160))


if __name__ == "__main__":
    small()
    duplicate()
