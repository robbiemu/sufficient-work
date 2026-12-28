"""Independent exact checks for pricing.md. No imports from the supplied replay."""
from collections import Counter
from fractions import Fraction as F
from itertools import product


def reduced(rows):
    matrix = [list(map(F, row)) for row in rows]
    pivots = []
    for j in range(len(matrix[0])):
        k = len(pivots)
        i = next((i for i in range(k, len(matrix)) if matrix[i][j]), None)
        if i is None:
            continue
        matrix[k], matrix[i] = matrix[i], matrix[k]
        pivot = [x / matrix[k][j] for x in matrix[k]]
        for i, row in enumerate(matrix):
            if i != k and row[j]:
                matrix[i] = [x - row[j]*y for x, y in zip(row, pivot)]
        matrix[k] = pivot
        pivots.append(j)
    return pivots, matrix


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def width_two():
    axes = [(1, 0), (0, 1)]
    words = [(0, 0), *axes, (-1, 0), (0, -1), (1, 1)]
    labels = list(product(axes, words))

    def cost(a, u, b, v):
        return (dot(u, v) - dot(a, b))**2 + dot(a, v) - 3*dot(u, b)

    ranks = []
    for base in [words[:2], words[-2:]]:
        left = dict(zip(axes, base))
        right = dict(zip(axes, reversed(base)))
        rows = [[cost(a, u, b, v) - cost(a, u, b, right[b])
                 - cost(a, left[a], b, v) + cost(a, left[a], b, right[b])
                 for b, v in labels] for a, u in labels]
        ranks.append(len(reduced(rows)[0]))
    assert ranks == [7, 7]
    print("width 2, two choices of bases, ranks", *ranks)


def five():
    means = tuple(F(x, 20) for x in (18, 12, 18, 19, 12))
    costs = {}
    for row in product((0, 1), repeat=5):
        costs[row] = tuple(
            sum((row[i]*row[j] - means[i]*means[j])**2 for i in (0, 1) for j in cols)
            for cols in ((2, 3), (4,)))
    laws, points = [], []
    for t in range(3):
        # One atom per twentieth, keeping repeated messages.
        law = Counter(tuple(map(int, (s >= 2, t <= s < 12+t, s >= 2,
                                      s >= 1, not t <= s < 8+t))) for s in range(20))
        assert tuple(sum(F(n*row[j], 20) for row, n in law.items())
                     for j in range(5)) == means
        point = tuple(sum(F(n, 20)*costs[row][j] for row, n in law.items())
                      for j in (0, 1))
        print("t", F(t, 20), "D2", point[1], "D1", point[0])
        laws.append(law)
        points.append(point)

    assert points == [(F(5517, 8000), F(1073, 2500)),
                      (F(5429, 8000), F(1083, 2500)),
                      (F(5397, 8000), F(1093, 2500))]
    for price, expected in [((0, 1), F(1073, 2500)), ((1, F(11, 4)), F(74797, 40000)),
                            ((1, 1), F(44473, 40000)), ((1, 0), F(5397, 8000))]:
        values = {row: dot(price, cost) for row, cost in costs.items()}
        assert sum(dot(price, p) == expected for p in points) == 1 + int(all(price))
        active = {row for law, point in zip(laws, points) if dot(price, point) == expected
                  for row in law}
        # On all active messages the bound must be tight. Try one more tight
        # constraint to complete a basis. This suffices for these four instances.
        assert len(reduced([(1, *row) for row in active])[0]) == 5
        for extra in sorted(values.keys() - active):
            pivots, mat = reduced([(1, *r, values[r]) for r in sorted(active | {extra})])
            if pivots != list(range(6)):
                continue
            coeff = tuple(r[-1] for r in mat[:6])
            if all(dot(coeff, (1, *r)) <= val for r, val in values.items()):
                break
        else:
            raise AssertionError("no valid certificate")
        assert dot(coeff, (1, *means)) == min(dot(price, p) for p in points) == expected
        print("C1,C2 prices", *price, "expected lower bound", expected,
              "verified 32 tuple inequalities, coefficients", *coeff)


def sharp_support():
    # U = {0,1,2,3}, fixed V1 = V2 = 1, targets 2 and 1.
    c1 = [(u-2)**2 for u in range(4)]
    c2 = [(u-1)**2 for u in range(4)]
    assert [c1[u] + c2[u] - 1 - 4*(u == 3) for u in range(4)] == [4, 0, 0, 0]
    w = (0, F(1, 3), F(1, 3), F(1, 3))
    assert dot(w, c1) == F(2, 3) and dot(w, c2) == F(5, 3)
    rays = []
    for i in range(3):
        v = tuple(int(j == i) for j in range(4))
        s = F(1, 1 - w[i])
        w = tuple(x + s*(y - x) for x, y in zip(v, w))
        assert min(w) >= 0 and sum(w) == 1 and not any(w[:i+1])
        rays.append(s)
    assert w == (0, 0, 0, 1) and rays == [1, F(3, 2), 2]
    print("sharp support h+2 = 3, ray parameters", *rays)


def many():
    p = [F(9, 10) + F(1, 2**(8+i)) for i in range(1, 65)]
    q = [F(33, 50) + F(j, 1000) for j in range(24)]
    assert all(a > b and 2*a*b > 1 for a, b in product(p, q))
    # Comparisons have sign of X - 2*b*Y after translation to the common crossing.
    # Each nontrivial sign pattern is seen with Y equal to either +1 or -1.
    patterns = {tuple(x - 2*b*y < 0 for b in q)
                for y in (-1, 1) for x in [-2, 2, *(y*(a+b) for a, b in zip(q, q[1:]))]}
    assert len(patterns) == 48
    assert all(sum(p[i] - F(9, 10) for i in range(j+1, 64)) < p[j] - F(9, 10)
               for j in range(64))
    print("64 unequal dyadic increments, 24 concurrent lines,", len(patterns), "patterns")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    width_two()
    five()
    sharp_support()
    many()
