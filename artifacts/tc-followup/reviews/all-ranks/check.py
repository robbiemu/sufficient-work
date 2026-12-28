"""Exact arithmetic examples for the width review. Uses the standard library."""

from fractions import Fraction as F


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def scale(a, factor):
    return tuple(factor * x for x in a)


def norm1(a):
    return sum(map(abs, a))


def matrix_product(a, b):
    cols = list(zip(*b, strict=True))
    return [tuple(dot(row, col) for col in cols) for row in a]


def transpose(matrix):
    return list(zip(*matrix, strict=True))


def squared_loss(matrix):
    return sum(norm1(row) - dot(row, row) for row in matrix)


def test_graph_frame():
    normal = scale((21, 28, 120), F(1, 125))
    frames = [scale((616, -12, -105), F(1, 625)),
              scale((-12, 609, -140), F(1, 625))]
    splits = [(F(220, 221), F(21, 221)), (F(399, 401), F(40, 401))]
    assert dot(normal, normal) == 1
    assert all(dot(v, v) == 1 and dot(v, normal) == 0 for v in frames)
    assert dot(*frames) == 0
    assert all(dot(pair, pair) == 1 for pair in splits)
    cols = [scale(v, coefficient)
            for v, pair in zip(frames, splits, strict=True) for coefficient in pair]
    pivots = [j for j, col in enumerate(cols) if norm1(col)**2 < 2 * dot(col, col)**2]
    assert pivots == [0, 2]
    assert cols[0][1] and cols[2][0]

    selected = [cols[j] for j in pivots]
    slopes = tuple(-x / normal[2] for x in normal[:2])
    assert slopes == (F(-7, 40), F(-7, 30))
    for j, (col, v) in enumerate(zip(selected, frames, strict=True)):
        assert dot(slopes, col[:2]) == col[2]
        pivot = abs(col[j])
        tail = norm1(col) - pivot
        assert 0 < abs(slopes[j]) <= tail / pivot < 1
        assert v[j]**2 * (1 + slopes[j]**2) >= 1
    entrywise = sum(map(norm1, cols))
    assert entrywise**2 < 8
    # cos(alpha)+sin(alpha) <= ||v||_1 since the tail 1-norm dominates its 2-norm.
    assert sum(map(norm1, frames)) <= entrywise
    print(f"wide graph: selected columns {pivots}, slopes {slopes[0]}, {slopes[1]}")
    print(f"wide graph: entrywise excess {entrywise - 2}, full caps would exceed it")


def test_wide_losses():
    d1, d2, spare = F(1, 2), F(2, 3), F(3, 4)
    zero = F(0)
    first = [[d1, zero, zero], [zero, d1, zero], [zero]*3, [zero]*3, [zero, zero, spare]]
    second = [[d2*F(3, 5), zero], [zero, d2*F(3, 5)], [d2*F(4, 5), zero],
              [zero, d2*F(4, 5)], [zero, zero]]

    # Each active row is embedded into a genuine wider input. The matching
    # private rotations undo those embeddings and add zero target columns.
    z1 = [[F(3, 5), zero, zero, F(4, 5)], [zero, 1, zero, zero], [zero, zero, 1, zero]]
    z2 = [[1, zero, zero], [zero, F(5, 13), F(12, 13)]]
    r1 = z1 + [[F(-4, 5), zero, zero, F(3, 5)]]
    r2 = z2 + [[zero, F(-12, 13), F(5, 13)]]
    assert all(any(col) for col in transpose(matrix_product(first, z1)))
    assert all(any(col) for col in transpose(matrix_product(second, z2)))
    left = [[1, zero, zero, zero, zero], [zero, F(44, 125), zero, F(117, 125), zero],
            [zero, zero, 1, zero, zero], [zero, F(117, 125), zero, F(-44, 125), zero],
            [zero, zero, zero, zero, 1]]
    for axes in (left, r1, r2):
        for i, row in enumerate(axes):
            assert all(dot(row, other) == (i == j) for j, other in enumerate(axes))

    def oriented(matrix, embedding, private):
        original = matrix_product(matrix, embedding)
        return matrix_product(matrix_product(left, original), transpose(private))

    t1 = oriented(first, z1, r1)
    t2 = oriented(second, z2, r2)
    assert all(row[-1] == 0 for row in t1 + t2)
    assert t2[1][1] == d2*F(24, 25) and t2[3][1] == d2*F(7, 25)
    n1 = 2*(d1 - d1*d1) + spare - spare*spare
    n2 = 2*(d2 - d2*d2)
    beta = F(2, 5)
    loss1, loss2 = squared_loss(t1), squared_loss(t2)
    b = (loss2 - n2) / d2
    assert b == beta + F(6, 25) == F(16, 25)
    assert (loss1 - n1) / d1 == F(36, 125)
    assert (loss1, loss2) == (F(1663, 2000), F(196, 225))
    coarse = n1 + 2*d1*beta
    sharp = n1 + (d1 + spare)*beta
    assert sharp - coarse == F(1, 10)
    print(f"unequal rank: deterministic losses {loss1}, {loss2} at b={b}")
    print(f"larger projected amplitude at second floor: {sharp} versus {coarse}")


if __name__ == "__main__":
    test_graph_frame()
    test_wide_losses()
