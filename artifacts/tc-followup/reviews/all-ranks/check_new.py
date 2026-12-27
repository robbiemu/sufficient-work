"""Exact examples for the separate endpoint and end-arc notes."""

from fractions import Fraction as F
from math import isqrt

from check import dot, matrix_product, norm1, scale, transpose


def gram(matrix):
    return matrix_product(transpose(matrix), matrix)


def determinant(matrix):
    return matrix[0][0]*matrix[1][1] - matrix[0][1]*matrix[1][0]


def rational_sqrt(a):
    a = F(a)
    root = F(isqrt(a.numerator), isqrt(a.denominator))
    assert root*root == a
    return root


def test_end_arcs():
    u = scale((24, 7), F(1, 25))
    w = scale((3, 4), F(1, 5))
    t = scale((99, 20), F(1, 101))
    assert all(dot(v, v) == 1 for v in (u, w, t))
    beta1, beta2, b = (sum(v) - 1 for v in (u, w, t))
    residual = (dot(u, t), u[1]*t[0] - u[0]*t[1])
    assert residual == (F(2516, 2525), F(213, 2525))
    assert b == F(18, 101) < beta1 == F(6, 25) < beta2 == F(2, 5)
    assert beta1 + beta2 == F(16, 25)
    g = sum(residual) - 1
    assert g == F(204, 2525) and beta2 + g == F(1214, 2525)
    print(f"flat unequal-angle end arcs: ({b}, {beta2 + g}) and ({beta2+b}, {g})")


def test_block_equality():
    commute = [scale(row, F(1, 4)) for row in ((1, 0), (0, 1), (-1, 0))]
    loose = [scale(row, F(1, 4)) for row in ((1, 0), (1, 1), (1, 0))]
    ma = gram([loose[0]])
    mb = gram([loose[1]])
    assert matrix_product(ma, mb) != matrix_product(mb, ma)
    assert sum(dot(v, v) for v in loose) == F(1, 4)
    assert sum(map(norm1, loose)) == 1
    assert F(3, 4)**2 * 2 > 1
    for v in commute:
        for w in commute:
            assert matrix_product(gram([v]), gram([w])) == matrix_product(gram([w]), gram([v]))
    first_gram = matrix_product(commute, transpose(commute))
    assert first_gram[2][0] != 0
    print("spectral blocks: one simultaneous private eigenbasis and one strict gap (2-sqrt(2))/4")


def squared_block_cost(matrix, axes):
    oriented = matrix_product(axes, matrix_product(matrix, transpose(axes)))
    largest = max(oriented[0][0], oriented[1][1])
    if not largest:
        return F(0)
    area = rational_sqrt(determinant(matrix))
    return (largest + abs(oriented[0][1]) + area)**2 / largest


def test_six_dimensional_endpoint():
    blocks = [[(4, 0), (0, 1)],
              [scale((9, 12), F(1, 5)), scale((-8, 6), F(1, 5))],
              [(1, 0), (0, 1)]]
    grams = [gram(block) for block in blocks]
    assert grams[1] == [scale((29, 12), F(1, 5)), scale((12, 36), F(1, 5))]
    assert matrix_product(grams[0], grams[1]) != matrix_product(grams[1], grams[0])
    total = [tuple(sum(m[i][j] for m in grams) for j in range(2)) for i in range(2)]
    assert total[0][0] + total[1][1] == 32
    assert determinant(total) == 204 == 16**2 - 4*13
    assert F(32, 64) == F(1, 2)
    assert 14**2 > 4*13  # both eigenvalues exceed 2, hence both angles < pi/4
    private_a = [(1, 0), (0, 1)]
    private_b = [scale((3, 4), F(1, 5)), scale((-4, 3), F(1, 5))]
    for axes in (private_a, private_b):
        assert all(dot(row, row) == 1 for row in axes) and dot(*axes) == 0
    a_costs = [squared_block_cost(m, private_a) for m in grams]
    b_costs = [squared_block_cost(m, private_b) for m in grams]
    assert a_costs == [25, F(169, 5), 4]
    assert b_costs == [F(109**2, 265), 25, 4]
    assert F(169, 5) < F(109**2, 265)
    # The sum of the three independent nuclear minima is (5+5+2)/8.
    assert F(12, 8) - F(1, 2) == 1
    assert F(169, 5) > 25
    print("joint rank six: candidate block-cost squares (25,169/5,4) and (11881/265,25,4)")
    print("at D2=1/2: first minimum (15+13*sqrt(5))/40, independent block lower bound 1")


def test_positive_budgets():
    assert 13**2 * 5 > 29**2  # the endpoint exceeds 11/10
    assert 2**2 * 13 < 9**2  # s1 < 5/8
    assert F(5, 2)**2 > 6 and F(3, 2)**2 > 2
    eta = F(5, 2) * F(1, 400)
    assert eta == F(1, 160) and eta / (F(1, 4) - eta) == F(1, 39)
    assert F(11, 10) - 2*F(5, 2)*F(5, 8)/39 > F(61, 60)
    k_upper = F(5, 2)*4*4*F(5, 2)*F(5, 8)
    assert k_upper == F(125, 2)
    assert F(11, 10) - k_upper/F(800) == F(327, 320)
    c, s = F(999999, 1000001), F(2000, 1000001)
    assert c*c + s*s == 1 and c > 4*s
    b = c+s-1
    save = (5 - abs(4*c+s) - abs(c-4*s))/8
    assert b == F(1998, 1000001) < F(1, 400)
    assert save == F(3005, 4000004)
    print("at D2<=201/400: D1>61/60 for deterministic axes")
    print("at D2<=401/800: D1>327/320 for conditional mixtures")
    print(f"explicit positive second excess {b}, first saving {save}")


if __name__ == "__main__":
    test_end_arcs()
    test_block_equality()
    test_six_dimensional_endpoint()
    test_positive_budgets()
