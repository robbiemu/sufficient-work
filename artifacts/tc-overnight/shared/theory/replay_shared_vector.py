#!/usr/bin/env python3
"""Exact checks for the finite-vector Gram and principal-angle examples."""

from fractions import Fraction as F
from itertools import combinations
import json


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def scale(a, x):
    return tuple(a * v for v in x)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def basis(n, i):
    return tuple(F(j == i) for j in range(n))


def loss(x, y):
    assert len(x) == len(y)
    return sum((a-b)**2 for u, v in zip(x, y) for a, b in zip(u, v))


def triangle():
    # Store (x, sqrt(3)*y) as (x,y).  Compute the lifted horizontal vertices.
    def inner(u, v):
        return u[0]*v[0] + 3*u[1]*v[1]

    half = F(1, 2)
    rays = ((F(1), F(0)), (half, half), (half, -half))
    vertices = [(x*x - 3*y*y, 2*x*y) for x, y in rays]
    assert all(inner(p, p) == 1 for p in rays + tuple(vertices))
    normals = [add(p, q) for p, q in combinations(vertices, 2)]
    assert all(inner(n, n) == 1 for n in normals)
    assert all(sorted(inner(n, p) for n in normals) == [-1, half, half]
               for p in vertices)
    assert tuple(dot((F(2, 3), F(1, 6), F(1, 6)), col)
                 for col in zip(*vertices)) == (half, 0)

    # At each endpoint of the admissible angular sector, check the best
    # edge and the two coefficients of the cost C - sqrt(R).
    cases = [
        ((F(1), F(0)), F(0), F(1, 4), F(7, 16), F(45, 256)),
        ((F(11, 13), F(4, 13)), F(1, 13), F(23, 52), F(81, 208), F(6525, 208**2)),
        ((half, half), F(1, 4), half, F(3, 8), F(9, 64)),
    ]
    for p, budget, projection, constant, radical in cases:
        assert inner(p, p) == 1
        assert (1-max(inner(p, v) for v in vertices))/2 == budget
        x = max(inner(scale(half, p), n) for n in normals)
        assert x == projection == (p[0]+3*p[1])/4
        assert (1-half*x)/2 == constant
        assert (1-half**2)*(1-x*x)/4 == radical
        assert (constant**2 > radical) == (budget < F(1, 4))
    # Direct nearest-ray witness at budget zero. For r = sqrt(5)-2,
    # r^2 + 4r = 1. Thus cos(2t) : sin(2t) = (1-r^2) : 2r = 2 : 1.
    assert 2**2 < 5 < 3**2
    assert (5+4+4*(-2), -4+4) == (1, 0)
    # 3/4 cos^2(t) + 3/16 (sin(t)+cos(t))^2
    constant, cosine, sine = F(3, 8)+F(3, 16), F(3, 8), F(3, 16)
    assert 1-constant == cases[0][3]
    assert cosine == 2*sine and cosine**2+sine**2 == cases[0][4]
    return {"zero_budget": "(7 - 3 sqrt(5))/16",
            "budget_1/13": "(81 - 15 sqrt(29))/208", "budget_1/4": 0,
            "third_column_zero_budget": 0}


def metric_boundary():
    z = ((F(1, 2), F(0)), (F(3, 10), F(4, 5)))
    y = [(2*x, v) for x, v in z]
    assert all(dot(u, u) == 1 for u in y)
    assert dot(*y) == F(3, 5)
    assert 1-dot(*y)**2 == F(4, 5)**2
    # Both target and decoder below carry a common omitted 1/sqrt(10).
    w = ((F(3), F(-1)), (F(1), F(3)))
    assert dot(*w) == 0 and all(dot(u, u) == 10 for u in w)
    assert [[dot(v, u) for u in y] for v in w] == [[3, 1], [1, 3]]
    assert loss(w, [scale(3, u) for u in y])/10 == F(1, 5)
    second_input = (w[1][0]/2, w[1][1])
    factor_scale = dot(second_input, z[1])/dot(z[1], z[1])
    assert factor_scale == F(255, 73) != 3
    return {"output_cost": "1/5", "second_scale_times_sqrt10": 3,
            "factor_projection_times_sqrt10": str(factor_scale)}


def simplex(k):
    m, n = k-1, k+1
    edges = list(combinations(range(n), 2))
    assert len(edges) == k*(k+1)//2
    assert len(edges)-1 >= k
    x, y = (1, -1) + (0,)*m, (m, m) + (-2,)*m
    rest = [add(basis(n, i), scale(-1, basis(n, n-1))) for i in range(2, n-1)]
    assert dot(x, y) == 0 and dot(x, x) == 2 and dot(y, y) == 2*m*n

    def apply(v, edge_weight):
        result = [F(0)]*n
        for i, j in edges:
            d = edge_weight(i, j)*(v[i]-v[j])
            result[i] += d
            result[j] -= d
        return tuple(result)

    for v in [x, y] + rest:
        assert apply(v, lambda i, j: F(1, n)) == v
    # Check the eigen-identities as affine functions of a via two evaluations.
    for a in (F(0), F(1)):
        def weight(i, j):
            if j == 1:
                return 0
            return a if i < 2 else (1-2*a)/m
        assert apply(x, weight) == scale(m*a, x)
        assert apply(y, weight) == scale(n*a, y)
        assert all(apply(v, weight) == v for v in rest)

    # Coefficients in Q[sqrt(m*n)] for the attaining a and two row norms.
    def square(pair):
        p, q = pair
        return p*p + m*n*q*q, 2*p*q

    a = F(1, 2*k), F(1, 2*k*k)
    assert m*n < k*k and F(1, k) <= F(1, 2)
    cost = (0, 0)
    for j in (m, n):
        norm = F(j, 2*k), F(1, 2*k)
        assert square(norm) == scale(j, a)
        cost = add(cost, square((1-norm[0], -norm[1])))
    assert cost == (1, -F(1, k))


def principal_planes():
    e = [basis(4, i) for i in range(4)]
    half = [(F(40, 41), F(9, 41)), (F(12, 13), F(5, 13))]
    assert all(c*c+s*s == 1 for c, s in half)
    whole = [(c*c-s*s, 2*c*s) for c, s in half]

    def unit(i, j, pair):
        c, s = pair
        return add(scale(c, e[i]), scale(s, e[j]))

    w = [unit(i, i+2, angle) for i, angle in enumerate(half)]
    z = [unit(i, i+2, angle) for i, angle in enumerate(whole)]
    assert dot(*w) == dot(*z) == 0
    assert 1 > whole[0][0] > whole[1][0] > 0
    budget = 2*(F(1, 41)+F(1, 13))
    assert loss(w, e[:2]) == loss(w, z) == budget
    for (c, _), (v, _) in zip(half, whole):
        assert (4*c)**2 == 8+8*v  # exact dual radical at multiplier one
    assert sum(4-4*c for c, _ in half) == 2*budget
    endpoint = loss(e[:2], z)
    assert endpoint == 2*sum(1-c for c, _ in whole)
    assert 4-endpoint > 0 and (4-endpoint)**2 > 8  # below repetition floor

    middle = unit(0, 3, half[1])
    tilted = unit(0, 3, whole[1])
    assert loss([middle, e[2], e[1]], [e[0], e[2], (0,)*4]) == F(15, 13)
    assert loss([middle, e[1]], [tilted, e[1]]) == F(2, 13)
    assert [[dot(u, v) for v in [tilted, e[1]]] for u in [e[0], e[2]]] == [
        [whole[1][0], 0], [0, 0]]
    return {"midpoint_both_tasks": str(budget), "endpoint": str(endpoint),
            "unequal_rank_losses": ["15/13", "2/13"]}


def sorted_failure():
    # Two levels 2 and 1 on both sides give M=5, N=4.
    def radical_squared(sin_squared):
        return 4*(25-9*sin_squared)
    assert radical_squared(F(3, 4)) == 73
    assert radical_squared(F(1, 4)) == 91
    assert radical_squared(1) == 8**2
    # 12 - sqrt(91) < 20 - 2 sqrt(73) iff 137 < 16 sqrt(91).
    assert 4*73-8**2-91 == 137 and 137**2 < 16**2*91
    return {"sorted": "20 - 2 sqrt(73)", "swapped": "12 - sqrt(91)"}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for dimension in range(2, 17):
        simplex(dimension)
    print(json.dumps({"triangle": triangle(), "metric": metric_boundary(),
                      "simplex_dimensions": [2, 16], "planes": principal_planes(),
                      "sorted_failure": sorted_failure()}, indent=2))
