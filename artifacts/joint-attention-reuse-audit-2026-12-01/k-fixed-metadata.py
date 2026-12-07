#!/usr/bin/env python3
"""Exact four-row K1b3 fixture for score-feature uncertainty.

Scores are q*k with q = sign*log(2). Use exp(s) = 2**(sign*k);
all arithmetic after that identity is rational. For nonzero q, retaining
sum(k**degree * v) is equivalent to the score feature sum(s**degree * v).
The constant feature is retained as the other value vector.
"""

from fractions import Fraction as Q
from itertools import combinations, product
import json


KEYS = (0, 1, 1, 2)
ROWS = range(len(KEYS))
TOLERANCE = Q(1, 20)


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), Q(0))


def observation(values, feature):
    # The same score multiset is supplied separately to both histories.
    return max(map(abs, values)), sum(values), dot(feature, values)


def null_vertices(feature):
    """Enumerate vertices of {v : sum v = sum f*v = 0, -1 <= v <= 1}.

    The two equations are independent. At a vertex two bound constraints
    can complete them to a rank-four system. Enumerate the free coordinates
    and invert the remaining two-by-two system exactly.
    """
    vertices = set()
    for i, j in combinations(ROWS, 2):
        if feature[i] == feature[j]:
            continue
        fixed = [r for r in ROWS if r not in (i, j)]
        for endpoints in product((Q(-1), Q(1)), repeat=2):
            v = [Q(0)] * len(KEYS)
            for r, endpoint in zip(fixed, endpoints):
                v[r] = endpoint
            sum_rhs = -sum(v)
            moment_rhs = -dot(feature, v)
            v[i] = (moment_rhs - feature[j] * sum_rhs) / (feature[i] - feature[j])
            v[j] = sum_rhs - v[i]
            if all(abs(x) <= 1 for x in v):
                assert observation(v, feature) == (1, 0, 0)
                vertices.add(tuple(v))
    return sorted(vertices)


def check(sign, degree):
    feature = [Q(k**degree) for k in KEYS]
    weight = [Q(2) ** (sign * k) for k in KEYS]
    normalizer = sum(weight)
    y = lambda v: dot(weight, v) / normalizer

    # Fit a+b*f exactly on key levels 1 and 2. Only the key-zero
    # association can contribute to the resulting numerator residual.
    b = (weight[3] - weight[1]) / (feature[3] - feature[1])
    a = weight[1] - b * feature[1]
    residual = [w - (a + b * f) for w, f in zip(weight, feature)]
    assert residual[1:] == [0, 0, 0]
    upper = sum(map(abs, residual)) / normalizer

    # The two histories below share scores, actual max norm 1 and both
    # value summaries. The triangle inequality forces one loss >= |y(v)|.
    values = (Q(1), Q(-1), Q(-1), Q(1)) if degree == 1 else (
        Q(1), Q(-2, 3), Q(-2, 3), Q(1, 3)
    )
    opposite = tuple(-v for v in values)
    assert observation(values, feature) == observation(opposite, feature) == (1, 0, 0)
    assert y(values) == -y(opposite)
    lower = abs(y(values))

    vertices = null_vertices(feature)
    enumerated = max(abs(y(v)) for v in vertices)
    assert upper == lower == enumerated

    # A reader that can locate the key-zero row and fetch its value can
    # add residual[0]*v[0]/Z. The coefficient identity makes this result
    # exact for arbitrary value vectors and arbitrary nonzero value scale.
    for i in ROWS:
        assert weight[i] == a + b * feature[i] + (residual[0] if i == 0 else 0)

    return {
        "query": {-1: "-log(2)", 0: "0", 1: "log(2)"}[sign],
        "degree_with_constant": degree,
        "unnormalized_weights": [str(w) for w in weight],
        "estimator_coefficients_before_division_by_Z": [str(a), str(b)],
        "Z": str(normalizer),
        "numerator_residual_at_key_zero": str(residual[0]),
        "opposite_witness_values": [str(v) for v in values],
        "output_of_witness": str(y(values)),
        "fixed_multiset_minimax": str(upper),
        "enumerated_null_vertices": len(vertices),
        "within_1_over_20_without_a_value_read": upper <= TOLERANCE,
    }


if __name__ == "__main__":
    cases = [check(sign, degree) for sign in (1, -1, 0) for degree in (1, 2)]
    assert [c["fixed_multiset_minimax"] for c in cases] == [
        "1/9", "1/27", "1/9", "5/27", "0", "0"
    ]
    print(json.dumps({"keys": KEYS, "cases": cases}, indent=2))
