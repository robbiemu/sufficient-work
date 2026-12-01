#!/usr/bin/env python3
"""Check a rank-ambiguous but direction-certified shared softmax network exactly."""

import itertools
import json
import math
from fractions import Fraction as F

from exact_tc_head_full_witness import READOUT, Row, build, evaluate, inner, interval, mean, subtract


def extended_rows(sign):
    weights, old = build(1, sign)
    # The new example uses another private input coordinate. Its q is zero.
    weights = tuple(tuple(row) + (F(31),) for row in weights)
    inputs = [tuple(r.x) + (F(0),) for r in old]
    inputs.append((F(1), F(0), F(0), F(0), F(0), F(1)))
    rows = []
    for x, label in zip(inputs, (0, 0, 0, 0, 1), strict=True):
        hidden = tuple(inner(row, x) for row in weights)
        assert min(hidden) >= F(3, 4)
        feature = inner(READOUT, hidden)
        odds = F(2) ** (feature - 7)
        prob = odds / (1 + odds)
        assert (prob > F(1, 2)) == bool(label) and prob != F(1, 2)
        residual = prob - label
        head = tuple(residual * v for v in (-feature, feature, -1, 1))
        body = tuple(residual * z for z in hidden) + tuple(residual * a * v for a in READOUT for v in x)
        rows.append(Row(x, hidden, feature, prob, head, body))
    return [rows[0], rows[1], rows[4]], rows[2:4]


def centered_dot(left, right):
    return inner(left[:4], right[:4]), inner(left[4:], right[4:])


def product(left, right):
    a, b = left
    c, d = right
    return (a * c, a * d + b * c, b * d)


def check_fixture():
    models = [extended_rows(sign) for sign in (1, -1)]
    scores_by_world = []
    centered_vectors = []
    for i, (pool, query) in enumerate(models):
        scores = [mean([g.score(v) for v in query]) for g in pool]
        scores_by_world.append(scores)
        assert scores[2] == (-F(368, 45), -F(46081, 360))
        assert interval(scores[2])[1] < 0 < min(interval(s)[0] for s in scores[:2])
        gap = subtract(scores[0], scores[1])
        assert (interval(gap)[0] > 0) if i == 0 else (interval(gap)[1] < 0)
        vectors = [r.head + r.body for r in pool]
        center = mean(vectors)
        centered_vectors.append([subtract(v, center) for v in vectors])

    # Every revealed coordinate except the antisymmetric A gradient is common.
    # The missing component has one dimension, hence both possible pair minima
    # occur among these two completions (also if extra ambient room is granted).
    incumbent = 0
    edges = set()
    for challenger in (1, 2):
        gaps = [subtract(world[incumbent], world[challenger]) for world in scores_by_world]
        if any(interval(gap)[1] < 0 for gap in gaps):
            edges.add((incumbent, challenger))
        else:
            assert all(interval(gap)[0] > 0 for gap in gaps)
    assert edges == {(0, 1)}
    matrices = [[[centered_dot(x, y) for y in vectors] for x in vectors]
                for vectors in centered_vectors]
    assert matrices[0] == matrices[1]
    gram = matrices[0]
    hh, dd, hd = gram[0][0], gram[1][1], gram[0][1]
    assert hh == (F(546130, 210681), F(47173411, 1123632))
    assert dd == (F(315880, 210681), F(27747691, 1123632))
    assert hd == (F(415300, 210681), F(66739499, 2247264))
    exchange = subtract(hh, hd)
    assert interval(exchange)[0] > 0 and interval(hd)[0] > 0
    assert subtract(hh, exchange) == hd

    # Positive coefficients prove the cosine exceeds 0.9 for every t >= 0.
    polynomial = [x - F(81, 100) * y for x, y in zip(product(hd, hd), product(hh, dd), strict=True)]
    assert min(polynomial) > 0
    return {"only_possible_exchange": "H to D", "certified_cosine_lower_bound": "9/10",
            "different_ranking_cosine": evaluate(hd) / math.sqrt(evaluate(hh) * evaluate(dd)),
            "positive_matching_numerator_bound": [str(q) for q in hd]}


def check_matching():
    # Check multiple simultaneous swaps. The unresolved graph comes from eight
    # consistent signed completions, and permits combinations absent in all eight.
    features = [tuple(map(F, v)) for v in
                [(4, 0, 1), (3, 1, 0), (2, -1, 1), (1, 1, -1), (0, -1, 0)]]
    heads = [F(5, 4), F(1), F(3, 4), F(1, 2), F(-3, 4)]
    worlds = list(itertools.product((-1, 1), repeat=3))
    checked = 0
    observed_ties = False
    maximum_exchanges = 0
    for k in (1, 2, 3, 4):
        reference = set(range(k))
        ranked = []
        for v in worlds:
            values = [h + inner(f, v) for h, f in zip(heads, features, strict=True)]
            observed_ties |= len(set(values)) < len(values)
            ranked.append(sorted(range(len(values)), key=lambda j: (-values[j], j)))
        edges = {(i, j) for i in reference for j in set(range(len(features))) - reference
                 if any(order.index(j) < order.index(i) for order in ranked)}
        # The feature Gram supplies full centered-update exposure values.
        negatives = mean(features)
        direction = subtract(mean([features[i] for i in sorted(reference)]), negatives)
        exposure = [inner(direction, f) for f in features]
        best = F(0)
        for size in range(1, min(k, len(features) - k) + 1):
            for left in itertools.combinations(sorted(reference), size):
                for right in itertools.permutations(sorted(set(range(len(features))) - reference), size):
                    if all(edge in edges for edge in zip(left, right, strict=True)):
                        best = max(best, sum(exposure[i] - exposure[j] for i, j in zip(left, right, strict=True)))
        for order in ranked:
            chosen = set(order[:k])
            lost, gained = sorted(reference - chosen), sorted(chosen - reference)
            maximum_exchanges = max(maximum_exchanges, len(lost))
            for permutation in itertools.permutations(gained):
                assert all(edge in edges for edge in zip(lost, permutation, strict=True))
            real_decline = (sum((exposure[i] for i in lost), F(0)) -
                            sum((exposure[j] for j in gained), F(0))) / k
            assert real_decline <= best / k
            actual_direction = subtract(mean([features[i] for i in sorted(chosen)]), negatives)
            assert inner(direction, actual_direction) == inner(direction, direction) - real_decline
            checked += 1
    assert observed_ties and maximum_exchanges >= 2
    return checked


if __name__ == "__main__":
    result = check_fixture()
    result["finite_matching_cases"] = check_matching()
    print(json.dumps(result, indent=2))
