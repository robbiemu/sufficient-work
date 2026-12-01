#!/usr/bin/env python3
"""Exact independent checks for a top-k comparison with two fixed body Grams."""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def difference(left, right):
    return tuple(a - b for a, b in zip(left, right, strict=True))


def scale(multiplier, vector):
    return tuple(multiplier * value for value in vector)


def gram(rows):
    return tuple(tuple(dot(a, b) for b in rows) for a in rows)


def square_root(value):
    value = F(value)
    num, den = isqrt(value.numerator), isqrt(value.denominator)
    assert num * num == value.numerator and den * den == value.denominator
    return F(num, den)


def compare_with_all_scalar_completions():
    checked = 0
    tie_only = 0
    for body, validation, head in product(
        product((-1, 0, 1), repeat=3),
        product((-1, 0, 1), repeat=2),
        product((-1, 0, 1), repeat=3),
    ):
        body_gram = gram(tuple((b,) for b in body))
        val_gram = gram(tuple((v,) for v in validation))
        weights = (F(1, 3), F(2, 3))
        val_norm_squared = sum(
            weights[i] * val_gram[i][j] * weights[j]
            for i, j in product(range(2), repeat=2)
        )
        val_mean = dot(weights, validation)
        actual_scores = tuple(
            tuple(h + alignment * b * val_mean for h, b in zip(head, body, strict=True))
            for alignment in (1, -1)
        )
        for k, priority in product((1, 2), ((0, 1, 2), (2, 1, 0))):
            score_keys = lambda scores: lambda i: (-scores[i], priority.index(i))
            selected = set(sorted(range(3), key=score_keys(head))[:k])
            predicted_unique = predicted_fixed_tie = True
            for i, j in product(selected, set(range(3)) - selected):
                difference_norm_squared = (
                    body_gram[i][i] + body_gram[j][j] - 2 * body_gram[i][j]
                )
                radius = square_root(val_norm_squared * difference_norm_squared)
                minimum_gap = head[i] - head[j] - radius
                assert minimum_gap == min(scores[i] - scores[j] for scores in actual_scores)
                predicted_unique &= minimum_gap > 0
                predicted_fixed_tie &= minimum_gap > 0 or (
                    minimum_gap == 0 and priority.index(i) < priority.index(j)
                )
            unique = fixed_tie = True
            for scores in actual_scores:
                totals = [
                    (sum(scores[i] for i in members), set(members))
                    for members in combinations(range(3), k)
                ]
                best = max(value for value, _ in totals)
                unique &= [members for value, members in totals if value == best] == [selected]
                fixed_tie &= set(sorted(range(3), key=score_keys(scores))[:k]) == selected
            assert (predicted_unique, predicted_fixed_tie) == (unique, fixed_tie)
            tie_only += predicted_fixed_tie and not predicted_unique
            checked += 1
    return checked, tie_only


def reflect(row, reflector):
    magnitude_squared = dot(reflector, reflector)
    if magnitude_squared == 0:
        return row
    return difference(row, scale(F(2) * dot(row, reflector) / magnitude_squared, reflector))


def mean(rows):
    return tuple(sum(column) / F(len(rows)) for column in zip(*rows, strict=True))


def attain_endpoint_without_additional_dimensions():
    checks = 0
    for width in (2, 3, 5):
        unit = tuple(tuple(F(i == j) for i in range(width)) for j in range(width))
        zero = (F(0),) * width
        candidates = (tuple(F(c) for c in (3, 4) + (0,) * (width - 2)), zero) + unit
        target_direction = scale(5, unit[-1])
        val_rows = tuple(
            tuple(a + sign * b for a, b in zip(target_direction, direction, strict=True))
            for direction, sign in product(unit[:-1], (-1, 1))
        )
        # Both candidate and validation spans already fill the chosen ambient space.
        assert set(unit).issubset(candidates)
        assert mean(val_rows) == target_direction
        for direction in unit[:-1]:
            pos = tuple(a + b for a, b in zip(target_direction, direction, strict=True))
            neg = difference(target_direction, direction)
            assert pos in val_rows and neg in val_rows
            assert difference(pos, neg) == scale(2, direction)

        for sign in (-1, 1):
            desired = scale(sign, difference(candidates[0], candidates[1]))
            reflected = tuple(reflect(v, difference(target_direction, desired)) for v in val_rows)
            assert gram(reflected) == gram(val_rows)
            assert mean(reflected) == desired
            assert dot(difference(candidates[0], candidates[1]), mean(reflected)) == sign * 25
            checks += 1
    return checks


def normalization_fixture():
    head = ((2, 0), (1, 1))
    head_mean = (1, 0)
    body = (10, 0)
    head_scores = [dot(row, head_mean) for row in head]
    head_norm_sq = [dot(row, row) for row in head]
    assert F(head_scores[0] ** 2, head_norm_sq[0]) > F(head_scores[1] ** 2, head_norm_sq[1])
    full_norm_sq = [value + b ** 2 for value, b in zip(head_norm_sq, body, strict=True)]
    assert F(head_scores[0] ** 2, full_norm_sq[0]) < F(head_scores[1] ** 2, full_norm_sq[1])


def main():
    cases, weak_only = compare_with_all_scalar_completions()
    endpoints = attain_endpoint_without_additional_dimensions()
    normalization_fixture()
    print(f"{cases} exact rank-one completion rankings, {weak_only} fixed-tie-only certificates")
    print(f"{endpoints} full-rank ambient endpoint checks, 1 cosine normalization reversal")


if __name__ == "__main__":
    main()
