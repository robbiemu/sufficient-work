#!/usr/bin/env python3
"""Exact constructive checks for finite-rate scalar product distortion."""
from bisect import bisect_left
from fractions import Fraction as F
from itertools import product


def dot(left, right):
    return sum((a * b for a, b in zip(left, right)), F(0))


def uniform_grid(positive_levels, step=F(1)):
    return tuple(step * i for i in range(-positive_levels, positive_levels + 1))


def round_to_grid(value, grid, tie_rule):
    index = bisect_left(grid, value)
    if index == 0:
        return grid[0]
    if index == len(grid):
        return grid[-1]
    lower, upper = grid[index - 1:index + 1]
    lower_distance, upper_distance = value - lower, upper - value
    if lower_distance < upper_distance:
        return lower
    if upper_distance < lower_distance:
        return upper
    if tie_rule == "lower":
        return lower
    if tie_rule == "upper":
        return upper
    assert tie_rule == "even"
    lower_code_index = index - 1 - grid.index(0)
    return upper if lower_code_index % 2 else lower


def code_representatives(grid_a, grid_b, width):
    term_codes = {}
    for pair in product(grid_a, grid_b):
        term_codes.setdefault(pair[0] * pair[1], pair)
    totals = {F(0): ()}
    for _ in range(width):
        next_totals = {}
        for total, previous_pairs in totals.items():
            for term, pair in term_codes.items():
                next_totals.setdefault(total + term, previous_pairs + (pair,))
        totals = next_totals
    return totals


def nearest_output_codes(target, outputs):
    index = bisect_left(outputs, target)
    candidates = outputs[max(0, index - 1):min(index + 1, len(outputs))]
    distance = min(abs(target - output) for output in candidates)
    return tuple(output for output in candidates if abs(target - output) == distance)


def realize_product(target, selected_code, pairs, grid_b):
    left, right = (list(component) for component in zip(*pairs))
    position = next((i for i, value in enumerate(right) if value != 0), None)
    if position is None:
        assert selected_code == 0
        position = 0
        left[position] = F(0)
        right[position] = next(value for value in grid_b if value != 0)
    left[position] += (target - selected_code) / right[position]
    return left, right


def paired_targets(outputs, outside_step):
    yield outputs[0] - outside_step
    yield outputs[-1] + outside_step
    yield from outputs
    for lower, upper in zip(outputs, outputs[1:]):
        for quarter in (1, 2, 3):
            yield lower + F(quarter, 4) * (upper - lower)


def basis_rows_with_first_constraint(left, right, target):
    """Rows of T taking (target*e1, e1) to (left, right) in paired actions."""
    width = len(left)
    anchor = next(j for j, value in enumerate(right) if value)
    yield [value / target for value in left]
    for j in range(width):
        if j != anchor:
            row = [F(int(i == j)) for i in range(width)]
            row[anchor] = -right[j] / right[anchor]
            yield row


def nonsingular(rows):
    matrix = [list(row) for row in rows]
    for j in range(len(matrix)):
        pivot = next((i for i in range(j, len(matrix)) if matrix[i][j]), None)
        if pivot is None:
            return False
        matrix[pivot], matrix[j] = matrix[j], matrix[pivot]
        for i in range(j + 1, len(matrix)):
            factor = matrix[i][j] / matrix[j][j]
            matrix[i][j:] = [
                a - factor * b for a, b in zip(matrix[i][j:], matrix[j][j:])
            ]
    return True


def quantized_dot(left, right, grid_a, grid_b, tie_rule):
    return dot(
        [round_to_grid(a, grid_a, tie_rule) for a in left],
        [round_to_grid(b, grid_b, tie_rule) for b in right],
    )


def check_one_grid_pair(grid_a, grid_b, width, uniform_parameters=None):
    representatives = code_representatives(grid_a, grid_b, width)
    outputs = sorted(representatives)
    if width <= 3:
        terms = {a * b for a, b in product(grid_a, grid_b)}
        direct = {sum(summands, F(0)) for summands in product(terms, repeat=width)}
        assert set(representatives) == direct

    if uniform_parameters is not None:
        levels_a, levels_b, product_step = uniform_parameters
        gap = product_step * min(levels_a, levels_b)
        endpoint = product_step * width * levels_a * levels_b
        assert outputs[-2:] == [endpoint - gap, endpoint]
        assert max(b - a for a, b in zip(outputs, outputs[1:])) == gap
        target = endpoint - gap / 2
        assert min(abs(target - z) for z in outputs) ** 2 == (gap / 2) ** 2

    targets = set(paired_targets(outputs, max(map(abs, grid_a)) * max(map(abs, grid_b)) + 3))
    checked_witnesses = 0
    checked_ties = 0
    checked_gauges = 0
    for target in sorted(targets):
        exact_codes = nearest_output_codes(target, outputs)
        assert len(exact_codes) <= 2
        if len(exact_codes) == 2:
            checked_ties += 1
        for selected_code in exact_codes:
            left, right = realize_product(
                target, selected_code, representatives[selected_code], grid_b
            )
            assert dot(left, right) == target
            if target and checked_witnesses % 131 == 0:
                matrix = list(basis_rows_with_first_constraint(left, right, target))
                assert nonsingular(matrix)
                assert [dot(row, right) for row in matrix] == [1] + [0] * (width - 1)
                assert [target * value for value in matrix[0]] == left
                checked_gauges += 1
            for tie_rule in ("lower", "upper", "even"):
                quantized = quantized_dot(left, right, grid_a, grid_b, tie_rule)
                assert quantized in exact_codes
                assert (quantized - target) ** 2 == (selected_code - target) ** 2
            checked_witnesses += 1
    return len(targets), checked_witnesses, checked_ties, checked_gauges


def check_zero_orbits():
    grid_a = uniform_grid(3, F(2, 3))
    grid_b = uniform_grid(2, F(5, 7))
    for left, right in (
        ((F(0),), (F(9),)),
        ((F(-7),), (F(0),)),
        ((F(2), F(3), F(5)), (F(-9), F(6), F(0))),
    ):
        for scale in (F(1, 100), F(1, 141)):
            x = [scale * a for a in left]
            y = [b / scale for b in right]
            assert dot(x, y) == quantized_dot(x, y, grid_a, grid_b, "even") == 0


def check_copy_extension():
    grid_a = uniform_grid(3, F(2, 3))
    grid_b = uniform_grid(2, F(5, 7))
    row_scales = (F(-3, 2), F(1, 3), F(0), F(-4))
    column_scales = (F(0), F(2), F(-7, 3))
    for target in (F(-30), F(-1, 7), F(5, 21), F(4, 7), F(25, 7)):
        totals = code_representatives(grid_a, grid_b, 3)
        selected = nearest_output_codes(target, sorted(totals))[0]
        left, right = realize_product(target, selected, totals[selected], grid_b)
        quantized = quantized_dot(left, right, grid_a, grid_b, "even")
        squared_error = F(0)
        for row_scale, column_scale in product(row_scales, column_scales):
            if row_scale == 0 or column_scale == 0:
                continue
            approximation = quantized_dot(
                [row_scale * a for a in left],
                [column_scale * b for b in right],
                tuple(abs(row_scale) * a for a in grid_a),
                tuple(abs(column_scale) * b for b in grid_b),
                "even",
            )
            assert approximation == row_scale * column_scale * quantized
            squared_error += (approximation - row_scale * column_scale * target) ** 2
        gain = dot(row_scales, row_scales) * dot(column_scales, column_scales)
        assert squared_error == gain * (quantized - target) ** 2
    return 5


def check_absmax_pairs():
    comparisons = 0
    for levels, epsilon in product(range(1, 51), (F(0), F(1, 1000), F(1, 7), F(49, 100))):
        grid = uniform_grid(levels)
        left = (levels - F(2, 5), F(levels)) + ((1 + epsilon) / 3,) * 3
        u = F(1, 2) + F(1, 10 * levels)
        w = (1 - F(2, 5 * levels)) * u
        right_plus = (u, -w) + (F(levels),) * 3
        right_minus = (-u, w) + (F(levels),) * 3
        assert tuple(map(abs, right_plus)) == tuple(map(abs, right_minus))
        for sign, right in ((1, right_plus), (-1, right_minus)):
            assert max(map(abs, left)) == max(map(abs, right)) == levels
            assert dot(left, right) == levels * (1 + epsilon)
            quantized = quantized_dot(left, right, grid, grid, "even")
            neg_quantized = quantized_dot(left, [-b for b in right], grid, grid, "even")
            assert quantized == sign * levels
            assert neg_quantized == -quantized
            error = 2 * (dot(left, right) - quantized) ** 2
            assert error == 2 * levels ** 2 * (1 + epsilon - sign) ** 2
        comparisons += 1
    return comparisons



def check_diagonal_ternary():
    grid = uniform_grid(1)
    scalar_constructed = 0
    for p in (F(0), F(1, 8), F(1, 4), F(251, 1000), F(3, 8), F(1), F(2)):
        for sign in (-1, 1):
            a, b = F(3, 2), sign * p / F(3, 2)
            assert quantized_dot((F(1, 4),), (4 * a * b,), grid, grid, "even") == 0
            if p <= F(1, 4):
                assert quantized_dot((F(1, 2),), (2 * a * b,), grid, grid, "even") == 0
            else:
                attained_left = F(1, 4) + p
                scale = attained_left / a
                assert quantized_dot((a * scale,), (b / scale,), grid, grid, "even") == sign
            scalar_constructed += 1

    matched_pairs = 0
    for epsilon in (F(0), F(1, 1000), F(1, 7), F(49, 100)):
        left = (F(1),) * 9
        common = (F(1),) + ((1 - epsilon) / 4,) * 4
        for sign, expected, error in ((1, 2, 2 * epsilon ** 2),
                                      (-1, 1, 2 * (1 - epsilon) ** 2)):
            right = common + (sign * F(3, 8),) + (-sign * F(1, 8),) * 3
            choices = [(0, 1) if p > F(1, 4) else (-1, 0) if p < -F(1, 4)
                       else (0,) for p in right]
            possible = {sum(terms) for terms in product(*choices)}
            target = dot(left, right)
            assert target == 2 - epsilon
            assert min(possible, key=lambda z: abs(z - target)) == expected
            scale = (F(1),) * 5 + (F(3, 5) if sign > 0 else F(1),) + (F(1),) * 3
            x = [a * t for a, t in zip(left, scale)]
            y = [b / t for b, t in zip(right, scale)]
            assert dot(x, y) == target
            assert max(map(abs, x)) == max(map(abs, y)) == 1
            observed = quantized_dot(x, y, grid, grid, "even")
            assert observed == expected
            assert 2 * (observed - target) ** 2 == error
        matched_pairs += 1
    return scalar_constructed, matched_pairs


def main():
    uniform_pairs = ((1, 1), (1, 7), (2, 3), (3, 2), (3, 7), (7, 7), (8, 3))
    widths = (1, 2, 3, 5, 8)
    counts = [0, 0, 0, 0]
    for (levels_a, levels_b), width in product(uniform_pairs, widths):
        step_a, step_b = F(2, 3), F(5, 7)
        result = check_one_grid_pair(
            uniform_grid(levels_a, step_a), uniform_grid(levels_b, step_b), width,
            (levels_a, levels_b, step_a * step_b),
        )
        counts = [total + value for total, value in zip(counts, result)]

    irregular_pairs = (
        ((-5, -2, -1, 0, 1, 2, 5), (-7, -3, 0, 3, 7)),
        ((-7, -1, 0, 1, 7), (-5, -3, -2, 0, 2, 3, 5)),
        ((-13, 0, 13), (-5, -1, 0, 1, 5)),
        ((-5, 0, 1, 3), (-2, -1, 0, 4, 7)),
        ((0, 2, 3, 7), (-5, -3, -1, 0)),
    )
    for (grid_a, grid_b), width in product(irregular_pairs, widths):
        result = check_one_grid_pair(tuple(map(F, grid_a)), tuple(map(F, grid_b)), width)
        counts = [total + value for total, value in zip(counts, result)]

    check_zero_orbits()
    copies = check_copy_extension()
    absmax_comparisons = check_absmax_pairs()
    diagonal_terms, diagonal_pairs = check_diagonal_ternary()
    print(f"{len(uniform_pairs) * len(widths)} uniform and "
          f"{len(irregular_pairs) * len(widths)} nonuniform fixtures")
    print(f"{counts[0]} exact rational targets, {counts[1]} attaining constructions, "
          f"{counts[2]} output midpoint cases, {counts[3]} sampled invertible gauges")
    print(f"each construction checked under three coefficient tie rules, "
          f"{copies} signed-copy cases, {absmax_comparisons} matched absmax pairs")
    print(f"{diagonal_terms} ternary threshold fixtures, {diagonal_pairs} matched diagonal pairs")


if __name__ == "__main__":
    main()
