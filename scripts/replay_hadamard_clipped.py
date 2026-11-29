#!/usr/bin/env python3
"""Check exact conditional expectations for fixed clipped Hadamard loss."""

from fractions import Fraction
from itertools import product
from random import Random


def character(row, column):
    return -1 if (row & column).bit_count() % 2 else 1


def scalar_error(value, step, levels):
    code = max(-levels, min(levels, round(Fraction(value) / step)))
    return (value - code * step) ** 2


def conditional_errors(row, step, levels):
    limits = [0]
    for value in row:
        limits.append(limits[-1] + abs(value))
    tables = [{} for _ in limits]
    tables[-1] = {
        value: scalar_error(value, step, levels)
        for value in range(-limits[-1], limits[-1] + 1)
    }
    for column in range(len(row) - 1, -1, -1):
        coordinate = row[column]
        remaining = tables[column + 1]
        tables[column] = {
            value: (remaining[value + coordinate] + remaining[value - coordinate]) / 2
            for value in range(-limits[column], limits[column] + 1)
        }
    return tables


def select_signs(rows, steps, levels):
    width = len(rows[0])
    tables = [conditional_errors(row, step, levels) for row, step in zip(rows, steps)]
    partial = [[0] * width for _ in rows]
    signs = []
    for column in range(width):
        additions = [
            [character(output, column) * row[column] for output in range(width)]
            for row in rows
        ]
        total = {
            sign: sum(
                table[column + 1][prefix + sign * shift]
                for table, prefixes, shifts in zip(tables, partial, additions)
                for prefix, shift in zip(prefixes, shifts)
            )
            for sign in (1, -1)
        }
        chosen = 1 if total[1] <= total[-1] else -1
        signs.append(chosen)
        partial = [
            [prefix + chosen * shift for prefix, shift in zip(prefixes, shifts)]
            for prefixes, shifts in zip(partial, additions)
        ]
    return tuple(signs)


def loss(rows, steps, levels, signs):
    width = len(signs)
    return sum(
        scalar_error(
            sum(character(output, column) * sign * row[column] for column, sign in enumerate(signs)),
            step,
            levels,
        )
        for row, step in zip(rows, steps)
        for output in range(width)
    ) / width


def evaluate(rows, steps, levels):
    signs = select_signs(rows, steps, levels)
    achieved = loss(rows, steps, levels, signs)
    exhaustive = [
        loss(rows, steps, levels, random_signs)
        for random_signs in product((-1, 1), repeat=len(rows[0]))
    ]
    average = sum(exhaustive) / len(exhaustive)
    assert achieved <= average
    return signs, achieved, average, min(exhaustive)


def main():
    sample = [(4, 5, -2, -3, 7, 1, 5, -2)]
    signs, achieved, average, optimum = evaluate(sample, [Fraction(7, 3)], 7)
    assert (achieved, average, optimum) == (Fraction(91, 72), Fraction(6475, 1152), Fraction(35, 72))
    print(f"Signs {signs}. Selected loss {achieved}, uniform sign mean {average}, minimum {optimum}.")
    rng = Random(107)
    strict = 0
    for width in (2, 4, 8):
        for _ in range(20):
            rows = [tuple(rng.randint(-5, 5) for _ in range(width)) for _ in range(3)]
            steps = [Fraction(rng.randint(1, 7), rng.randint(1, 4)) for _ in rows]
            _, achieved, average, _ = evaluate(rows, steps, levels=3)
            strict += achieved < average
    print(f"Checked 60 exact fixtures. The selected loss was strictly below the random mean on {strict}.")


if __name__ == "__main__":
    main()
