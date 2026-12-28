"""Finite replays for the paid-axis proofs. Run with Python 3.11 -B."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import ceil, gcd

from antipodal import antipodal_bound, gap_menu
from menu import distance, exact_price, grid_menu, two_entry_price


def covers(period, phi, y, x, axes):
    """Inspect every breakpoint and every intervening open cell of a menu."""
    endpoints = {F(0)}
    for a in axes:
        endpoints.update(t % period for t in (a - y, a + y, a - phi - x, a - phi + x))
    ends = sorted(endpoints) + [F(period)]
    probes = ends + [(p + q) / 2 for p, q in zip(ends, ends[1:])]
    return all(
        any(distance(z, a, period) <= y and distance(z + phi, a, period) <= x
            for a in axes)
        for z in probes
    )


def direct_two_entry_cover(period, phi, y, x):
    """Sweep all ordering cells for the second axis, without a translation grid."""
    bounds = (-y, y, -phi - x, -phi + x)
    stops = sorted({F((u - v) % period) for u, v in product(bounds, repeat=2)})
    stops.append(F(period))
    probes = stops + [(p + q) / 2 for p, q in zip(stops, stops[1:])]
    return any(covers(period, phi, y, x, (0, t)) for t in probes)


def orthogonal_dimension(size):
    return size * (size - 1) // 2


def exact_rank(columns):
    """Integer column elimination, dividing by the gcd to keep entries small."""
    basis = {}
    for vector in columns:
        row = vector.copy()
        for pivot, pivot_row in sorted(basis.items()):
            if row[pivot]:
                a, b = row[pivot], pivot_row[pivot]
                row = [b * x - a * y for x, y in zip(row, pivot_row)]
        if any(row):
            pivot = next(j for j, x in enumerate(row) if x)
            divisor = gcd(*row)
            basis[pivot] = [x // divisor for x in row]
    return len(basis)


def orbit_rank(amplitudes, widths):
    """Form the derivative on every canonical skew generator of all three factors."""
    rank_a = len(amplitudes)
    matrices = []
    for task, width in enumerate(widths):
        matrix = [[0] * width for _ in range(rank_a)]
        active = 0
        for row, pair in enumerate(amplitudes):
            if pair[task]:
                matrix[row][active] = pair[task]
                active += 1
        matrices.append(matrix)

    columns = []
    for p, q in combinations(range(rank_a), 2):
        col = []
        for matrix in matrices:
            for i, row in enumerate(matrix):
                if i == p:
                    col.extend(matrix[q])
                elif i == q:
                    col.extend(-x for x in matrix[p])
                else:
                    col.extend(0 for _ in row)
        columns.append(col)
    for task, width in enumerate(widths):
        for p, q in combinations(range(width), 2):
            col = []
            for t, matrix in enumerate(matrices):
                for row in matrix:
                    output = [0] * len(row)
                    if t == task:
                        output[p], output[q] = row[q], -row[p]
                    col.extend(output)
            columns.append(col)
    return exact_rank(columns)


def check_orbits():
    # An integer amplitude is twice the matrix entry. Scaling the full derivative
    # by two preserves its rank and keeps all matrix singular values in range.
    points = tuple(product(range(3), repeat=2))
    count = 0
    for rank_a in range(4):
        for amplitudes in combinations_with_replacement(points, rank_a):
            ranks = [sum(pair[t] > 0 for pair in amplitudes) for t in range(2)]
            common = orthogonal_dimension(rank_a) - sum(
                orthogonal_dimension(n) for n in Counter(amplitudes).values()
            )
            for extra in ((0, 1), (2, 0)):
                widths = [max(1, q + e) for q, e in zip(ranks, extra)]
                private = sum(orthogonal_dimension(n) - orthogonal_dimension(n - q)
                              for n, q in zip(widths, ranks))
                assert orbit_rank(amplitudes, widths) == common + private
                count += 1
    aligned = ((2, 2), (2, 2), (1, 1), (1, 1))
    crossed = ((2, 2), (2, 1), (1, 2), (1, 1))
    assert orbit_rank(aligned, (4, 4)) == 16
    assert orbit_rank(crossed, (4, 4)) == 18
    print("Exact skew-derivative ranks matched in", count, "small orbit cases")
    print("Joint lists with identical separate spectra gave ranks 16 and 18")


def check_two_entries():
    period = F(4)
    checked = 0
    decisions = 0
    for phi_step in range(17):
        phi = F(phi_step, 8)
        for y_step in range(8, 17):
            y = F(y_step, 8)
            x, axes = two_entry_price(period, phi, y)
            grid_x, grid_axes = exact_price(2, period, phi, y)
            assert grid_x == x
            assert covers(period, phi, y, x, axes)
            assert covers(period, phi, y, grid_x, grid_axes)
            # The continuous separation sweep checks the exact optimum and one
            # strictly smaller radius. It uses the original two inequalities.
            assert direct_two_entry_cover(period, phi, y, x)
            assert not direct_two_entry_cover(period, phi, y, x - F(1, 48))
            checked += 1
            decisions += 2
    assert two_entry_price(period, 0, F(7, 8)) is None
    assert exact_price(2, period, 0, F(7, 8)) is None
    print("Closed prices and rational-cover optima matched for", checked, "two-entry budgets")
    print("Direct circular endpoint and spacing sweeps confirmed", decisions, "decisions")


def check_tilings():
    checked = 0
    for entries in (1, 2, 4, 8):
        period = 2 * entries
        phi = F(entries)
        for tick in range(4, 4 * entries + 1):
            y = F(tick, 4)
            x = phi + 1 - y
            axes = grid_menu(entries, period, phi, y, x)
            assert (axes is not None) == ((2 * y).denominator == 1)
            if axes is not None:
                assert covers(period, phi, y, x, axes)
            checked += 1
    assert grid_menu(3, 6, 3, F(3, 2), F(5, 2)) is None
    print("Antipodal length-bound decisions matched at", checked, "prices with M = 1, 2, 4, 8")
    print("The three-entry six-cell grid failed at y = 3/2, x = 5/2, h = 1")


def has_start_matching(entries, y, x):
    """Pair the 2M labeled starts of the one-short-gap construction directly."""
    count = 2 * entries
    length = x + y - entries
    separation = entries + y - x
    starts = [(j * length) % count for j in range(count)]

    @lru_cache(maxsize=None)
    def match(left):
        if not left:
            return True
        p = (left & -left).bit_length() - 1
        rest = left ^ (1 << p)
        for q in range(p + 1, count):
            if rest & (1 << q) and (starts[q] - starts[p]) % count in (
                    separation, count - separation):
                if match(rest ^ (1 << q)):
                    return True
        return False

    return match((1 << count) - 1)


def check_off_grid_bound():
    matching_cases = 0
    grid_cases = 0
    for entries in (2, 4, 8):
        count = 2 * entries
        for whole in range(2, count):
            fractions = {F(1, 4), F(1, 2), F(3, 4)}
            if whole < count - 1:
                fractions.add(F(whole, count - 1))
            for f in sorted(fractions):
                y = (whole + f) / 2
                x, axes = antipodal_bound(entries, count, y)
                assert has_start_matching(entries, y, x) == (axes is not None)
                if axes is not None:
                    assert len(axes) == entries and covers(count, entries, y, x, axes)
                if entries <= 4:
                    grid_axes = grid_menu(entries, count, entries, y, x)
                    assert (grid_axes is not None) == (axes is not None)
                    grid_cases += 1
                if entries == 2:
                    assert x == two_entry_price(count, entries, y)[0]
                matching_cases += 1
    x, bad = antipodal_bound(8, 16, F(32, 15))
    assert bad is None and x == F(104, 15)
    print("Off-grid arithmetic equality criteria matched", matching_cases, "explicit pairing searches")
    print("Continuum-cover grid decisions matched at", grid_cases, "off-grid first bounds")
    print("At the tie M = 8, y = 32/15, the bound x = 104/15 is strict")


def check_gap_solver():
    count = 0
    for entries in (2, 3, 4):
        radii = [F(j, 4) for j in range(4, 4 * entries + 1)]
        for y, x in product(radii, repeat=2):
            axes = gap_menu(entries, 2 * entries, y, x)
            grid = grid_menu(entries, 2 * entries, entries, y, x)
            assert (grid is None) == (axes is None)
            if axes is not None:
                assert covers(2 * entries, entries, y, x, axes)
            count += 1
    # In the units with L, phi and y integral, these are the immediately
    # preceding candidates with reduced denominator at most 2M = 16.
    for y, unit, predecessor, optimum in (
        (F(7, 4), F(1, 4), F(415, 56), F(89, 12)),
        (F(32, 15), F(1, 15), F(1679, 240), F(7)),
    ):
        for d in range(1, 17):
            numerator = ceil(optimum * d / unit) - 1
            assert unit * F(numerator, d) <= predecessor
        assert gap_menu(8, 16, y, predecessor) is None
        axes = gap_menu(8, 16, y, optimum)
        assert axes is not None and covers(16, 8, y, optimum, axes)
    print("Ordered-start decisions matched unrestricted grid covers at", count, "prices")
    print("Eight-entry predecessor prices 415/56 and 1679/240 were infeasible")


def check_examples():
    for entries, period, phi, y, expected in (
        (2, 4, 2, F(5, 4), F(2)),
        (2, 4, 2, F(7, 4), F(17, 12)),
        (2, 4, 2, F(19, 10), F(41, 30)),
        (2, 4, 2, F(2), F(1)),
        (4, 8, 2, F(2), F(2)),
        (4, 8, F(7, 2), F(9, 4), F(3)),
        (4, 8, F(15, 4), F(11, 4), F(5, 2)),
        (8, 16, 8, F(7, 4), F(89, 12)),
        (8, 16, 8, F(32, 15), F(7)),
    ):
        x, axes = exact_price(entries, period, phi, y)
        assert x == expected and covers(period, phi, y, x, axes)
        print(f"M = {entries}, L = {period}, phi = {phi}, y = {y} gave x = {x}, "
              f"axes = {', '.join(map(str, axes))}")


if __name__ == "__main__":
    check_orbits()
    check_two_entries()
    check_tilings()
    check_off_grid_bound()
    check_gap_solver()
    check_examples()
