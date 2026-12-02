"""Compare the Lean KV replays with independently computed, exact Fraction results."""

from argparse import ArgumentParser
from difflib import unified_diff
from fractions import Fraction
from itertools import combinations, product
from math import isqrt, prod
import sys
from typing import NamedTuple


class Page(NamedTuple):
    weights: tuple[Fraction, ...]
    value_ratio: Fraction

    @property
    def centroid_mass(self):
        return len(self.weights)

    @property
    def gain(self):
        return sum(self.weights) - self.centroid_mass

    @property
    def margin(self):
        return self.centroid_mass * ((min(self.weights) + max(self.weights)) / 2 - 1)

    @property
    def distortion(self):
        lo, hi = min(self.weights), max(self.weights)
        return self.centroid_mass * self.value_ratio * (hi - lo) / (hi + lo + 2)


def exact_page(half_rows, high, value_ratio):
    high = Fraction(high)
    return Page((high,) * half_rows + (1 / high,) * half_rows, Fraction(value_ratio))


def show(xs):
    return ",".join(map(str, xs))


def boolean(value):
    return str(value).lower()


def exact_sqrt(value):
    value = Fraction(value)
    root = Fraction(isqrt(value.numerator), isqrt(value.denominator))
    assert root * root == value
    return root


def recompute(pages, opened):
    closed = [page for name, page in pages.items() if name not in opened]
    mass = 1 + sum(sum(page.weights) if name in opened else page.centroid_mass
                   for name, page in pages.items())
    return mass, sum(page.margin for page in closed), sum(page.distortion for page in closed)


def aggregate(state):
    z, m, d = map(Fraction, state)
    return 2 * (m / (z + m) + d / z)


def vertex_profits(weights, prices, budget):
    # A fractional knapsack vertex has at most one coordinate strictly between 0 and 1.
    for mask in product((False, True), repeat=len(weights)):
        paid = sum(price for use, price in zip(mask, prices) if use)
        if paid <= budget:
            profit = sum(w for use, w in zip(mask, weights) if use)
            yield profit
            for use, w, price in zip(mask, weights, prices):
                if not use:
                    yield profit + w * min(1, Fraction(budget - paid, price))


def fractional_floor(pages, prices, budget):
    saved = tuple(max(vertex_profits([getattr(page, field) for page in pages.values()],
                                     prices, budget))
                  for field in ("gain", "margin", "distortion"))
    z, m, d = recompute(pages, "")
    g_saved, m_saved, d_saved = saved
    return saved, aggregate((z + g_saved, m - m_saved, d - d_saved))


def refinekv_replay():
    pages = {"A": exact_page(1, 1, 1), "B": exact_page(4, 2, 1)}
    for label, opened, update_ops in (("initial", "", 0), ("short-open", "A", 4),
                                      ("all-open", "AB", 4)):
        state = recompute(pages, opened)
        z, m, d = state
        yield f"unequal/{label} Z={z} M={m} D={d} bound={aggregate(state)} update-ops={update_ops} bound-ops=5"
    (g, m, d), floor = fractional_floor(pages, [2, 8], 2)
    yield f"unequal/row-budget gain-saved={g} margin-saved={m} distortion-saved={d} floor={floor}"
    # The one-page count floor is attained by a whole-page set on this fixture.
    count_floor = min(aggregate(recompute(pages, opened)) for opened in pages)
    _, unit_floor = fractional_floor(pages, [1, 1], 1)
    yield f"unequal/count-budget count-floor={count_floor} unit-price-floor={unit_floor}"
    # All three coefficients attain their maxima on B. On this fixture the smallest
    # full recomputation over whole-page sets independently gives every count floor.
    floors = [min(aggregate(recompute(pages, opened)) for opened in combinations(pages, k))
              for k in range(len(pages) + 1)]
    comparisons = 3  # One comparison in each two-element coefficient sort.
    yield f"unequal/all-counts floors={show(floors)} sort-comparisons={comparisons}"
    yield (f"unequal/floor-threshold reject-1/20={boolean(Fraction(1, 20) < floor)} "
           f"reject-equality={boolean(Fraction(173, 299) < floor)}")
    short_bound = aggregate(recompute(pages, "A"))
    all_bound = aggregate(recompute(pages, "AB"))
    yield (f"unequal/certificate-threshold pass-at-340/429={boolean(short_bound <= Fraction(340, 429))} "
           f"pass-at-1/20={boolean(short_bound <= Fraction(1, 20))} "
           f"all-exact-pass-at-zero={boolean(all_bound <= 0)}")
    pages = {"A": exact_page(1, 3, 0), "B": exact_page(1, 2, 1), "C": exact_page(1, 3, 0)}
    z, m, _ = recompute(pages, "")

    def order(inputs):
        return show(sorted(inputs, key=lambda p: pages[p].margin / (z + m)
                           + pages[p].distortion / z, reverse=True))

    yield f"rank/initial multiplier={(z + m) / z} order={order('ABC')} rank-ops=8"
    yield f"rank/tie-reversed-input order={order('CBA')} rank-ops=8"
    z, m, _ = recompute(pages, "A")
    yield f"rank/after-A multiplier={(z + m) / z} order={order('BC')} rank-ops=6"

    rows = {"A": exact_page(2, 2, 0), "B": exact_page(1, 2, Fraction(5, 8)),
            "C": exact_page(2, 2, 0)}

    def scaled_risks(opened):
        z, m, _ = recompute(rows, opened)
        return show((z + m) * (rows[p].margin / (z + m) + rows[p].distortion / z)
                    for p in "BC")

    yield f"rank/row-scores pages=B,C initial={scaled_risks('')} after-A={scaled_risks('A')}"


def parity_replay():
    for degree in range(7):
        bits = degree + 1
        # Enumerate actual sign vectors independently of Lean's grouped binomial rows.
        cube = list(product((-1, 1), repeat=bits))
        rows = [((sum(signs) + bits) // 2, sum(signs), prod(signs))
                for signs in cube] * (128 // len(cube))
        levels = [sum(j == level for j, _, _ in rows) for level in range(bits + 1)]
        moments = [sum(key**d * value for _, key, value in rows) for d in range(bits)]
        opposite = [sum(key**d * -value for _, key, value in rows) for d in range(bits)]
        weights = [Fraction(2)**j for j, _, _ in rows]
        mass = sum(weights)
        numerator = sum(w * value for w, (_, _, value) in zip(weights, rows))
        yield (f"parity/r={degree} rows={len(rows)} levels={show(levels)} "
               f"moments={show(moments)} negated-moments={show(opposite)} "
               f"mass={mass} numerator={numerator} output={numerator / mass} "
               f"negated-output={-numerator / mass}")


def gram(radii, values, candidate):
    displacements = [tuple(x - y for x, y in zip(value, candidate)) for value in values]
    columns = list(zip(*displacements))
    return tuple(tuple(sum(w * x * y for w, x, y in zip(radii, left, right))
                       for right in columns) for left in columns)


def defect(estimate, factor, shift):
    return tuple(tuple(shift * (i == j) - estimate[i][j] -
                       sum(a*b for a, b in zip(left, right))
                       for j, right in enumerate(factor)) for i, left in enumerate(factor))


def witness_pass(true_gram, estimate, factor, shift, allowance, row_cap):
    symmetric = estimate == tuple(zip(*estimate))
    entry_error = max(abs(a - b) for true_row, approx_row in zip(true_gram, estimate)
                      for a, b in zip(true_row, approx_row))
    largest_row = max(sum(map(abs, row)) for row in defect(estimate, factor, shift))
    return symmetric and entry_error <= allowance and largest_row <= row_cap


def show_matrix(matrix):
    return "/".join(show(row) for row in matrix)


def spectral_replay():
    radii, values = (Fraction(1), Fraction(1, 2)), ((1, 1), (1, -1))
    true_gram = gram(radii, values, (0, 0))
    estimate = ((Fraction(7, 4), Fraction(3, 4)), (Fraction(3, 4), Fraction(3, 2)))
    factor = ((Fraction(1), Fraction(0)), (Fraction(-1, 2), Fraction(1)))
    shift, allowance, row_cap = Fraction(3), Fraction(1, 4), Fraction(1, 2)
    spectral_bound = shift + row_cap + len(estimate) * allowance
    yield (f"spectral/base R={sum(radii)} gram={show_matrix(true_gram)} "
           f"defect={show_matrix(defect(estimate, factor, shift))} spectral-cap={spectral_bound}")
    yield (f"spectral/enclosure exact-boundary={boolean(witness_pass(true_gram, estimate, factor, shift, allowance, row_cap))} "
           f"smaller-entry-cap={boolean(witness_pass(true_gram, estimate, factor, shift, allowance/2, row_cap))} "
           f"smaller-row-cap={boolean(witness_pass(true_gram, estimate, factor, shift, allowance, row_cap/2))}")
    changed = gram(radii, values, (1, 0))
    yield (f"spectral/changed-candidate gram={show_matrix(changed)} "
           f"stale-enclosure={boolean(witness_pass(changed, estimate, factor, shift, allowance, row_cap))}")
    zero = gram((0, 0), values, (0, 0))
    yield (f"spectral/zero-radii gram={show_matrix(zero)} "
           f"enclosure={boolean(witness_pass(zero, zero, zero, 0, 0, 0))}")

    radii = (1, Fraction(9, 16))
    values = ((Fraction(3, 4), 0), (0, 1))
    true_gram = gram(radii, values, (0, 0))
    triangle = sum(r * exact_sqrt(sum(x*x for x in row)) for r, row in zip(radii, values))
    shift = Fraction(9, 16)
    estimate = ((shift, 0), (0, shift))
    zero = ((0, 0), (0, 0))

    def selected(matrix):
        if witness_pass(true_gram, matrix, zero, shift, 0, 0):
            return min(triangle, exact_sqrt(sum(radii) * shift))
        return triangle

    yield f"spectral/guard triangle={triangle} accepted-key={selected(estimate)} rejected-key={selected(zero)}"


def joint_replay():
    weights, midpoints, values, x = (2, 1), (1, 1), (1, -1), 0
    original, refined = (Fraction(1, 2), 0), (Fraction(1, 2), -1)

    def row_caps(represented):
        return [w * abs(v - p) for w, v, p in zip(weights, values, represented)]

    def total(represented):
        represented_cap = abs(sum(m * (p - x) for m, p in zip(midpoints, represented)))
        key_cap = sum(abs(w-m) * abs(p-x) for w, m, p in zip(weights, midpoints, represented))
        return represented_cap + key_cap + sum(row_caps(represented))

    before, after = row_caps(original), row_caps(refined)
    cached = sum(before[:1] + after[1:])
    yield f"joint/replace before={sum(before)} old-B={before[1]} new-B={after[1]} cached={cached} recomputed={sum(after)}"
    denominator = sum(weights) * max(map(abs, values))
    normalized_error = abs(sum(Fraction(w, sum(weights)) * v for w, v in zip(weights, values)) - x)
    normalized_error /= max(map(abs, values))
    before_bound, after_bound = total(original) / denominator, total(refined) / denominator
    yield (f"joint/guard before-bound={before_bound} after-bound={after_bound} normalized-error={normalized_error} "
           f"before-pass-at-2/3={boolean(before_bound <= Fraction(2, 3))} "
           f"after-pass-at-2/3={boolean(after_bound <= Fraction(2, 3))} "
           f"after-pass-at-1/2={boolean(after_bound <= Fraction(1, 2))}")

    values, upper, lower = (1, -1, 1, -1), (2, 1, 2, 1), (1, 1, 1, 1)
    center = Fraction(3, 2)
    mean = Fraction(sum(values), len(values))
    operator = exact_sqrt(sum((v - mean)**2 for v in values))
    distances = [max(abs(center - lo), abs(hi - center)) for lo, hi in zip(lower, upper)]
    endpoint_norm = exact_sqrt(sum(d*d for d in distances))
    interval = abs(mean) * sum(upper) + operator * endpoint_norm
    rowwise = sum(w * abs(v) for w, v in zip(upper, values))
    dense = Fraction(sum(w*v for w, v in zip(upper, values)), sum(upper))
    denominator = sum(upper) * max(map(abs, values))
    passed = min(interval, rowwise) <= Fraction(1, 3) * denominator
    yield (f"joint/centered-page operator={operator} endpoint-norm={endpoint_norm} "
           f"interval-cap={interval} rowwise-cap={rowwise} dense-output={dense} guard-at-1/3={boolean(passed)}")


def attention_replay():
    yield from parity_replay()
    yield from spectral_replay()
    yield from joint_replay()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("target", choices=("refinekv", "attention"))
    parser.add_argument("--check", action="store_true", help="compare the Lean output on stdin")
    args = parser.parse_args()
    expected = list(refinekv_replay() if args.target == "refinekv" else attention_replay())
    if args.check:
        actual = sys.stdin.read().splitlines()
        if actual != expected:
            print("\n".join(unified_diff(expected, actual, "Python", "Lean", lineterm="")),
                  file=sys.stderr)
            sys.exit(1)
        print(f"All {len(expected)} {args.target} lines agree with the independent Fraction replay.")
    else:
        print("\n".join(expected))
