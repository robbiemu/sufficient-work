"""Exact fixtures for gaps.py. Run with the repository's pinned Python, -B."""

from fractions import Fraction as F
from itertools import product
import json
import math
import random

import gaps


class FractionSource:
    """Return successive digits of an independently specified rational U in [0,1)."""

    def __init__(self, value):
        self.num = value.numerator
        self.den = value.denominator

    def getrandbits(self, bits):
        word, self.num = divmod(self.num << bits, self.den)
        return word


class Script:
    """One dyadic cell strictly inside each desired geometric outcome."""

    def __init__(self, words):
        self.words = list(words)
        self.issued = 0

    def getrandbits(self, bits):
        assert bits == 64
        word = self.words[self.issued]
        self.issued += 1
        return word


def expect(exc, operation, *args):
    try:
        operation(*args)
    except exc:
        return
    raise AssertionError(f"expected {exc.__name__}")


def test_powers_and_inverse():
    powers = inversions = 0
    for denominator in (2, 3, 5, 7, 11):
        for numerator in range(1, denominator):
            q = F(numerator, denominator)
            meter = gaps._Meter()
            survival = gaps._Survival(numerator, denominator, meter)
            for bits in (3, 8, 17, 64):
                for r in (0, 1, 2, 3, 7, 13, 32, 65, 103):
                    lower, upper = survival.power(r, bits)
                    exact = q**r * (1 << bits)
                    assert 0 <= lower <= exact <= upper <= 1 << bits
                    assert upper - lower <= max(0, 3 * r - 2)
                    powers += 1
            for rows in range(1, 14):
                outcomes = []
                for g in range(rows + 1):
                    upper = q**g
                    lower = q**(g + 1) if g < rows else F(0)
                    middle = (upper + lower) / 2
                    ent = gaps._Entropy(FractionSource(middle).getrandbits, meter)
                    assert gaps._gap(rows, survival, ent, 2048) == g
                    outcomes.append(upper - lower)
                    inversions += 1
                assert sum(outcomes) == 1
    return {"directed_powers": powers, "exact_gap_outcomes": inversions}


def plan_pattern(remaining, hits, q):
    """Direct ordered Bernoulli law supplies interior points and exact masses."""
    words = []
    probability = F(1)
    cursor = 0
    while cursor < len(remaining):
        next_hit = next((j for j in range(cursor, len(remaining)) if remaining[j] in hits),
                        len(remaining))
        g = next_hit - cursor
        high = q**g
        low = q**(g + 1) if next_hit < len(remaining) else F(0)
        center = (low + high) / 2
        word = (center.numerator << 64) // center.denominator
        assert low < F(word, 1 << 64) < F(word + 1, 1 << 64) < high
        words.append(word)
        probability *= high - low
        cursor = next_hit + 1
    return words, probability


def test_two_band_joint_law():
    rows = tuple(range(17, 22))
    mass = F(0)
    count = 0
    for labels in product(range(3), repeat=len(rows)):
        first = {row for row, label in zip(rows, labels) if label == 0}
        second = {row for row, label in zip(rows, labels) if label == 1}
        remaining = [row for row in rows if row not in first]
        words1, prob1 = plan_pattern(rows, first, F(3, 4))
        words2, prob2 = plan_pattern(remaining, second, F(2, 3))
        source = Script(words1 + words2)
        t = gaps.GapTape(horizon=22, bit_source=source)
        assert t.advance(17, 22, F(1, 4)) == sorted(first)
        assert t.advance(17, 22, F(1, 8)) == []
        assert t.advance(17, 22, F(1, 2)) == sorted(second)
        assert source.issued == len(source.words)
        probability = F(1, 4)**(len(first) + len(second)) * F(1, 2)**(len(rows) - len(first) - len(second))
        assert prob1 * prob2 == probability
        mass += probability
        count += 1
    assert mass == 1
    return {"joint_patterns": count, "sum_of_exact_probabilities": str(mass)}



def test_conditional_handles():
    region = [1, 2, 3]
    first_words, _ = plan_pattern(region, {1}, F(3, 4))
    second_words, _ = plan_pattern([2, 3], {3}, F(2, 3))
    high = 1 << 64
    first = 0x644DA9B715C47B3D
    second = 0xAD167945912FE007
    outside0 = 0x8193C167159C7BBC
    survivor = 0x123456789ABCDEF1
    outside4 = 0x539BED17CF184F2B
    source = Script(first_words + second_words + [first, second, outside0, survivor, outside4])
    t = gaps.GapTape(horizon=5, bit_source=source)
    assert t.advance(1, 4, F(1, 4)) == [1]
    assert t.advance(1, 4, F(1, 2)) == [3]
    one = F(1)
    expected = {
        0: (F(0), one, outside0),
        1: (F(0), F(1, 4), first),
        2: (F(1, 2), F(1, 2), survivor),
        3: (F(1, 4), F(1, 4), second),
        4: (F(0), one, outside4),
    }
    def affine(row):
        a, span, word = expected[row]
        return a + span*F(word,high), a + span*F(word+1,high)
    assert t.interval(1, 64) == affine(1)
    assert t.interval(3, 64) == affine(3)
    prepaid = t.receipt()
    complete = t.complete(5)
    for row in range(5):
        assert complete.interval(row, 64) == affine(row)
        lo, hi = affine(row)
        assert float(lo) == float(hi) == complete[row]
    assert source.issued == len(source.words) and t.receipt() == prepaid
    # Transfer a partly purchased physical block to the checker without rebilling.
    t = gaps.GapTape(8, horizon=4)
    assert t.advance(1, 3, 1) == [1, 2]
    prior = {1: t.interval(1, 5), 2: t.interval(2, 7)}
    prepaid = t.receipt()
    assert prepaid["mark_bits"] == 12 and prepaid["unused_reservoir_bits"] == 52
    complete = t.complete(4)
    for row in prior:
        lo, hi = complete.interval(row, 100)
        assert prior[row][0] <= lo <= hi <= prior[row][1]
    bill = complete.receipt()
    assert bill["opening_reservoir_bits"] == 52
    assert 52 + bill["random_bits"] == bill["mark_bits"] + bill["unused_reservoir_bits"]
    assert t.receipt() == prepaid
    # An extremely small positive rate purchases exactly one outward grid tick.
    t = gaps.GapTape(horizon=4, bit_source=lambda b: (1 << b) - 1)
    assert t.advance(1, 2, F(1, 1 << 500)) == [1]
    assert t.interval(1, 0) == (0, F(1, 1 << 64))
    assert t.mark(1) == math.ldexp(1., -64)
    assert not resolve(t, 1, F(1, 1 << 500))
    # Rounded equality can hide a true continuous miss.
    t = gaps.GapTape(horizon=1, bit_source=FractionSource(F(1, 2) + F(1, 1 << 60)))
    assert t.advance(0, 1, 1) == [0]
    assert t.mark(0) == 0.5
    assert not resolve(t, 0, F(1, 2))
    return {"independent_affine_mark_checks": 5, "rounded_equality_continuous_miss": True,
            "checker_opening_reservoir_fixture_bits": 52}


def test_rounding():
    checked = 0
    rng = random.Random(411)
    for shift in range(1300):
        small = (0, 1, 3, 5, (1 << 52) - 1, (1 << 52) + 1, (1 << 53) - 1)
        cases = [rng.getrandbits(shift), 1 << shift]
        cases.extend(num for num in small if num <= 1 << shift)
        for numerator in cases:
            exact = F(numerator, 1 << shift)
            assert gaps._nearest_binary64(numerator, shift) == float(exact)
            checked += 1
    assert gaps._nearest_binary64(1, 1075) == 0
    assert gaps._nearest_binary64(3, 1075) == math.ldexp(1., -1073)
    assert gaps._nearest_binary64((1 << 53) - 1, 1075) == math.ldexp(1., -1022)
    for exponent in (-1022, -100, -1):
        scale = 53 - exponent
        for odd in (1, 3, 5):
            n = (1 << 53) + odd
            assert gaps._nearest_binary64(n, scale) == float(F(n, 1 << scale))
            checked += 1
    return {"exact_binary64_checks": checked}


def test_endpoint_guards():
    ones = lambda bits: (1 << bits) - 1
    zero = lambda bits: 0
    for src, expected in ((zero, 0.), (ones, 1.)):
        t = gaps.GapTape(horizon=2, bit_source=src)
        assert t.advance(1, 2, 1) == [1]
        assert t.mark(1) == expected
        lo, hi = t.interval(1, 16)
        assert float(lo) == float(hi) == expected
    # The lower endpoint of every finite prefix equals the true gap boundary.
    t = gaps.GapTape(horizon=2, precision_limit=80, bit_source=FractionSource(F(1, 2)))
    expect(gaps.PrecisionLimit, t.advance, 1, 2, F(1, 2))
    r = t.receipt()
    assert r["requires_dense"] and r["precision_exits"] == 1
    assert r["gap_bits"] == 80
    assert r["random_bits"] == r["gap_bits"] + r["unused_reservoir_bits"]
    expect(RuntimeError, t.advance, 1, 2, 1)
    # Midpoint between binary64 1/2 and its successor, with zero tail.
    t = gaps.GapTape(horizon=1, precision_limit=80,
                     bit_source=FractionSource(F(1, 2) + F(1, 1 << 54)))
    assert t.advance(0, 1, 1) == [0]
    expect(gaps.PrecisionLimit, t.mark, 0)
    assert t.receipt()["requires_dense"]
    # A partial band spent random bits and installed one address before exit.
    source = Script([(1 << 64) - 1, 1 << 63])
    t = gaps.GapTape(horizon=2, precision_limit=64, bit_source=source)
    expect(gaps.PrecisionLimit, t.advance, 0, 2, F(1, 2))
    assert t.receipt()["proposals"] == 1 and t.receipt()["gap_bits"] == 128
    expect(RuntimeError, t.complete, 2)
    # Failure from an invalid external source also seals a partly visited band.
    bad = iter([(1 << 64) - 1, -1])
    t = gaps.GapTape(horizon=2, bit_source=lambda _: next(bad))
    expect(gaps.EntropyError, t.advance, 0, 2, F(1, 2))
    assert t.receipt()["requires_dense"] and t.receipt()["entropy_failures"] == 1
    assert t.receipt()["proposals"] == 1 and t.receipt()["entropy_calls"] == 2
    expect(RuntimeError, t.complete, 2)
    return {"null_endpoint_and_guard_cases": 5, "failed_source_partial_band_cases": 1}


def resolve(view, row, threshold):
    """Direct rational threshold comparisons, independent of gap inversion."""
    bits = 24
    while True:
        lo, hi = view.interval(row, bits)
        if hi <= threshold:
            return True
        if lo > threshold:
            return False
        bits += 24


def grid_cut(q, p):
    den = 1 << p
    return F(-(-(q.numerator << p) // q.denominator), den)


def test_adaptive_completion():
    all_masks = all_rows = 0
    for seed in range(12):
        t = gaps.GapTape(seed, horizon=101)
        regions = [(17, 28), (1, 10), (50, 82), (90, 100)]
        seen = {r: set() for r in regions}
        bought = []
        band_views = []
        head_views = []
        last = {r: F(0) for r in regions}
        for j in range(4):
            for k, region in enumerate(regions):
                # Every cut is predictable from information bought earlier.
                ordinary = F(3 + j * 9 + k, 64)
                if bought and j and sum(bought[-3:]) > 1:
                    ordinary = F(1, 10) if k % 2 else min(F(1), 2 * ordinary)
                cutoff = grid_cut(ordinary, 64)
                new = t.advance(*region, ordinary)
                assert new == sorted(set(new)) and not (set(new) & seen[region])
                band_views.append((region, last[region], max(last[region], cutoff), new))
                seen[region].update(new)
                last[region] = max(last[region], cutoff)
                for row in new:
                    x = t.mark(row)
                    assert t.mark(row) == x
                    bought.append(x)
                for h in range(4):
                    def per_row(row, h=h, j=j, stop=last[region]):
                        return stop * F(1 + (row * 7 + h * 11 + j * 5) % 31, 32)
                    hits = {row for row in seen[region] if resolve(t, row, per_row(row))}
                    head_views.append((region, per_row, hits))
        paid = t.receipt()
        assert paid["random_bits"] == paid["gap_bits"] + paid["mark_bits"] + paid["unused_reservoir_bits"]
        full = t.complete(101)
        assert t.complete(101) is full and len(full) == 101
        for region, old, new, fresh in band_views:
            remaining = [i for i in range(*region)
                         if not resolve(full, i, old) and resolve(full, i, new)]
            assert remaining == fresh
        for region, per_row, hits in head_views:
            assert hits == {i for i in range(*region) if resolve(full, i, per_row(i))}
        for i, r in enumerate(full):
            lo, hi = full.interval(i, 140)
            assert float(lo) == float(hi) == r
        assert t.receipt() == paid
        bill = full.receipt()
        assert bill["opening_reservoir_bits"] + bill["random_bits"] == bill["mark_bits"] + bill["unused_reservoir_bits"]
        expect(RuntimeError, t.advance, 1, 10, F(1))
        all_masks += len(head_views)
        all_rows += len(full)
    return {"matched_four_head_region_levels": all_masks, "completed_rows": all_rows}


def test_cutoffs_index_and_scale():
    full = lambda bits: (1 << bits) - 1
    t = gaps.GapTape(horizon=10, bit_source=full)
    assert t.advance(1, 2, F(1, 3)) == [1]
    assert t.interval(1, 0) == (0, grid_cut(F(1, 3), 64))
    assert t.advance(1, 2, F(1, 7)) == []
    assert t.advance(1, 2, F(1, 3)) == []
    assert t.advance(0, 1, F(3, 2)) == [0]
    assert t.advance(2, 5, 0) == []
    expect(ValueError, t.advance, 1, 5, 0)
    expect(ValueError, t.advance, 4, 6, 0)
    expect(ValueError, t.advance, 0, 2, 0)
    expect(KeyError, t.mark, 7)
    expect(ValueError, t.advance, 4, 11, 1)
    assert t.advance(8, 8, F(1)) == []
    # AVL invariants for chronologically reverse, forward and shuffled inserts.
    indexes = list(range(257))
    for order in (indexes, list(reversed(indexes)), random.Random(111).sample(indexes, len(indexes))):
        t = gaps.GapTape(5, horizon=514)
        for i in order:
            assert t.advance(2*i, 2*i+1, 1) == [2*i]
        assert t.receipt()["max_tree_height"] <= 2 * (len(indexes) + 1).bit_length()
        def visit(node, low, high):
            if node is None:
                return 0
            assert low < node.key < high
            left = visit(node.left, low, node.key)
            right = visit(node.right, node.key, high)
            assert abs(left-right) <= 1 and node.height == 1 + max(left, right)
            return node.height
        visit(t._marks.root, -1, 515)
        visit(t._regions.root, -1, 515)
    n = (1 << 40) + 257
    t = gaps.GapTape(83, horizon=n)
    rows = t.advance(1, n, F(7, n))
    assert rows == sorted(set(rows)) and all(1 <= row < n for row in rows)
    bill = t.receipt()
    assert len(rows) < 40 and bill["tree_nodes_allocated"] == len(rows) + 1
    assert bill["gap_requests"] <= len(rows) + 1
    assert bill["gap_comparisons"] <= (len(rows) + 1) * 44
    assert bill["max_grid_bits"] == 2 * n.bit_length()
    assert bill["max_gap_bits"] < 160
    return {"large_sparse_horizon": n, "large_sparse_ids": rows,
            "large_sparse_gap_requests": bill["gap_requests"],
            "large_sparse_random_bits": bill["random_bits"],
            "large_sparse_power_comparisons": bill["gap_comparisons"],
            "large_sparse_avl_allocations": bill["tree_nodes_allocated"]}


def main():
    if not __debug__:
        raise RuntimeError("run the exact fixtures with Python assertions enabled")
    report = {}
    for test in (test_powers_and_inverse, test_two_band_joint_law, test_conditional_handles, test_rounding,
                 test_endpoint_guards, test_adaptive_completion, test_cutoffs_index_and_scale):
        report.update(test())
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

