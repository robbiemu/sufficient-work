#!/usr/bin/env python3
"""Exact finite checks for deterministic frozen-head alignment row lower bounds."""

import itertools
import json
from fractions import Fraction
from functools import lru_cache
from math import comb, isqrt


@lru_cache(maxsize=None)
def block(order, sign):
    """(candidate logit in log-base units, validation row group)."""
    plus, minus = [], []
    for level in range(order + 1):
        destination = plus if (order - level) % 2 == 0 else minus
        destination.extend([level] * comb(order, level))
    high, low = (plus, minus) if sign == 1 else (minus, plus)
    return tuple((level, group) for group, levels in [(1, high), (-1, low)]
                 for level in levels + [0, order])


def normalizers(rows, base, query_sign):
    candidate = [base ** level for level, _ in rows]
    validation = [3 if group == query_sign else 1 for _, group in rows]
    return candidate, validation


def dense_score(head_word, query, H, order=2, base=2):
    """Cross-entropy gradient factors with exact row probabilities and label deltas."""
    candidate, validation = [], []
    labels_per_block = len(block(order, 1))
    # The high group's low-end padding row and its counterpart in the low group.
    validation_label = labels_per_block // 2 - 2
    candidate_label = labels_per_block - 2
    for sign, q in zip((1, -1) + head_word, (1, 1) + query, strict=True):
        a, b = normalizers(block(order, sign), base, q)
        candidate.extend(a)
        validation.extend(b)
    zc, zv = sum(candidate), sum(validation)
    assert candidate[validation_label] == 1 and validation[candidate_label] == 1
    numerator = sum((a - int(j == candidate_label) * zc) *
                    (b - int(j == validation_label) * zv)
                    for j, (a, b) in enumerate(zip(candidate, validation, strict=True)))
    return Fraction(H * numerator, zc * zv)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def affine_check(head_word, query, wide, scaled):
    """Build each affine row in a formal (log 2, log 3) basis and its full gradient."""
    n = len(head_word)
    width = 8 * (n + 2)
    H = width if scaled else 1
    # Two distinct rational feature values permit exact affine interpolation.
    first = isqrt((H - 1) // 2)
    second = Fraction(H - 1, first) if first else 1
    separation = second - first
    query_coordinates = tuple(query) if wide else ()
    if not wide:
        assert all(q == 1 for q in query)
    h = (first,) + (0,) * len(query_coordinates) + (1,)
    v = (second,) + query_coordinates + (1,)
    assert dot(h, v) == H
    a_all, b_all = [], []
    for g, (sign, q) in enumerate(zip((1, -1) + head_word, (1, 1) + query, strict=True)):
        rows = block(2, sign)
        for level, group in rows:
            w2 = ((-Fraction(level, separation),) + (0,) * len(query_coordinates)
                  + (Fraction(second * level, separation),))
            signed_coordinates = [0] * len(query_coordinates)
            intercept = int(group == 1)
            if wide and g >= 2:
                intercept = Fraction(1, 2)
                signed_coordinates[g - 2] = Fraction(group, 2)
            w3 = ((Fraction(intercept, separation),) + tuple(signed_coordinates)
                  + (-Fraction(first * intercept, separation),))
            assert (dot(w2, h), dot(w3, h)) == (level, 0)
            assert (dot(w2, v), dot(w3, v)) == (0, int(group == q))
            a_all.append(2 ** int(dot(w2, h)))
            b_all.append(3 ** int(dot(w3, v)))
    zc, zv = sum(a_all), sum(b_all)
    score = 0
    for j, (a, b) in enumerate(zip(a_all, b_all, strict=True)):
        pc = Fraction(a, zc) - int(j == 6)
        pv = Fraction(b, zv) - int(j == 2)
        score += dot([pc * h_k for h_k in h], [pv * v_k for v_k in v])
    assert score == dense_score(head_word, query, H)
    return len(h) - 1


def moments_check():
    results = []
    for order in range(2, 9):
        base = Fraction(order + 1, order)
        plus, minus = block(order, 1), block(order, -1)
        # Both coefficient groups retain common histogram endpoints and every moment
        # of degree below order. Multiplying each group by an arbitrary scalar
        # therefore preserves every such coefficient-dependent mixed moment.
        assert sorted(x for x, _ in plus) == sorted(x for x, _ in minus)
        for group in [-1, 1]:
            lp = [x for x, c in plus if c == group]
            lm = [x for x, c in minus if c == group]
            assert (min(lp), max(lp)) == (min(lm), max(lm)) == (0, order)
            for degree in range(order):
                assert sum(x ** degree for x in lp) == sum(x ** degree for x in lm)
        # Endpoint pins give the same row convex hull, hence the same exact
        # ordinary and coefficient-weighted-center Euclidean radii.
        corners = {(i, c) for i in [0, order] for c in [-1, 1]}
        assert corners <= set(plus) and corners <= set(minus)
        a, b = normalizers(plus, base, 1)
        other_a, other_b = normalizers(minus, base, 1)
        total_a = (1 + base) ** order + 2 * (1 + base ** order)
        rows = 2 ** order + 4
        assert len(a) == rows and sum(a) == sum(other_a) == total_a
        assert sum(b) == sum(other_b) == 2 * rows
        difference = (base - 1) ** order
        assert dot(a, b) == 2 * total_a + difference
        assert dot(other_a, other_b) == 2 * total_a - difference
        word, query = (1, 1, 1, -1), (1, 1, 1, 1)
        nblocks = len(word) + 2
        cutoff = Fraction(1, 2) - rows / total_a
        contrast = difference / (2 * total_a)
        assert dense_score(word, query, rows * nblocks, order, base) == \
            cutoff + contrast * Fraction(dot(word, query), nblocks)
        results.append({"matched_degree": order - 1, "rows_per_block": rows,
                        "uniform_raw_margin": str(contrast / 3)})
    return results


def fixed_family():
    rows, promised, ties = 0, 0, 0
    for n in (4, 8, 12):
        S, q = n + 2, (1,) * n
        for x in itertools.product((-1, 1), repeat=n):
            score = dense_score(x, q, 8 * S)
            expected = Fraction(3, 38) + Fraction(sum(x), 38 * S)
            assert score == expected
            assert 8 * S * dense_score(x, q, 1) == score
            rows += 1
            if abs(sum(x)) == n // 2:
                assert abs(score - Fraction(3, 38)) >= Fraction(1, 114)
                promised += 1
            ties += score == Fraction(3, 38)
    depths = {}
    for n in (4, 8, 12, 16, 20, 24):
        lo, hi = n // 4, 3 * n // 4
        @lru_cache(maxsize=None)
        def depth(ones, zeros):
            remaining = n - ones - zeros
            possible = [w for w in [lo, hi] if ones <= w <= ones + remaining]
            if len(possible) <= 1:
                return 0
            # Symmetry makes every next unseen position equivalent.
            return 1 + max(depth(ones + 1, zeros), depth(ones, zeros + 1))
        assert depth(0, 0) == n // 2 + 1
        depths[str(n)] = depth(0, 0)
    return {"all_words": rows, "gap_promised_words": promised, "strict_cutoff_ties": ties,
            "exact_optimal_informative_row_depths": depths}


def all_query_pairs():
    n = 4
    words = tuple(itertools.product((-1, 1), repeat=n))
    for x, q in itertools.product(words, repeat=2):
        assert dense_score(x, q, 8 * (n + 2)) == Fraction(3, 38) + Fraction(dot(x, q), 38 * (n + 2))
    x = words[5]
    return {"small_all_head_query_pairs": len(words) ** 2,
            "verified_fixed_feature_dimension": affine_check(x, (1,) * n, False, True),
            "verified_feature_dimension_H1": affine_check(x, (1,) * n, False, False),
            "verified_advice_feature_dimension_at_n4": affine_check(x, words[10], True, True)}


def code_check():
    n = 16
    # Truth tables of all affine Boolean forms on four input bits.
    code = [tuple(1 - 2 * (((mask & j).bit_count() + offset) % 2) for j in range(n))
            for mask in range(n) for offset in [0, 1]]
    min_distance = min(sum(a != b for a, b in zip(x, q, strict=True))
                       for x in code for q in code if x != q)
    assert min_distance >= n // 4 and len(code) == 32
    tau = Fraction(15, 152)
    slacks = []
    for x, q in itertools.product(code, repeat=2):
        value = dense_score(x, q, 8 * (n + 2))
        assert value == Fraction(3, 38) + Fraction(dot(x, q), 38 * (n + 2))
        assert (value > tau) == (x == q) and abs(value - tau) >= Fraction(1, 304)
        slacks.append(abs(value - tau))
    # Minimum identifying-coordinate certificate after b named coordinates are
    # retained as explicit advice. A translate has identical certificate size.
    certificate_sizes = {}
    for bits in range(3):
        origin = code[0]
        competitors = [x for x in code if x != origin and x[:bits] == origin[:bits]]
        for size in range(n + 1):
            if any(all(any(x[i] != origin[i] for i in indices) for x in competitors)
                   for indices in itertools.combinations(range(bits, n), size)):
                certificate_sizes[str(bits)] = size
                break
        assert certificate_sizes[str(bits)] == 5 - bits
    gilbert = {}
    for width in [64, 128, 256, 512, 1024]:
        advice, probes = width // 16, width // 64
        ball = sum(comb(width, i) for i in range(width // 4))
        polynomial_dimension = sum(comb(width, j) for j in range(probes + 1))
        lower_bound = ((1 << width) + ball - 1) // ball
        capacity = (1 << advice) * polynomial_dimension
        assert lower_bound > capacity
        gilbert[str(width)] = {"preprocessing_bits": advice, "excluded_maximum_probes": probes,
                               "code_size_lower_bound": str(lower_bound),
                               "short_certificate_capacity": str(capacity)}
    return {"code_length": n, "code_size": len(code), "minimum_distance": min_distance,
            "pairs": len(code) ** 2, "minimum_raw_slack": str(min(slacks)),
            "certificate_size_after_prefix_advice": certificate_sizes,
            "exact_finite_advice_tradeoff": gilbert}


def bounded_h_checks():
    # Exhaustive warm interval and cold-center checks with fixed H, both signs,
    # candidate/validation labels equal or different, and positive integer masses.
    cases = 0
    for a, b in itertools.product(itertools.product((1, 2, 4), repeat=3),
                                  itertools.product((1, 3), repeat=3)):
        p, pv = [Fraction(v, sum(a)) for v in a], [Fraction(v, sum(b)) for v in b]
        for y, v, H in itertools.product(range(3), range(3), [-2, 1]):
            u = [coef - int(j == v) for j, coef in enumerate(pv)]
            s = H * (dot(u, p) - u[y])
            assert abs(s + H * u[y]) <= abs(H) * (max(p) - min(p))
            ordered = sorted((j for j in range(3) if j != v), key=lambda j: pv[j], reverse=True)
            for k in range(3):
                read = [v] + ordered[:k]
                rem = 1 - sum(p[j] for j in read)
                base = sum(u[j] * p[j] for j in read) - u[y]
                cap = max([u[j] for j in ordered[k:]], default=0)
                lo, hi = sorted((H * base, H * (base + rem * cap)))
                assert lo <= s <= hi and hi - lo <= Fraction(abs(H), k + 1)
                cases += 1
    return cases


def main():
    result = {"fixed_single_query": fixed_family(), "higher_moments": moments_check(),
              "affine_and_query_replay": all_query_pairs(), "advice": code_check(),
              "bounded_H_interval_cases": bounded_h_checks()}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
