#!/usr/bin/env python3
"""Exact softmax-mass checks plus binary32 witnesses for the earlier logit box."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import exp, log
import json
import struct


def normalize(masses):
    mass = sum(masses)
    return tuple(F(a, mass) for a in masses)


def weights(base, ratios):
    return tuple(a * r for a, r in zip(base, ratios))


def dot(p, q):
    return sum(a * b for a, b in zip(p, q))


def residual(p, label):
    return tuple(x - int(i == label) for i, x in enumerate(p))


def exact_score(p, q, y, v, h):
    return h * dot(residual(p, y), residual(q, v))


def total_variation(p, q):
    return sum(abs(a - b) for a, b in zip(p, q)) / 2


def three_sum_endpoints(p0, q0, y, v, rp, rq, rd, dot_factor, anchor):
    """Mirror only the mathematical factors. All arithmetic is rational."""
    overlap = dot(p0, q0) * dot_factor
    negative_p, negative_q = p0[v], q0[y]
    equal = int(y == v)
    factor = rp * rq * rd
    left = overlap / factor - negative_p * rp - negative_q * rq + equal
    right = overlap * factor - negative_p / rp - negative_q / rq + equal
    return tuple(sorted((anchor * left, anchor * right)))



def split_score(p, q, y, t):
    """Group out validation label t using explicit, positive tail sums."""
    p_tail = sum(z for k, z in enumerate(p) if k != y)
    q_tail = sum(z for k, z in enumerate(q) if k != t)
    overlap = sum(a * b for k, (a, b) in enumerate(zip(p, q)) if k != t)
    if y == t:
        return overlap + p_tail * q_tail
    return overlap - p[t] * q_tail - q[y]


def grouped_endpoints(p, q, y, t, rp, rq, rd, rs, errors, h):
    p_tail = sum(z for k, z in enumerate(p) if k != y)
    q_tail = sum(z for k, z in enumerate(q) if k != t)
    overlap = sum(a * b for k, (a, b) in enumerate(zip(p, q)) if k != t)
    dot_error, p_sum_error, q_sum_error = errors
    overlap *= dot_error
    p_tail *= p_sum_error
    q_tail *= q_sum_error
    overlap_ratio = rp * rq * rd
    if y == t:
        positive_product = p_tail * q_tail
        tail_ratio = rp * rq * rs ** 2
        lower = overlap / overlap_ratio + positive_product / tail_ratio
        upper = overlap * overlap_ratio + positive_product * tail_ratio
    else:
        negative_product = p[t] * q_tail
        product_ratio = rp * rq * rs
        lower = overlap / overlap_ratio - negative_product * product_ratio - q[y] * rq
        upper = overlap * overlap_ratio - negative_product / product_ratio - q[y] / rq
    return tuple(sorted((h * lower, h * upper)))


def exact_same_label_zero(box, classes):
    if classes == 1:
        return False
    lower, upper = box
    return classify(lower, upper, 0)


def audit_same_label_sign():
    sign_checks = 0
    for masses in ((1,), (2, 1), (1, 1, 2)):
        p = normalize(masses)
        q = normalize(masses[::-1])
        for y, h, width in product(range(len(masses)), (-2, F(-1, 8), 0, F(1, 8), 2), (0, F(1, 4))):
            truth = exact_score(p, q, y, y, h)
            for center in (h - width, h, h + width):
                assert center - width <= h <= center + width
                decision = exact_same_label_zero((center - width, center + width), len(masses))
                if decision is not None:
                    assert decision == (truth > 0)
                sign_checks += 1
    return sign_checks


def centered_interval(candidate, ratio_lo, ratio_hi, q, y, v, h, cutoff):
    """Extrema of the cutoff-shifted numerator for a fixed validation row."""
    direction = residual(q, v)
    coefficients = tuple(h * (c - direction[y]) - cutoff for c in direction)
    ranges = [
        sorted((a * ratio_lo * c, a * ratio_hi * c))
        for a, c in zip(candidate, coefficients)
    ]
    return sum(pair[0] for pair in ranges), sum(pair[1] for pair in ranges)


def scores_for_unscaled_box(candidate, ratios, q, y, v, h):
    """Independent reference via direct residual contraction at every point."""
    for mult in product(ratios, repeat=len(candidate)):
        mass = weights(candidate, mult)
        yield exact_score(normalize(mass), q, y, v, h), sum(mass)


def classify(lower, upper, cutoff):
    if lower > cutoff:
        return True
    if upper <= cutoff:
        return False
    return None


def count_decision(counts, flag, truth, cutoff):
    if flag is not None:
        assert flag == (truth > cutoff)
        counts["resolved"] += 1
    if truth == cutoff:
        assert flag is not True
        counts["ties"] += 1
    counts["passes"] += 1


def audit_mass_grid():
    # The TV bounds are sharp for these reweighting boxes. For [1,4],
    # baseline low/high masses 2:1 attain TV 1/3. For [1/4,1],
    # baseline low/high masses 2:1 attain the same optimum.
    p_ratios = (F(1), F(2), F(4))
    q_ratios = (F(1, 4), F(1, 2), F(1))
    anchors = (F(-3, 2), F(0), F(2))
    cutoffs = (F(-1, 10), F(0), F(1, 10))
    dot_limit = F(17, 16)
    tv_cap = F(1, 3)
    sum_limit = F(33, 32)
    reduction_corners = tuple(product((1 / dot_limit, dot_limit), (1 / sum_limit, sum_limit), (1 / sum_limit, sum_limit)))
    cases = [
        ((2, 1), (2, 1)),
        ((1, 1, 2), (1, 1, 4)),
        ((1, 2, 3), (7, 2, 1)),
        ((4, 3, 1), (7, 11, 5)),
    ]
    tv_max = F(0)
    tv_checks = 0
    three_checks = {"passes": 0, "resolved": 0, "ties": 0}
    centered_checks = {"passes": 0, "resolved": 0, "ties": 0}
    grouped_checks = {"passes": 0, "resolved": 0, "ties": 0}
    sign_counts = {"positive": 0, "zero": 0, "negative": 0}
    same_label_checks = 0
    different_label_checks = 0
    for pm, qm in cases:
        classes = len(pm)
        p0, q0 = normalize(pm), normalize(qm)
        for center, ratios in ((pm, p_ratios), (qm, q_ratios)):
            p = normalize(center)
            for factors in product(ratios, repeat=classes):
                q = normalize(weights(center, factors))
                tv = total_variation(p, q)
                assert tv <= tv_cap
                tv_checks += 1
                tv_max = max(tv, tv_max)
                low_ratio = ratios[0] / ratios[-1]
                for x, x0 in zip(q, p):
                    assert low_ratio * x0 <= x <= x0 / low_ratio
        for q_mult in product(q_ratios, repeat=classes):
            q = normalize(weights(qm, q_mult))
            for y, v, h in product(range(classes), range(classes), anchors):
                center_score = exact_score(p0, q, y, v, h)
                thresholds = (*cutoffs, center_score)
                reference = list(scores_for_unscaled_box(pm, p_ratios, q, y, v, h))
                extrema = min(score for score, _ in reference), max(score for score, _ in reference)
                for cutoff in (*thresholds, *extrema):
                    lower, upper = centered_interval(pm, p_ratios[0], p_ratios[-1], q, y, v, h, cutoff)
                    numerators = tuple((score - cutoff) * mass for score, mass in reference)
                    assert (min(numerators), max(numerators)) == (lower, upper)
                    decision = classify(lower, upper, 0)
                    for score, _ in reference:
                        count_decision(centered_checks, decision, score, cutoff)
                weighted_candidates = [weights(pm, mult) for mult in product(p_ratios, repeat=classes)]
                group_boxes = [grouped_endpoints(p0, q0, y, v, F(4), F(4), dot_limit, sum_limit, errors, h)
                               for errors in reduction_corners]
                for mass, (score, _) in zip(weighted_candidates, reference):
                    assert h * split_score(normalize(mass), q, y, v) == score
                    for lower, upper in group_boxes:
                        assert lower <= score <= upper
                        for cutoff in thresholds:
                            count_decision(grouped_checks, classify(lower, upper, cutoff), score, cutoff)
                    if y == v:
                        same_label_checks += 1
                        if h != 0:
                            assert score * h > 0
                    else:
                        different_label_checks += 1
                    key = "positive" if score > 0 else "negative" if score < 0 else "zero"
                    sign_counts[key] += 1
                    for df in (1 / dot_limit, F(1), dot_limit):
                        lower, upper = three_sum_endpoints(p0, q0, y, v, F(4), F(4), dot_limit, df, h)
                        assert lower <= score <= upper
                        for cutoff in thresholds:
                            count_decision(three_checks, classify(lower, upper, cutoff), score, cutoff)
    assert tv_max == tv_cap
    for h in anchors:
        assert exact_score(normalize((1, 1, 2)), normalize((1, 1, 4)), 0, 1, h) == 0
    return {
        "variation_checks": tv_checks,
        "sharp_total_variation": str(tv_max),
        "centered_numerator": centered_checks,
        "independent_three_sum": three_checks,
        "grouped_positive_terms": grouped_checks,
        "same_label_zero_sign_checks": audit_same_label_sign(),
        "score_signs": sign_counts,
        "same_label_scores": same_label_checks,
        "different_label_scores": different_label_checks,
    }


def f32(x):
    return struct.unpack("<f", struct.pack("<f", x))[0]


def old_box_fp32(center, radius, validation, y, v, anchor, cutoff):
    """Scalar binary32 emulation of the earlier independent box endpoints."""
    ceiling = [f32(c + r) for c, r in zip(center, radius)]
    offset = max(ceiling)
    low = [f32(exp(f32(f32(c - r) - offset))) for c, r in zip(center, radius)]
    high = [f32(exp(f32(z - offset))) for z in ceiling]
    z_lo, z_hi = f32(sum(low)), f32(sum(high))
    dot_lo = f32(sum(f32(a * b) for a, b in zip(low, validation)))
    dot_hi = f32(sum(f32(a * b) for a, b in zip(high, validation)))
    eps = 2.0 ** -23
    guard = 2.5 * (len(center) + 12) * eps
    lo, hi = f32(1 - guard), f32(1 + guard)

    def ratio(a, b, default):
        total = f32(a + b)
        return f32(a / total) if total > 0 else default

    def average(lower, upper):
        return (
            ratio(f32(lo * lower), max(0, f32(f32(hi * z_hi) - f32(lo * upper))), 0),
            ratio(f32(hi * upper), max(0, f32(f32(lo * z_lo) - f32(hi * lower))), 1),
        )

    avg_lo, avg_hi = average(dot_lo, dot_hi)
    label_lo, label_hi = average(low[v], high[v])
    shift = f32(validation[y] - int(y == v))
    left = f32(anchor * f32(f32(avg_lo - label_hi) - shift))
    right = f32(anchor * f32(f32(avg_hi - label_lo) - shift))
    pad = f32(128 * eps * f32(abs(anchor) + abs(cutoff) + 1))
    return f32(min(left, right) - pad), f32(max(left, right) + pad)


def audit_old_box():
    same = f32(2.0 ** 30)
    huge_low, huge_high = old_box_fp32((same, same), (1.0, 1.0), (0.5, 0.5), 0, 0, 1.0, 0.25)
    huge_truth = exact_score(normalize((2, F(1, 2))), (F(1, 2), F(1, 2)), 0, 0, 1)
    assert f32(same - 1) == f32(same + 1) == same
    assert huge_truth == F(1, 5)
    assert huge_low > 0.25 and huge_truth < F(1, 4)

    r0 = f32(149 * log(2) / 2 + 1e-5)
    center = (-r0, f32(-200 * log(2)), f32(-151 * log(2)))
    radii = (r0, f32(1e-5), f32(1e-5))
    with localcontext() as context:
        context.prec = 80
        log2 = D(2).ln()
        for c, r, exponent in zip(center, radii, (149, 200, 151)):
            assert abs(D.from_float(c) + exponent * log2) < D.from_float(r)
    under_low, under_high = old_box_fp32(center, radii, (0, 0, 1), 0, 1, 1.0, 0.1)
    tail = F(1, 2 ** 151)
    validation = (tail, tail, 1 - 2 * tail)
    truth = exact_score(normalize((F(1, 2 ** 149), F(1, 2 ** 200), tail)), validation, 0, 1, 1)
    assert tuple(f32(float(q)) for q in validation) == (0, 0, 1)
    assert f32(exp(f32(center[0] - r0))) == 2.0 ** -149
    assert f32(exp(f32(center[2] + radii[2]))) == 0
    assert under_high < 0.1 and truth > F(1, 10)

    return {
        "common_shift": {"old_interval": [huge_low, huge_high], "exact_score": str(huge_truth), "cutoff": 0.25},
        "underflow": {"old_interval": [under_low, under_high], "exact_score": float(truth), "cutoff": 0.1},
    }


def audit_additive_tail():
    tail = F(1, 2 ** 151)
    positive = (1 - tail, tail)
    rounded = (F(1), F(0))
    score = exact_score(positive, normalize((1, 1)), 0, 0, 1)
    lower, upper = three_sum_endpoints(
        rounded, normalize((1, 1)), 0, 0, F(1), F(1), F(1), F(1), F(1),
    )
    assert score == tail
    assert lower == upper == 0 and classify(lower, upper, 0) is False
    absolute = 256 * 2 * F(1, 2 ** 126)
    assert lower - absolute <= score <= upper + absolute
    assert classify(lower - absolute, upper + absolute, 0) is None
    return {"exact_positive_score": str(score), "relative_only_result": False, "widened_result": None}


if __name__ == "__main__":
    report = {
        "exact_normalized_grid": audit_mass_grid(),
        "old_binary32_boxes": audit_old_box(),
        "additive_tail_control": audit_additive_tail(),
    }
    print(json.dumps(report, indent=2, sort_keys=True))
