#!/usr/bin/env python3
"""Replay four page certificates on exact, synthetic grouped-query fixtures."""

from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from math import exp


HEADS = 6
HEAD_WIDTH = 128
PAGE_SIZE = 32
PAGES = 64
TOLERANCE = Fraction(1, 20)

RAW_PAGE_BYTES = 2 * HEAD_WIDTH * PAGE_SIZE * 2
KEY_BOX_BYTES = 2 * HEAD_WIDTH * 2
VALUE_BALL_BYTES = HEAD_WIDTH * 2 + 4
GLOBAL_NORM_BYTES = 8

RULES = ("global", "split", "mass", "signed")
FIXTURES = ("common", "cancelling", "normalization", "separate_peaks", "wide_values")


@dataclass(frozen=True)
class Summary:
    priority: int
    intervals: tuple[tuple[Fraction, Fraction], ...]
    center: Fraction
    radius: Fraction


def fixture(name):
    anchor = Fraction(int(name in ("common", "normalization")))
    pages = []
    for page in range(PAGES):
        rows = []
        for token in range(PAGE_SIZE):
            logits = (0,) * HEADS
            value = Fraction(0)
            if name == "common":
                value = Fraction(1)
            elif name == "cancelling":
                value = Fraction(1 if page % 2 == 0 else -1)
            elif name == "normalization":
                if page < PAGES - 6:
                    value = Fraction(1)
                else:
                    logits = (-1 if token == 0 else -6,) * HEADS
            elif name == "separate_peaks":
                logits = tuple(
                    8 if page == PAGES - HEADS + head and token == head + 1 else -8
                    for head in range(HEADS)
                )
                value = Fraction(1 if (page + token) % 2 == 0 else -1)
            elif name == "wide_values":
                value = Fraction((0, 1, 0, -1)[token % 4])
            rows.append((logits, value))
        pages.append(rows)
    return anchor, pages


def summarize(rows):
    center = rows[0][1]
    radius = max(abs(value - center) for _, value in rows)
    scores = list(zip(*(logits for logits, _ in rows)))
    intervals = []
    for head_scores in scores:
        low = Fraction(2) ** min(head_scores)
        high = Fraction(2) ** max(head_scores)
        intervals.append((len(rows) * low, (len(rows) - 1) * high + low))
    priority = max(max(head_scores) for head_scores in scores)
    return Summary(priority, tuple(intervals), center, radius)


def page_sums(rows):
    weights = [tuple(Fraction(2) ** logit for logit in logits) for logits, _ in rows]
    denominators = tuple(map(sum, zip(*weights)))
    numerators = tuple(
        sum(weight[head] * value for weight, (_, value) in zip(weights, rows))
        for head in range(HEADS)
    )
    return denominators, numerators


def certify(rule, head, numerator, denominator, remaining, scale):
    """Use only exact sums of opened pages and summaries of unopened pages."""
    output = numerator / denominator
    target = TOLERANCE * scale
    intervals = [page.intervals[head] for page in remaining]
    upper_mass = sum(high for _, high in intervals)
    if (scale + abs(output)) * upper_mass <= target * (denominator + upper_mass):
        return True
    if rule == "global":
        return False

    if rule == "signed":
        for direction in (-1, 1):
            residuals = [
                min(scale - direction * output, direction * (page.center - output) + page.radius)
                - target
                for page in remaining
            ]
            worst = sum(
                max(low * residual, high * residual)
                for (low, high), residual in zip(intervals, residuals)
            )
            if worst > target * denominator:
                return False
        return True

    distances = [
        min(scale + abs(output), abs(output - page.center) + page.radius)
        for page in remaining
    ]
    if rule == "split":
        separate_numerator = sum(high * distance for (_, high), distance in zip(intervals, distances))
        separate_denominator = denominator + sum(low for low, _ in intervals)
        return separate_numerator <= target * separate_denominator

    worst = sum(
        max(low * (distance - target), high * (distance - target))
        for (low, high), distance in zip(intervals, distances)
    )
    return worst <= target * denominator


def run_fixture(name):
    anchor, pages = fixture(name)
    summaries = [summarize(page) for page in pages]
    order = sorted(range(len(pages)), key=lambda i: (-summaries[i].priority, i))
    scale = max(abs(anchor), max(abs(value) for page in pages for _, value in page))
    dense_sums = [page_sums(page) for page in pages]
    dense_outputs = [
        (anchor + sum(num[head] for _, num in dense_sums))
        / (1 + sum(den[head] for den, _ in dense_sums))
        for head in range(HEADS)
    ]
    del dense_sums

    results = {}
    for rule in RULES:
        denominators = [Fraction(1)] * HEADS
        numerators = [anchor] * HEADS
        opened = 0
        for opened in range(len(pages) + 1):
            remaining = [summaries[i] for i in order[opened:]]
            if all(
                certify(rule, head, numerators[head], denominators[head], remaining, scale)
                for head in range(HEADS)
            ):
                break
            new_den, new_num = page_sums(pages[order[opened]])
            for head in range(HEADS):
                denominators[head] += new_den[head]
                numerators[head] += new_num[head]

        errors = [
            abs(numerators[head] / denominators[head] - dense_outputs[head])
            for head in range(HEADS)
        ]
        assert max(errors) <= TOLERANCE * scale, (name, rule, errors)
        per_page_meta = KEY_BOX_BYTES + (0 if rule == "global" else VALUE_BALL_BYTES)
        fetched = GLOBAL_NORM_BYTES + len(pages) * per_page_meta + opened * RAW_PAGE_BYTES
        packed_extents = len({page // 4 for page in order[:opened]})
        results[rule] = (opened, packed_extents, fetched, max(errors))

    assert results["signed"][0] <= results["mass"][0] <= results["split"][0] <= results["global"][0]
    return results


def exp_interval(argument):
    lower = Context(prec=60, rounding=ROUND_FLOOR)
    upper = Context(prec=60, rounding=ROUND_CEILING)
    numerator, denominator = Decimal(argument.numerator), Decimal(argument.denominator)
    low = lower.divide(numerator, denominator).exp(context=lower)
    high = upper.divide(numerator, denominator).exp(context=upper)
    return max(Fraction(0), Fraction(lower.next_minus(low))), Fraction(upper.next_plus(high))


def check_small_logit_gap():
    tiny = Fraction(1, 2 ** 27)
    query = (Fraction(1), tiny, Fraction(0), Fraction(0))
    keys = (query, (Fraction(1), Fraction(0), Fraction(0), Fraction(0)))
    scores = [sum(q * k for q, k in zip(query, key)) / 2 for key in keys]
    rounded = list(map(float, scores))
    assert exp(rounded[0] - max(rounded)) == exp(rounded[1] - max(rounded))
    (left_low, left_high), (right_low, right_high) = [
        exp_interval(score - max(scores)) for score in scores
    ]
    lo = (left_low - right_high) / (left_high + right_high)
    hi = (left_high - right_low) / (left_low + right_low)
    assert Fraction(1, 10 ** 18) < lo <= hi < Fraction(1, 10 ** 16)


def main():
    check_small_logit_gap()
    raw_dense = PAGES * RAW_PAGE_BYTES
    print("fixture,certificate,opened_pages,touched_128_extents,logical_bytes,fraction_of_dense,max_error")
    for name in FIXTURES:
        results = run_fixture(name)
        for rule, (opened, packed_extents, fetched, error) in results.items():
            print(f"{name},{rule},{opened},{packed_extents},{fetched},{fetched / raw_dense:.6f},{float(error):.8f}")


if __name__ == "__main__":
    main()
