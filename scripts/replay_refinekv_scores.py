"""Replay two public RefineKV Figure 2 logit samples with an omitted-mass proxy.

Inputs are the verbatim docs/assets/figure2-data.json and
docs/assets/figure2-sample2.json at RefineKV-release commit
3786f80b4e970cb7bf2f0595568ad18f0262f4d6. The source supplies FP32
logits and displayed probabilities, without Q, K, V or two valid tail
tokens. The reported tail estimates are based on the displayed probabilities.
"""
import argparse
from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN
from fractions import Fraction
import hashlib
from itertools import pairwise
import json
from pathlib import Path
from statistics import median
import struct


FLOOR = Context(prec=60, rounding=ROUND_FLOOR)
CEILING = Context(prec=60, rounding=ROUND_CEILING)
NEAREST = Context(prec=60, rounding=ROUND_HALF_EVEN)
PUBLISHED_DATA = {
    "f7735e2fc8710026873dced18f6026b22cc55e8f49b8190ece3664d603af3244": 31,
    "2abbfffd9625f4529571bfa423c88b885019fffa273461f4ea3c803e1af4f013": 8,
}


@dataclass(frozen=True)
class Enclosure:
    lo: Decimal
    hi: Decimal

    def __add__(self, other):
        return Enclosure(FLOOR.add(self.lo, other.lo), CEILING.add(self.hi, other.hi))

    def scale(self, factor):
        return Enclosure(FLOOR.multiply(self.lo, factor), CEILING.multiply(self.hi, factor))


ZERO = Enclosure(Decimal(0), Decimal(0))


@dataclass(frozen=True)
class Page:
    index: int
    score_upper: Fraction
    exact_mass: Enclosure
    box_upper: Enclosure
    score_extrema_upper: Enclosure


def exact_fp32(number):
    check = struct.unpack("!f", struct.pack("!f", number))[0]
    assert check == number, f"export is not a round-trippable FP32 number: {number}"
    return Fraction(number)


def decimal_of(number, context):
    number = Fraction(number)
    return context.divide(Decimal(number.numerator), Decimal(number.denominator))


def exp_enclosure(score):
    low_score = decimal_of(score, FLOOR)
    high_score = decimal_of(score, CEILING)
    # Decimal.exp rounds to nearest. One representable neighbor in each
    # direction gives an enclosure for the exact exponential of its input.
    low_weight = FLOOR.next_minus(NEAREST.exp(low_score))
    high_weight = CEILING.next_plus(NEAREST.exp(high_score))
    return Enclosure(low_weight, high_weight)


def scale_by_fraction_interval(mass, low, high):
    return Enclosure(
        FLOOR.multiply(mass.lo, decimal_of(low, FLOOR)),
        CEILING.multiply(mass.hi, decimal_of(high, CEILING)),
    )


def make_page(point, scores, shift):
    count = len(scores)
    center = sum(scores) / count
    delta = exact_fp32(point["delta"])
    assert all(abs(score - center) <= delta for score in scores)
    exact_mass = sum((exp_enclosure(score - shift) for score in scores), ZERO)
    # For scores in [center-delta, center+delta] with this exact mean,
    # the sum of the chords is n * exp(center-shift) * cosh(delta).
    box_upper = (
        exp_enclosure(center - shift - delta) + exp_enclosure(center - shift + delta)
    ).scale(Decimal(count) / 2)
    # This oracle knows the actual scalar logit endpoints in the page.
    score_extrema_upper = (
        exp_enclosure(max(scores) - shift).scale(Decimal(count - 1))
        + exp_enclosure(min(scores) - shift)
    )
    assert exact_mass.hi <= min(box_upper.lo, score_extrema_upper.lo)
    return Page(point["id"], center + delta, exact_mass, box_upper, score_extrema_upper)


def sorted_by_mass(pages, field):
    order = sorted(pages, key=lambda page: (getattr(page, field).lo.copy_negate(), page.index))
    for left, right in pairwise(order):
        assert getattr(left, field).lo >= getattr(right, field).hi, "uncertain ordering"
    return order


def first_prefix(pages, field, retained, threshold):
    complement = 1 - threshold
    for prefix, page in enumerate(pages):
        tail = sum((getattr(entry, field) for entry in pages[prefix:]), ZERO)
        if CEILING.multiply(tail.hi, complement) <= FLOOR.multiply(retained.lo, threshold):
            return prefix
        if FLOOR.multiply(tail.lo, complement) <= CEILING.multiply(retained.hi, threshold):
            raise ArithmeticError(f"uncertain threshold at prefix {prefix}")
        retained = retained + page.exact_mass
    return len(pages)


def analyze(path):
    payload = path.read_bytes()
    digest = hashlib.sha256(payload).hexdigest()
    sample = json.loads(payload)
    meta, points = sample["meta"], sample["points"]
    if PUBLISHED_DATA.get(digest) != meta["query_head"]:
        raise ValueError(f"input is not a checksummed RefineKV data file: {path}")
    assert len(points) == meta["plotted_complete_clusters"] == 51
    assert meta["visible_tokens"] == 512
    scores = [[exact_fp32(value) for value in point["scores"]] for point in points]
    assert all(len(page) == meta["block_size"] == 10 for page in scores)
    shift = max(map(max, scores))
    pages = [make_page(point, page, shift) for point, page in zip(points, scores)]
    shown_probability = sum(exact_fp32(prob) for point in points for prob in point["attention"])
    shown_mass = sum((page.exact_mass for page in pages), ZERO)

    # The source probabilities lack two valid tail tokens. Estimate their
    # combined mass from the reported probabilities and treat both as read.
    tail_probability = 1 - shown_probability
    tolerance = Fraction(1, 1000)  # Sensitivity around the inferred probability, not a source error bound.
    low, high = tail_probability - tolerance, tail_probability + tolerance
    retained = scale_by_fraction_interval(shown_mass, low / (1 - low), high / (1 - high))

    summary_order = sorted(pages, key=lambda page: (-page.score_upper, page.index))
    oracle_order = sorted_by_mass(pages, "exact_mass")
    score_extrema_order = sorted_by_mass(pages, "score_extrema_upper")
    ratios = [float(page.box_upper.lo / page.exact_mass.hi) for page in pages]
    print(
        f"Head {meta['query_head']}, {len(pages)} pages; inferred tail probability {float(tail_probability):.9f}; "
        f"median of bound/true mass {median(ratios):.3f}"
    )
    print(f"  SHA-256 {digest}")
    stressed_tail = scale_by_fraction_interval(shown_mass, Fraction(0), Fraction(1, 4))
    for threshold in map(Decimal, ("0.025", "0.05")):
        results = {
            "summary bound": first_prefix(summary_order, "box_upper", retained, threshold),
            "same order exact": first_prefix(summary_order, "exact_mass", retained, threshold),
            "exact mass order": first_prefix(oracle_order, "exact_mass", retained, threshold),
            "score-extrema oracle": first_prefix(score_extrema_order, "score_extrema_upper", retained, threshold),
        }
        assert first_prefix(summary_order, "box_upper", stressed_tail, threshold) == len(pages)
        print(f"  tail fraction {threshold}: " + ", ".join(f"{name} {count}" for name, count in results.items()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("samples", type=Path, nargs="+")
    for sample_path in parser.parse_args().samples:
        analyze(sample_path)
