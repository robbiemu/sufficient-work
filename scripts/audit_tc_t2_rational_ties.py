#!/usr/bin/env python3
"""Exact tie check for rational affine logits and rational head-alignment cutoffs."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json


def cutoff_polynomial(candidate, validation, y, t, feature, cutoff):
    """Coefficients indexed by rational exponents; the formal base is e."""
    left, right = Counter(candidate), Counter(validation)
    result = defaultdict(Fraction)
    for a, b in zip(candidate, validation, strict=True):
        result[a + b] += feature
    for b, multiplicity in right.items():
        result[candidate[t] + b] -= feature * multiplicity
    for a, multiplicity in left.items():
        result[a + validation[y]] -= feature * multiplicity
    scale = feature * (y == t) - cutoff
    if scale:
        for a, count_a in left.items():
            for b, count_b in right.items():
                result[a + b] += scale * count_a * count_b
    return {key: coefficient for key, coefficient in result.items() if coefficient}


def exact_tie(candidate, validation, y, t, feature, cutoff):
    classes = len(candidate)
    if classes == 1 or feature == 0:
        return cutoff == 0
    uniform_score = feature * (int(y == t) - Fraction(1, classes))
    if cutoff != uniform_score:
        return False
    return not cutoff_polynomial(candidate, validation, y, t, feature, cutoff)


def direct_score(candidate, validation, y, t, feature, base):
    px = [base ** value for value in candidate]
    pv = [base ** value for value in validation]
    zx, zv = sum(px), sum(pv)
    p = [value / zx for value in px]
    q = [value / zv for value in pv]
    return feature * sum((a - (i == y)) * (b - (i == t))
                         for i, (a, b) in enumerate(zip(p, q, strict=True))), zx * zv


def main():
    audits = Counter()
    examples = {}
    for classes in (1, 2, 3, 4):
        inputs = list(product((-1, 0, 1), repeat=classes))
        # For width four, common shifts let us fix the first coordinate.
        if classes == 4:
            inputs = [row for row in inputs if row[0] == 0]
        for a, b in product(inputs, repeat=2):
            for y, t in product(range(classes), repeat=2):
                for feature in (Fraction(-2, 3), Fraction(0), Fraction(5, 4)):
                    uniform = feature * (int(y == t) - Fraction(1, classes))
                    for cutoff in (Fraction(0), uniform, uniform + Fraction(1, 5)):
                        poly = cutoff_polynomial(a, b, y, t, feature, cutoff)
                        assert sum(poly.values()) == (uniform - cutoff) * classes * classes
                        exact = exact_tie(a, b, y, t, feature, cutoff)
                        assert exact == (not poly)
                        if cutoff == 0 and classes > 1 and feature:
                            assert not exact
                        base = Fraction(3, 2)
                        score, den = direct_score(a, b, y, t, feature, base)
                        assert sum((c * base ** e for e, c in poly.items()), Fraction()) == (score - cutoff) * den
                        audits["polynomial_identities"] += 1
                        audits["exact_ties"] += exact
                        if exact and len(set(a)) > 1 and len(set(b)) > 1 and feature:
                            examples.setdefault(str(classes), {"candidate": a, "validation": b, "candidate_label": y,
                                                               "validation_label": t, "feature": str(feature),
                                                               "cutoff": str(cutoff)})
    with_fraction = ([Fraction(1, 11), Fraction(-2, 13)], [Fraction(3, 11), Fraction(1, 7)])
    assert not exact_tie(*with_fraction, 0, 1, Fraction(1, 2), Fraction(0))
    print(json.dumps({"counts": audits, "nonuniform_exact_ties": examples}, indent=2))


if __name__ == "__main__":
    main()
