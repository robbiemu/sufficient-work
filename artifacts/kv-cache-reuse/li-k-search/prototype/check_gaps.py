"""Independent finite-rational decisions and huge-population gap checks."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import json
import sys

from gaps import BitSource, gap, power_bounds, subset


class RationalUniform:
    def __init__(self, value):
        self.value = Fraction(value)

    def prefix(self, bits):
        return (self.value.numerator << bits) // self.value.denominator


def run():
    checked = 0
    for base in [Fraction(1, 257), Fraction(2, 3), Fraction(7, 8), Fraction(256, 257)]:
        for exponent in [0, 1, 2, 3, 7, 13, 31]:
            exact = base ** exponent
            for precision in [4, 8, 16, 33]:
                lo, hi = power_bounds(base, exponent, precision)
                assert Fraction(lo, 1 << precision) <= exact <= Fraction(hi, 1 << precision)
                checked += 1
    decisions = 0
    for probability in [Fraction(1, 257), Fraction(1, 3), Fraction(1, 2), Fraction(3, 4), Fraction(256, 257)]:
        for population in [1, 2, 7, 16]:
            powers = [(1-probability)**j for j in range(population+1)]
            for numerator in range(1, 257):
                u = Fraction(numerator, 257)
                if u in powers:
                    continue  # zero-probability infinite-tape equality
                expected = max(j for j, boundary in enumerate(powers) if u < boundary)
                actual = gap(probability, population, uniform=RationalUniform(u))
                assert actual == expected, (probability, population, u, actual, expected)
                decisions += 1

    enormous = []
    for exponent in [20, 60, 120, 200]:
        n = 1 << exponent
        source = BitSource(2026121201 + exponent)
        bill = Counter()
        hits = subset(n, Fraction(3, n), source, bill)
        assert hits == sorted(set(hits)) and all(0 <= i < n for i in hits)
        assert bill["gaps"] <= len(hits)+1
        assert bill["peak_precision_bits"] < 8*exponent+100
        enormous.append(dict(population_bits=n.bit_length(), hits=len(hits),
                             **dict(source.bill), **dict(bill)))
    for p in [Fraction(0), Fraction(1)]:
        source = BitSource(1)
        hits = subset(17, p, source)
        assert hits == ([] if p == 0 else list(range(17)))
        assert source.bill["source_B"] == 0
    return dict(power_enclosures=checked, inverse_decisions=decisions,
                source="random.Random fixture bytes; mathematical law uses iid fair bits",
                seed="2026121201 + population_exponent",
                enormous_populations=enormous)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    receipt = run()
    target = Path(__file__).with_name("gap-check.json")
    if sys.argv[1:] == ["--write"]:
        target.write_text(json.dumps(receipt, indent=2, sort_keys=True)+"\n")
    elif sys.argv[1:]:
        raise SystemExit("usage: check_gaps.py [--write]")
    elif target.exists():
        assert json.loads(target.read_text()) == receipt
    print(json.dumps(receipt, indent=2, sort_keys=True))
