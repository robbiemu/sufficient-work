"""Exact rational Bernoulli gaps using lazy bits and rounded integer powers.

The mathematical source is independent fair bits. ``random.Random`` supplies
reproducible fixture bytes, not a proof that a pseudorandom seed is an iid tape.
No logarithm, floating-point power, or O(population)-bit rational power is used.
"""
from collections import Counter
from fractions import Fraction
from random import Random


class BitSource:
    """Forward 128-byte source lines, shared across all lazy uniforms."""

    def __init__(self, seed):
        self.random = Random(seed)
        self.buffer = 0
        self.available = 0
        self.bill = Counter(bits_used=0, source_B=0)

    def take(self, count):
        answer = 0
        while count:
            if not self.available:
                self.buffer = self.random.getrandbits(1024)
                self.available = 1024
                self.bill["source_B"] += 128
            step = min(count, self.available)
            answer = (answer << step) | (self.buffer & ((1 << step) - 1))
            self.buffer >>= step
            self.available -= step
            count -= step
            self.bill["bits_used"] += step
        return answer


class Uniform:
    """A dyadic interval containing one lazily exposed real uniform."""

    def __init__(self, source):
        self.source = source
        self.numerator = 0
        self.bits = 0

    def prefix(self, bits):
        if bits > self.bits:
            extra = bits - self.bits
            self.numerator = (self.numerator << extra) | self.source.take(extra)
            self.bits = bits
        return self.numerator >> (self.bits - bits)


def power_bounds(base, exponent, bits, bill=None):
    """Enclose base**exponent by two integers in units of 2**-bits.

    Every multiplication rounds outward at the requested precision. Products
    have at most 2*bits+2 bits, apart from the supplied rational base's encoding.
    """
    base = Fraction(base)
    assert 0 <= base <= 1 and exponent >= 0 and bits > 0
    scale = 1 << bits
    lower = (base.numerator * scale) // base.denominator
    upper = -((-base.numerator * scale) // base.denominator)
    answer_lower = answer_upper = scale
    multiplies = 0
    remaining = exponent
    while remaining:
        if remaining & 1:
            answer_lower = (answer_lower * lower) >> bits
            answer_upper = min(scale, (answer_upper * upper + scale - 1) >> bits)
            multiplies += 2
        remaining >>= 1
        if remaining:
            lower = (lower * lower) >> bits
            upper = min(scale, (upper * upper + scale - 1) >> bits)
            multiplies += 2
    if bill is not None:
        bill["power_calls"] += 1
        bill["integer_multiplies"] += multiplies
        bill["peak_precision_bits"] = max(bill["peak_precision_bits"], bits)
        bill["peak_product_bits_bound"] = max(
            bill["peak_product_bits_bound"], 2*bits+2,
            bits + base.numerator.bit_length() + 1)
    return answer_lower, answer_upper


def gap(probability, population, source=None, *, uniform=None, bill=None):
    """Number of failures before the first success, capped at population.

    For independent Bernoulli(p) trials, P(gap >= j)=(1-p)**j. A single
    uniform locates the inverse CDF. Decisions use enclosing intervals only.
    As with any exact fair-bit inverse, termination is almost sure; an infinite
    bit string exactly on a CDF boundary is a probability-zero exception.
    """
    probability = Fraction(probability)
    assert 0 <= probability <= 1 and population >= 0
    if not population or probability == 0:
        return population
    if probability == 1:
        return 0
    if uniform is None:
        assert source is not None
        uniform = Uniform(source)
    if bill is None:
        bill = Counter()
    bits = max(16, 2*population.bit_length() + probability.denominator.bit_length() + 8)
    cache = {}

    def at_least(index):
        nonlocal bits
        while True:
            key = index, bits
            if key not in cache:
                cache[key] = power_bounds(1-probability, index, bits, bill)
            lo, hi = cache[key]
            prefix = uniform.prefix(bits)
            if prefix + 1 <= lo:
                return True
            if prefix > hi:
                return False
            bits += 16
            bill["refinements"] += 1

    bill["gaps"] += 1
    if at_least(population):
        return population
    lo, hi = 0, population
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if at_least(mid):
            lo = mid
        else:
            hi = mid
    return lo


def subset(population, probability, source, bill=None):
    """Return increasing ranks of an independent Bernoulli subset."""
    if bill is None:
        bill = Counter()
    offset = 0
    result = []
    while offset < population:
        skip = gap(probability, population-offset, source, bill=bill)
        offset += skip
        if offset == population:
            break
        result.append(offset)
        offset += 1
    return result
