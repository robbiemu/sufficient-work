"""Independent rational checks for the OV signal and the native-output transfer."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, isqrt
import json
import struct


THRESHOLD = Fraction(1, 128)
DELTA = Fraction(1, 2**145)
BF16_MIN = Fraction(1, 2**133)


def ceil_log2(x):
    return (x - 1).bit_length()


def dyadic(exponent):
    return Fraction(2**exponent) if exponent >= 0 else Fraction(1, 2**-exponent)


def sqrt_upper(x, precision=64):
    """An outward upper bound with an exact integer square root."""
    units = 2**precision
    floor = isqrt((x.numerator * units**2) // x.denominator)
    exact = floor**2 * x.denominator == x.numerator * units**2
    return Fraction(floor if exact else floor + 1, units)


def round_fp32(x):
    """Nearest, ties to even. The inputs here have finite BF16-range magnitude."""
    if x == 0:
        return Fraction(0)
    magnitude = abs(x)
    exponent = magnitude.numerator.bit_length() - magnitude.denominator.bit_length()
    if dyadic(exponent) > magnitude:
        exponent -= 1
    unit = dyadic(max(exponent - 23, -149))
    rounded = round(magnitude / unit) * unit
    return rounded if x > 0 else -rounded


def check_signal():
    positive = Fraction(1, 65)
    negative = Fraction(1, 64 * 129**2)
    yes_lower = positive - sqrt_upper(positive) / 20
    no_upper = negative + sqrt_upper(negative) / 20
    assert no_upper < THRESHOLD < yes_lower
    assert struct.pack(">f", THRESHOLD).hex() == "3c000000"
    assert round_fp32(THRESHOLD) == THRESHOLD
    assert (positive - THRESHOLD)**2 > positive / 400
    assert (THRESHOLD - negative)**2 > negative / 400
    # For t >= 1/65, the positive lower endpoint increases with sqrt(t).
    assert 4 * positive > Fraction(1, 400)
    query_count = yes_count = no_count = 0
    pool_sizes = set()
    for m in (2, 3, 15, 127, 128, 129, 255, 256, 257, 511, 512, 513):
        original = [2 * i + 1 for i in range(m)]
        d0 = original[-1].bit_length()
        n = 128 * ((m + 127) // 128)
        pool = original + [original[-1]] * (n - m)
        pool_sizes.add(n)
        L = 3 * ceil_log2(m + 128)
        r = isqrt(d0 - 1) + 1
        d = r**2
        repeated_dimension = (L * d0)**2
        copies_per_bit = L**2 * d0
        assert isqrt(repeated_dimension) == L * d0
        for query in sorted({0, 1, 2, 3, 6, (1 << d0) - 1, original[m // 2]}):
            hist = Counter((key & query).bit_count() for key in pool)
            has_partner = any(key & query == 0 for key in original)
            assert bool(hist[0]) == has_partner
            # Use physical inputs expressed in units of the fixed integer lattice.
            for key in (original[0], original[m // 2], original[-1]):
                dot = sum(
                    ((key >> i) & 1) * 2**133
                    * (-L * r * ((query >> i) & 1) * 2**133)
                    for i in range(d)
                )
                j = (key & query).bit_count()
                assert Fraction(dot, 2**266 * r) == -L * j
                assert Fraction(-copies_per_bit * j, isqrt(repeated_dimension)) == -L * j
            # 8/3 < e < 3 yields 1/3 < exp(-1) < 3/8.
            mass_lo = sum(count * Fraction(1, 3)**(L * j) for j, count in hist.items())
            mass_hi = sum(count * Fraction(3, 8)**(L * j) for j, count in hist.items())
            t_lo = mass_lo / (64 + mass_lo)
            t_hi = mass_hi / (64 + mass_hi)
            assert 0 < t_lo <= t_hi < 1
            if has_partner:
                assert t_lo >= positive
                assert t_lo - sqrt_upper(t_lo) / 20 > THRESHOLD
                yes_count += 1
            else:
                assert t_hi < negative
                assert t_hi + sqrt_upper(t_hi) / 20 < THRESHOLD
                no_count += 1
            query_count += 1
    return {
        "fixtures": query_count,
        "negative_queries": no_count,
        "negative_endpoint_upper": str(no_upper),
        "padded_pool_sizes": sorted(pool_sizes),
        "positive_queries": yes_count,
        "positive_endpoint_lower": str(yes_lower),
        "threshold_fp32_hex": struct.pack(">f", THRESHOLD).hex(),
    }


def check_amplification():
    assert Fraction(21, 20)**2 < 2 * Fraction(3, 4)**2
    assert Fraction(3, 4)**3 < Fraction(1, 2)
    tested = (2, 3, 127, 128, 129, 4096, 10**9)
    for m in tested:
        s = 3 * ceil_log2(12 * m) + 1
        failure_numerator = sum(
            comb(s, failures) * 19**(s - failures)
            for failures in range((s + 1) // 2, s + 1)
        )
        failure = Fraction(failure_numerator, 20**s)
        assert failure < Fraction(1, 12 * m)
        assert Fraction(3, 4)**s < Fraction(1, 12 * m)
    return {"fixed_query_counts": list(tested), "ties_counted_as_failures": True}


def check_native_transfer():
    assert DELTA == BF16_MIN / 4096
    relative_bound = Fraction(9, 250)
    assert 3 * DELTA / BF16_MIN < relative_bound**2
    # The retained nearest-FP32 lemma gives 2^(-17/2) < 1/350.
    assert Fraction(1, 2**17) < Fraction(1, 350)**2
    assert Fraction(1, 32) + Fraction(1, 350) < relative_bound < Fraction(1, 20)
    assert 128 * Fraction(1, 16)**2 <= 1
    dimensions_checked = 0
    values = (BF16_MIN, dyadic(-126), Fraction(1), 255 * dyadic(120))
    masses = (Fraction(0), dyadic(-400), dyadic(-100), DELTA, dyadic(-12),
              Fraction(1, 65), Fraction(1, 2), Fraction(1))
    for v in values:
        for mass in masses:
            for symmetric_mass in (Fraction(0), (1 - mass) / 3):
                # Values +v, -v and 0. The first two probabilities are
                # mass+symmetric_mass and symmetric_mass, respectively.
                o = mass * v
                moment = (mass + 2 * symmetric_mass) * v**2
                assert o <= moment / BF16_MIN
                for shift in (-DELTA, -DELTA / 2, 0, DELTA / 2, DELTA):
                    y = o + shift
                    x = Fraction(0) if abs(y) <= 2 * DELTA else round_fp32(y)
                    assert (x - o)**2 <= relative_bound**2 * moment
                    dimensions_checked += 1
    return {"euclidean_delta": str(DELTA), "relative_bound": str(relative_bound),
            "scalar_extreme_and_cancellation_cases": dimensions_checked}


def check_external_tape():
    # Any adaptive policy terminates on a partial revelation. Test every
    # revelation and even guessed or discarded IDs in every terminal output.
    n = 4
    checked = 0
    for probability in (Fraction(1, 4), Fraction(1, 2), Fraction(2, 3)):
        for state in product((-1, 0, 1), repeat=n):
            unread = [i for i, value in enumerate(state) if value == -1]
            completions = []
            for hidden in product((0, 1), repeat=len(unread)):
                complete = list(state)
                for address, bit in zip(unread, hidden):
                    complete[address] = bit
                hits = {i for i, value in enumerate(complete) if value}
                weight = probability**sum(hidden) * (1 - probability)**(len(hidden) - sum(hidden))
                completions.append((hits, weight))
            assert sum(weight for _, weight in completions) == 1
            for selected in product((0, 1), repeat=n):
                reported = {i for i, bit in enumerate(selected) if bit}
                hidden_misses = sum(i not in reported for i in unread)
                known_misses = sum(value == 1 and i not in reported for i, value in enumerate(state))
                loss = sum(len(hits - reported) * weight / probability for hits, weight in completions)
                assert loss == hidden_misses + known_misses / probability
                exact = sum(weight for hits, weight in completions if hits == reported)
                assert exact <= max(probability, 1 - probability)**len(unread)
                checked += 1
    probability = Fraction(1, 4)
    expected_read = sum((1 - probability)**i for i in range(n))
    expected_lost = sum(
        probability * (1 - probability)**i * (n - i - 1)
        for i in range(n)
    )
    assert expected_read == Fraction(175, 64)
    assert expected_lost == Fraction(81, 64) == n - expected_read
    return {"four_cell_terminal_states_and_lists": checked, "first_hit_read": str(expected_read),
            "first_hit_lost_ht": str(expected_lost)}


def run():
    return {
        "amplification": check_amplification(),
        "external_tape": check_external_tape(),
        "native_additive_transfer": check_native_transfer(),
        "ov_signal": check_signal(),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    print(json.dumps(run(), indent=2, sort_keys=True))
