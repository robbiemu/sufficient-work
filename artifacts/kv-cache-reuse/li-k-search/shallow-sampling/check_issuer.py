"""Exact arithmetic fixtures for relative-count normalization and native output."""

import json
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt


ETA = F(1, 512)
ALPHA = F(1, 256)
TAIL = F(1, 2**31)
DEN_LOWER = (1 - ETA) * (1 - ALPHA - TAIL)
WORK_BITS = 192
WORK_SCALE = 2**WORK_BITS


def floor_fraction(x):
    return x.numerator // x.denominator


def ceil_fraction(x):
    return -floor_fraction(-x)


def round_enclosure(lo, hi):
    return F(floor_fraction(lo * WORK_SCALE), WORK_SCALE), F(
        ceil_fraction(hi * WORK_SCALE), WORK_SCALE
    )


@lru_cache(maxsize=None)
def exp_negative(x):
    """Rigorous enclosure of exp(-x) by scaling and alternating Taylor sums."""
    assert x >= 0
    if x == 0:
        return F(1), F(1)
    if x >= WORK_BITS:
        return F(0), F(1, WORK_SCALE)
    divisor = 1
    while x > divisor:
        divisor *= 2
    small = x / divisor
    term = F(1)
    partial = F(1)
    for k in range(1, 61):
        term *= -small / k
        partial += term
    # Degree 60 gives an upper bound; degree 61 gives a lower bound.
    lo, hi = round_enclosure(partial - term * small / 61, partial)
    while divisor > 1:
        lo, hi = round_enclosure(lo * lo, hi * hi)
        divisor //= 2
    assert 0 <= lo <= hi <= 1
    return lo, hi


@lru_cache(maxsize=None)
def physical_weight(deficit):
    root = isqrt(128 * WORK_SCALE**2)
    root_lo, root_hi = F(root, WORK_SCALE), F(root + 1, WORK_SCALE)
    assert root_lo**2 < 128 < root_hi**2
    lower, _ = exp_negative(deficit / root_lo)
    _, upper = exp_negative(deficit / root_hi)
    return lower, upper


def step_weight(deficit, p):
    bin_index = max(1, ceil_fraction(32 * deficit))
    if bin_index > 512 * p:
        return F(0)
    lo, hi = physical_weight(F(bin_index, 32))
    scale = 2**p
    left, right = floor_fraction(scale * lo), floor_fraction(scale * hi)
    # The exact floor is certified on these selected bins, so the chosen
    # coefficients occur in one monotone sequence across all omitted bins.
    assert left == right
    return F(left, scale)


def word_value(bits):
    assert 0 <= bits < 2**32
    sign = -1 if bits & (1 << 31) else 1
    fraction = bits & ((1 << 23) - 1)
    exponent = (bits >> 23) & 255
    assert exponent < 255
    if exponent == 0:
        return sign * fraction * F(2)**-149
    return sign * (2**23 + fraction) * F(2)**(exponent-150)


def bf_value(bits):
    assert 0 <= bits < 2**16
    return word_value(bits << 16)


def nearest_word(value):
    if value == 0:
        return 0
    sign_bit = (1 << 31) if value < 0 else 0
    target = abs(value)
    low, high = 0, 0x7F7FFFFF
    assert target <= word_value(high)
    while low < high:
        mid = (low + high) // 2
        if word_value(mid) < target:
            low = mid + 1
        else:
            high = mid
    upper = low
    lower = max(0, upper - 1)
    lower_gap = target - word_value(lower)
    upper_gap = word_value(upper) - target
    if lower_gap < upper_gap or (lower_gap == upper_gap and lower % 2 == 0):
        return sign_bit | lower
    return sign_bit | upper


def count_check():
    cases = nonzero_error = 0
    for r in (2, 3, 7, 11):
        for eta in (F(1, 2), F(1, 16), ETA):
            sample = 192 * r
            m = 64 * sample + 31
            delta = eta / (2 * r)
            for s in (sample // r + 1, sample // 2 + 2, sample - 1, sample):
                estimate = F(m*s, sample)
                lo = max(0, ceil_fraction(estimate - m*delta))
                hi = min(m, floor_fraction(estimate + m*delta))
                for true_count in {lo, hi, (lo+hi)//2}:
                    assert abs(F(s, sample)-F(true_count, m)) <= delta
                    assert abs(estimate-true_count) <= eta*true_count
                    nonzero_error += estimate != true_count
                    cases += 1
    # The two identical true counts may have estimates in reverse order.
    true_count = 1000
    first = true_count * (1 + ETA)
    second = true_count * (1 - ETA)
    assert second-first < 0
    true_weight = F(3, 4) * true_count
    step = F(1, 4)*first + F(1, 2)*second
    assert abs(step-true_weight) <= ETA*true_weight
    return {
        "dense_cases": cases, "cases_with_nonzero_count_error": nonzero_error,
        "negative_approximate_bin": str(second-first),
        "positive_sum": str(step), "true_step_mass": str(true_weight),
    }


def ceiling_sqrt(x):
    low = isqrt(x.numerator // x.denominator)
    return low if low*low == x else low + 1


def native_fixture(groups, mode):
    """Groups are (multiplicity, rational dot deficit, vector of BF16 words)."""
    n = sum(count for count, _, _ in groups)
    width = len(groups[0][2])
    p = n.bit_length() + 32
    table = [defaultdict(F) for _ in range(width)]
    den_lo = den_hi = F(0)
    energy_lo = F(0)
    num_lo = [F(0)] * width
    num_hi = [F(0)] * width
    step_den = F(0)
    bins = set()
    for count, deficit, words in groups:
        cut = max(1, ceil_fraction(32*deficit))
        bins.add(cut if cut <= 512*p else "tail")
        wlo, whi = physical_weight(deficit)
        g = step_weight(deficit, p)
        assert 0 <= g <= wlo and whi - g <= ALPHA*wlo + F(2, 2**p)
        step_den += count * g
        den_lo += count * wlo
        den_hi += count * whi
        vals = tuple(map(bf_value, words))
        energy_lo += count * wlo * sum(v*v for v in vals)
        for t, (word, val) in enumerate(zip(words, vals)):
            table[t][word] += count*g
            left, right = sorted((count*wlo*val, count*whi*val))
            num_lo[t] += left
            num_hi[t] += right
    assert den_lo >= 1
    # These allowed local multiplicative errors can differ between values
    # and the all-row counter. The exact comparison is worst-directional.
    den_hat = step_den if mode == "exact" else (1-ETA)*step_den
    upper = den_hat / DEN_LOWER
    assert den_hi <= upper < F(33,32)*den_lo
    largest = bf_value(0x7F7F)
    issued = []
    clamped = 0
    err2 = F(0)
    for t in range(width):
        num_hat = F(0)
        for word, mass in table[t].items():
            value = bf_value(word)
            scale = F(1)
            if mode != "exact":
                scale += ETA if value >= 0 else -ETA
            num_hat += value * mass * scale
        candidate = num_hat / den_hat
        finite = min(largest, max(-largest, candidate))
        clamped += finite != candidate
        issued.append(nearest_word(finite))
        value = word_value(issued[-1])
        ratios = [a/b for a in (num_lo[t], num_hi[t]) for b in (den_lo, den_hi)]
        err2 += max((value-min(ratios))**2, (value-max(ratios))**2)
    if energy_lo:
        relative_square = err2 * den_hi / energy_lo
        assert relative_square < F(19, 1000)**2
        ppm = ceiling_sqrt(relative_square * 10**12)
    else:
        assert all(bf_value(word) == 0 for _, _, words in groups for word in words)
        assert all(word_value(word) == 0 for word in issued)
        ppm = 0
    return {
        "row_count": n, "occupied_bins_including_tail": len(bins),
        "clamped_coordinates": clamped, "fp32_words": [f"0x{x:08x}" for x in issued],
        "certified_error_over_rms_ppm_upper": ppm,
    }


def fixed_constants():
    pre_round = (ALPHA + F(1, 2**15) + 2*ETA) / DEN_LOWER
    post_round = 2*pre_round + F(1, 350)
    upper_ratio = (1+ETA) / DEN_LOWER
    assert F(1, 2**15)**2 > TAIL
    assert F(1, 350)**2 > F(1, 2**17)
    assert upper_ratio < F(33,32)
    assert post_round < F(19,1000)
    cases = crossed = 0
    for heads in (1, 3, 17):
        budget = heads * 2**18
        for exponent in range(-6, 7):
            pivot = F(2)**exponent
            for relative in (1-2*ETA, 1-ETA, F(1), 1+ETA):
                mass = budget * pivot * relative
                for upper in (mass, mass*upper_ratio):
                    target = upper / budget
                    power = target.numerator.bit_length() - target.denominator.bit_length()
                    tau = F(2)**power
                    if tau < target:
                        tau *= 2
                    assert target <= tau < 2*target
                    assert mass/budget <= tau < F(33,16)*mass/budget
                    crossed += mass/budget <= pivot < tau
                    cases += 1
    assert crossed > 0
    return {
        "native_error_upper": str(post_round), "normalizer_factor_upper": str(upper_ratio),
        "threshold_cases": cases, "raised_across_power_boundary": crossed,
    }


if __name__ == "__main__":
    fixtures = {
        "cancellation": ([
            (127, F(0), (0x3F80, 0x4000, 0x0001)),
            (128, F(1,32), (0xBF80, 0xC000, 0x8001)),
            (7, F(1,32)+F(1,2**40), (0x3F00, 0xBF00, 0x8000)),
            (4, F(7,3), (0x4000, 0x3F00, 0x0001)),
        ], "adversarial"),
        "tail_large_value": ([
            (31, F(0), (0x3F80, 0xBF80)),
            (8, F(1000), (0x7F7F, 0xFF7F)),
            (1, F(15,2), (0x3FA0, 0xC020)),
        ], "adversarial"),
        "clamp_at_maximum": ([(17, F(0), (0x7F7F,))], "adversarial"),
        "zero_words": ([
            (1, F(0), (0x0000, 0x8000)), (2, F(1,3), (0x8000, 0x0000)),
        ], "adversarial"),
        "subnormal_tie": ([
            (2**17-1, F(0), (0x0000,)), (1, F(0), (0x0001,)),
        ], "exact"),
        "subnormal_above_tie": ([
            (2**17-1, F(0), (0x0000,)), (1, F(0), (0x0001,)),
        ], "adversarial"),
        "negative_subnormal_tie": ([
            (2**17-1, F(0), (0x0000,)), (1, F(0), (0x8001,)),
        ], "exact"),
        "negative_subnormal_underflow": ([
            (2**18-1, F(0), (0x0000,)), (1, F(0), (0x8001,)),
        ], "exact"),
    }
    native = {key: native_fixture(rows, mode) for key, (rows, mode) in fixtures.items()}
    assert native["clamp_at_maximum"]["clamped_coordinates"] == 1
    assert native["subnormal_tie"]["fp32_words"] == ["0x00000000"]
    assert native["subnormal_above_tie"]["fp32_words"] == ["0x00000001"]
    assert native["negative_subnormal_tie"]["fp32_words"] == ["0x80000000"]
    assert native["negative_subnormal_underflow"]["fp32_words"] == ["0x80000000"]
    print(json.dumps({"relative_count": count_check(), "constants": fixed_constants(),
                      "native": native}, sort_keys=True, indent=2))
