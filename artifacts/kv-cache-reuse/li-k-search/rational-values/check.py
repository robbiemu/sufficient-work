"""Small reproducible checks of the rational-value and fixed-point construction."""

import hashlib
import json
from collections import defaultdict
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt, lcm


DIM = 128
T = 10
ETA = F(1, 512)
L_FIXTURE = 512


def power(exponent):
    return F(2) ** exponent


def input_width(num, den):
    return max(1, abs(num).bit_length(), den.bit_length())


def label(num, den):
    assert den > 0
    if not num:
        return (0, 0, 0)
    mag = abs(num)
    exponent = mag.bit_length() - den.bit_length()
    if mag < den * power(exponent):
        exponent -= 1
    shift = T - exponent
    mantissa = ((mag << shift) // den if shift >= 0
                else mag // (den << -shift))
    return (1 if num > 0 else -1, exponent, mantissa)


def representative(tag):
    sign, exponent, mantissa = tag
    return sign * mantissa * power(exponent - T)


def nearest_even(value):
    quo, rem = divmod(value.numerator, value.denominator)
    if 2 * rem > value.denominator or (2 * rem == value.denominator and quo % 2):
        quo += 1
    return quo


def pack_words(words, b):
    """Pack an unsigned LEB128 width header and 128 big-endian signed fields."""
    words = words + [0] * (DIM - len(words))
    assert len(words) == DIM
    remaining = b
    header = bytearray()
    while remaining >= 128:
        header.append(128 + remaining % 128)
        remaining //= 128
    header.append(remaining)
    width = 2 * b + 22
    modulus = 1 << width
    packed = 0
    for word in words:
        assert -modulus // 2 <= word < modulus // 2
        packed = (packed << width) | (word % modulus)
    packet = bytes(header) + packed.to_bytes((DIM * width + 7) // 8, "big")

    width_header = 0
    for i, byte in enumerate(packet):
        width_header += (byte & 127) << (7 * i)
        if byte < 128:
            break
    assert width_header == b
    payload = int.from_bytes(packet[i + 1:], "big")
    recovered = []
    for _ in words:
        payload, field = divmod(payload, modulus)
        recovered.append(field - modulus if field >= modulus // 2 else field)
    assert list(reversed(recovered)) == words and payload == 0
    return {"fixed_point_bits": width, "packet_bytes": len(packet),
            "packet_sha256": hashlib.sha256(packet).hexdigest()}


@lru_cache(maxsize=None)
def physical(deficit):
    """Outward rational endpoints for exp(-deficit/sqrt(128))."""
    assert deficit >= 0
    if deficit == 0:
        return F(1), F(1)
    scale = 1 << 320
    root = isqrt(DIM * scale**2)
    lo_arg = -deficit * scale / root
    hi_arg = -deficit * scale / (root + 1)
    with localcontext() as ctx:
        ctx.prec = 100
        ctx.rounding = ROUND_FLOOR
        lo = Decimal(lo_arg.numerator) / Decimal(lo_arg.denominator)
        ctx.rounding = ROUND_CEILING
        hi = Decimal(hi_arg.numerator) / Decimal(hi_arg.denominator)
        # Decimal.exp is correctly rounded. One further representable number
        # in each direction brackets the true exponential of each endpoint.
        low = F(ctx.next_minus(lo.exp()))
        high = F(ctx.next_plus(hi.exp()))
    assert 0 < low <= high <= 1
    return low, high


def ceil_fraction(value):
    return -(-value.numerator // value.denominator)


def mass(entries, levels, coefficients, direction):
    """A legal relative count oracle, exact on full and empty cuts."""
    population = sum(count for _, count in entries)
    starts = defaultdict(int)
    for cut, count in entries:
        starts[cut] += count
    active = changed = 0
    result = F(0)
    for cut, coefficient in zip(levels, coefficients):
        active += starts[cut]
        estimate = F(active)
        if 0 < active < population:
            estimate = min(F(population), active * (1 + direction * ETA))
        assert 0 <= estimate <= population and abs(estimate - active) <= ETA * active
        changed += estimate != active
        result += coefficient * estimate
    return result, changed


def ceiling_sqrt(value):
    lower = isqrt(value.numerator // value.denominator)
    return lower if lower**2 == value else lower + 1


def fixture(rows, mode="exact"):
    """Keys and query realize the given rational dot deficits. Pad values with zeros."""
    assert min(gap for _, gap, _ in rows) == 0
    n = sum(m for m, _, _ in rows)
    p = n.bit_length() + 32
    b = max(input_width(v.numerator, v.denominator) for _, _, row in rows for v in row)
    channels = len(rows[0][2])
    assert 1 <= channels <= DIM
    table = [defaultdict(list) for _ in range(channels)]
    all_rows = []
    den_lo = den_hi = energy_lo = F(0)
    num_lo = [F(0)] * channels
    num_hi = [F(0)] * channels
    for m, gap, row in rows:
        assert m > 0 and len(row) == channels
        wlo, whi = physical(gap)
        den_lo += m * wlo
        den_hi += m * whi
        energy_lo += m * wlo * sum(v * v for v in row)
        cut = max(1, ceil_fraction(32 * gap))
        all_rows.append((cut, m))
        for k, v in enumerate(row):
            table[k][label(v.numerator, v.denominator)].append((cut, m))
            left, right = sorted((m * wlo * v, m * whi * v))
            num_lo[k] += left
            num_hi[k] += right

    # This oracle depends only on the incidence count in a group. Counts are
    # constant between these cuts, so their coefficient differences telescope.
    levels = sorted({cut for cut, _ in all_rows if cut <= 512 * p})
    staircase = []
    for cut in levels:
        lo, hi = physical(F(cut, 32))
        assert (lo * 2**p) // 1 == (hi * 2**p) // 1
        staircase.append(F((lo * 2**p) // 1, 2**p))
    coefficients = [left - right for left, right in zip(staircase, staircase[1:] + [0])]
    assert min(coefficients) >= 0
    den, changed = mass(all_rows, levels, coefficients, -int(mode != "exact"))
    assert den > 0 and (den * L_FIXTURE * 2**p).denominator == 1
    step = power(-b - 20)
    limit = power(b)
    words = []
    unrounded = []
    clamped = 0
    for groups in table:
        num = F(0)
        for tag, entries in groups.items():
            direction = 0 if mode == "exact" else (1 if mode == "outward" else tag[0])
            estimate, count = mass(entries, levels, coefficients, direction)
            changed += count
            num += representative(tag) * estimate
        assert (num * L_FIXTURE * 2**p * 2**(b + T)).denominator == 1
        y = num / den
        unrounded.append(y)
        z = min(limit, max(-limit, y))
        clamped += z != y
        word = nearest_even(z / step)
        assert abs(word) <= 2**(2 * b + 20) and abs(word * step - z) <= step / 2
        words.append(word)

    def certified_error_ppm(vector, tolerance):
        error_sq = F(0)
        for k, x in enumerate(vector):
            corners = [u / v for u in (num_lo[k], num_hi[k]) for v in (den_lo, den_hi)]
            error_sq += max(abs(x - min(corners)), abs(x - max(corners))) ** 2
        if energy_lo == 0:
            assert error_sq == 0 and all(not v for _, _, row in rows for v in row)
            return 0
        relative_sq = error_sq * den_hi / energy_lo
        assert relative_sq < tolerance**2
        return ceiling_sqrt(10**12 * relative_sq)

    return {"n": n, "value_width": b, "nonexact_count_calls": changed,
            "clamped_coordinates": clamped, "issued_integers_before_zero_padding": words,
            "unrounded_error_over_rms_upper_ppm": certified_error_ppm(unrounded, F(9, 1000)),
            "word_error_over_rms_upper_ppm": certified_error_ppm([k * step for k in words],
                                                                 F(19, 1000)),
            **pack_words(words, b)}


def flat_bit(n, ones, sign=1):
    return fixture([(n - ones, F(0), (F(0),)), (ones, F(0), (F(sign),))])


def labels_and_appends():
    cases = 0
    for exponent in (-191, -24, -1, 0, 1, 25, 197):
        for edge in (1024, 1025, 1615, 2047, 2048):
            for off in (-1, 0, 1):
                for sign in (-1, 1):
                    v = sign * (F(edge, 1024) + F(off, 1 << 39)) * power(exponent)
                    tag = label(v.numerator, v.denominator)
                    width = input_width(v.numerator, v.denominator)
                    assert -width <= tag[1] < width and 2**T <= tag[2] < 2**(T+1)
                    assert power(tag[1]) <= abs(v) < power(tag[1] + 1)
                    rep = representative(tag)
                    assert rep * v > 0 and 0 <= abs(v) - abs(rep) < power(tag[1] - T)
                    assert abs(rep - v) <= abs(v) / 2**T
                    cases += 1
    before = [(1, 3), (2, 6), (-7, 11), (0, 1), (4097, 4095)]
    added = [(2**240 + 31, 13), (-1, 2**199 + 9), (2**180, 3 * 2**180)]
    tags = [label(*parts) for parts in before]
    new = [label(*parts) for parts in before + added]
    previous = max(input_width(*parts) for parts in before)
    current = max(input_width(*parts) for parts in before + added)
    assert tags == new[:len(tags)] and tags[0] == tags[1] == new[-1]
    assert current > previous and len(set(new)) > len(set(tags))
    for tag in tags:
        rep = representative(tag)
        old_integer = rep * power(previous + T)
        new_integer = rep * power(current + T)
        assert old_integer.denominator == new_integer.denominator == 1
        assert new_integer == old_integer * power(current - previous)
    return {"edge_cases": cases, "old_width": previous, "new_width": current,
            "old_labels": len(set(tags)), "new_labels": len(set(new)),
            "same_unreduced_label": list(tags[0])}


def coprime_values():
    primes = []
    for k in range(65537, 66537, 2):
        if all(k % i for i in range(2, isqrt(k) + 1)):
            primes.append(k)
        if len(primes) == 24:
            break
    assert len(primes) == 24
    b = max(k.bit_length() for k in primes)
    tags = {label(1, k) for k in primes}
    dyadic = 2**(b + T)
    for tag in tags:
        assert (representative(tag) * dyadic).denominator == 1
    original_lcm = lcm(*primes)
    assert original_lcm.bit_length() > 10 * dyadic.bit_length() and len(tags) < len(primes)
    return {"input_denominators": len(primes), "observed_labels": len(tags),
            "source_lcm_bits_in_truth_oracle": original_lcm.bit_length(),
            "common_representative_denominator_bits": dyadic.bit_length(),
            "flat_attention": fixture([(1, F(0), (F(1, k),)) for k in primes])}


def additive_and_constants():
    a = F(1, 256)
    lam = power(-31)
    rho = power(-10) + (a + power(-15) + 2 * ETA) / ((1 - ETA) * (1 - a - lam))
    assert power(-15)**2 > lam and rho < F(9, 1000)
    assert 2 * F(9, 1000) + power(-10) < F(19, 1000)
    offsets = (F(-1, 4), F(-1, 8), F(0), F(1, 8), F(1, 4))
    objectives = [F(k, 4) + F(e, 2**22) for k in range(-16, 17) for e in (-1, 0, 1)]
    maximum = F(0)
    for o in objectives:
        for error in offsets:
            x = nearest_even(o + error)
            assert x == round(o + error)
            if o == 0:
                assert x == 0
            else:
                ratio = (x - o)**2 / abs(o)  # units s = 1
                assert ratio <= F(9, 4)
                maximum = max(maximum, ratio)
    assert maximum > F(224, 100)
    return {"unrounded_relative_upper": str(rho),
            "rounded_relative_upper": str(2 * rho + power(-10)),
            "additive_scalar_tests": len(objectives) * len(offsets),
            "largest_additive_squared_error_over_s_abs_o": str(maximum)}


def main():
    huge = F(2**200 - 1)
    mixed = (F(1, 3), huge / 5, F(-1, 257))
    opposite = tuple(-v for v in mixed)
    nonflat = fixture([(65, F(0), mixed), (65, F(1, 32), opposite),
                       (4, F(5, 3), mixed), (3, F(1, 32) + power(-45), opposite),
                       (2, F(7, 4), (F(17, 31), huge / 19, F(3, 263))),
                       (1, F(1000), (F(1, 521), huge, F(37, 541)))], "signed")
    assert nonflat["nonexact_count_calls"] > 0
    clipped = fixture([(512, F(0), (huge, -huge)), (512, F(1000), (huge, -huge))],
                      "outward")
    assert clipped["clamped_coordinates"] == 2 and clipped["nonexact_count_calls"] > 0
    cancel = fixture([(17, F(0), (huge,)), (17, F(0), (-huge,))])
    assert cancel["issued_integers_before_zero_padding"] == [0]
    tiny = fixture([(2**100 - 1, F(0), (F(0),)), (1, F(0), (power(-200),))])
    assert tiny["issued_integers_before_zero_padding"] == [0]
    tiny_single = fixture([(1, F(0), (power(-200),))])
    assert tiny_single["issued_integers_before_zero_padding"] == [2**21]
    assert tiny_single["word_error_over_rms_upper_ppm"] == 0
    zeros = fixture([(5, F(0), (F(0), F(0))), (2, F(2, 3), (F(0), F(0)))], "signed")
    ties = []
    for sign in (-1, 1):
        for ones, expected in ((1, 0), (3, 2), (5, 2), (7, 4)):
            record = flat_bit(2**22, ones, sign)
            word = record["issued_integers_before_zero_padding"][0]
            assert word == sign * expected
            ties.append(word)
    boundary = [flat_bit(2**21, count)["issued_integers_before_zero_padding"][0]
                for count in (1023, 1024, 1025)]
    assert boundary == [1023, 1024, 1025]
    return {"constants_and_additive_transfer": additive_and_constants(),
            "labels_and_appends": labels_and_appends(), "coprime_sources": coprime_values(),
            "nonflat_signed_cancellation": nonflat, "huge_clamp": clipped,
            "flat_exact_cancellation": cancel, "rare_positive_rms": tiny,
            "below_binary32_single_row": tiny_single, "zero_rms": zeros,
            "signed_halfway_words": ties, "words_across_a_over_1024": boundary}


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=2))
