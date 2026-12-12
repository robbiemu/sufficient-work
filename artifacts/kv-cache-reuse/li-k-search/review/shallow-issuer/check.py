"""Independent finite checks for the relative-count attention issuer."""

import json
import runpy
import struct
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
AUTHOR = HERE.parents[1] / "shallow-sampling"
ETA = F(1, 512)
ALPHA = F(1, 256)
LAMBDA_MAX = F(1, 2**31)
DEN_FACTOR = (1 - ETA) * (1 - ALPHA - LAMBDA_MAX)
GUARD = 2**224
BF_UNIT = F(1, 2**133)
BF_MAX = 255 * F(2)**120


def ceil(x):
    return -(-x.numerator // x.denominator)


def sqrt_upper(x, bits=50):
    scale = 2**bits
    y = isqrt(x.numerator * scale**2 // x.denominator)
    return F(y + (y*y*x.denominator < x.numerator*scale**2), scale)


def two_power_ceiling(x):
    e = x.numerator.bit_length() - x.denominator.bit_length()
    candidate = F(2)**e
    return candidate if candidate >= x else 2*candidate


def bf_value(word):
    magnitude = word & 0x7fff
    exponent, fraction = divmod(magnitude, 128)
    assert exponent < 255
    units = fraction if exponent == 0 else (128 + fraction) << (exponent - 1)
    return (-units if word & 0x8000 else units) * BF_UNIT


def fp_value(word):
    magnitude = word & 0x7fffffff
    exponent, mantissa = divmod(magnitude, 2**23)
    assert exponent < 255
    units = mantissa if exponent == 0 else (2**23 + mantissa) << (exponent - 1)
    return (-units if word >> 31 else units) * F(2)**-149


def round_word(x):
    """Choose the exponent bin and round its significand by integer divmod."""
    if x == 0:
        return 0
    sign = 0x80000000 if x < 0 else 0
    x = abs(x)
    e = x.numerator.bit_length() - x.denominator.bit_length()
    if F(2)**e > x:
        e -= 1
    quantum = F(2)**max(-149, e - 23)
    scaled = x / quantum
    sig, rem = divmod(scaled.numerator, scaled.denominator)
    if 2*rem > scaled.denominator or (2*rem == scaled.denominator and sig & 1):
        sig += 1
    if e < -126:
        return sign | sig
    if sig == 2**24:
        e += 1
        sig //= 2
    if e > 127:
        return sign | 0x7f800000
    return sign | ((e + 127) << 23) | (sig - 2**23)


def conversion_checks():
    published = runpy.run_path(str(AUTHOR / "check_issuer.py"))["nearest_word"]
    finite_bf = 0
    for word in range(2**16):
        if word & 0x7f80 == 0x7f80:
            continue
        finite_bf += 1
        value = bf_value(word)
        expected = 0 if value == 0 else word << 16
        assert round_word(value) == published(value) == expected
    midpoint_cases = 0
    ranks = {0, 1, 2, 3, 0x7f7effff}
    for exponent in range(1, 255):
        start = exponent << 23
        ranks.update((start-2, start-1, start, start+1))
    for rank in sorted(r for r in ranks if 0 <= r < 0x7f7f0000):
        left, right = fp_value(rank), fp_value(rank+1)
        # Quarter-, half-, and three-quarter points are exactly representable in binary64.
        for quarter in (1, 2, 3):
            magnitude = (left*(4-quarter) + right*quarter) / 4
            wanted = rank + (quarter > 2 or (quarter == 2 and rank & 1))
            for sign in (1, -1):
                value = sign*magnitude
                expected = wanted | (0x80000000 if sign < 0 else 0)
                assert F(float(value)) == value
                hardware = int.from_bytes(struct.pack(">f", float(value)), "big")
                assert published(value) == round_word(value) == hardware == expected
                midpoint_cases += 1
    # A sub-binary64 perturbation at a midpoint detects accidental double rounding.
    half = (fp_value(0x3f800000) + fp_value(0x3f800001)) / 2
    tiny = F(1, 2**1100 + 3)
    for sign in (1, -1):
        for direction in (-1, 1):
            x = sign*(half + direction*tiny)
            expected = (0x3f800000 + (direction > 0)) | (0x80000000 if sign < 0 else 0)
            assert published(x) == round_word(x) == expected
    assert round_word(BF_MAX) == 0x7f7f0000
    unclamped = F(2)**128 - F(2)**103
    assert round_word(unclamped) == 0x7f800000
    assert round_word(-unclamped) == 0xff800000
    for x in (unclamped, -unclamped, F(2)**400, -F(2)**400):
        clamped = min(BF_MAX, max(-BF_MAX, x))
        assert published(clamped) == round_word(clamped)
    signed_zero = {}
    for rows in (2**17, 2**18):
        target = -BF_UNIT / rows
        word = round_word(target)
        assert published(target) == word == 0x80000000
        signed_zero[str(rows)] = f"0x{word:08x}"
    return {
        "all_finite_bf16_words": finite_bf,
        "quarter_and_midpoint_comparisons": midpoint_cases,
        "sub_binary64_midpoint_perturbations": 4,
        "negative_flat_mean_fp32": signed_zero,
        "positive_fp32_overflow_midpoint_after_bf16_clamp": "0x7f7f0000",
    }


def exp_positive_partial(x):
    """Positive series; the decreasing ratio bounds the whole unsummed tail."""
    assert 0 <= x <= 1
    term = total = F(1)
    for k in range(1, 27):
        term *= x/k
        total += term
    remainder = term*x/27 / (1-x/28)
    return total, total + remainder


@lru_cache(maxsize=None)
def unit_exp_range(deficit):
    """Bound exp(-deficit/sqrt(128)) using reciprocal positive Taylor sums."""
    assert 0 <= deficit <= F(1, 64)
    # 1/sqrt(128) = sqrt(2)/16.
    root = isqrt(2*GUARD**2)
    low_x = deficit * F(root, 16*GUARD)
    high_x = deficit * F(root+1, 16*GUARD)
    low_pos, _ = exp_positive_partial(low_x)
    _, high_pos = exp_positive_partial(high_x)
    return (GUARD*high_pos.denominator // high_pos.numerator,
            ceil(GUARD/low_pos))


@lru_cache(maxsize=6)
def coefficient_grid(p):
    last = 512*p
    base_lo, base_hi = unit_exp_range(F(1, 64))
    low = high = GUARD
    coefficient = [2**p]
    half_ranges = [(low, high)]
    raised_before_repair = repaired = 0
    previous_raw = 2**p
    for half in range(1, 2*last+9):
        low = low * base_lo // GUARD
        high = -(-high * base_hi // GUARD)
        half_ranges.append((low, high))
        if half % 2 or half > 2*last:
            continue
        j = half // 2
        # Alternate two valid downward enclosures. The old minimum can then matter.
        raw = max(0, (4*low*2**p - (3*GUARD if j % 2 else 0)) // (4*GUARD))
        raised_before_repair += raw > previous_raw
        previous_raw = raw
        value = min(coefficient[-1], raw)
        repaired += value < raw
        assert 0 <= value*GUARD <= low*2**p <= high*2**p <= (value+2)*GUARD
        coefficient.append(value)
    assert len(coefficient) == last+1 and raised_before_repair and repaired
    coefficient.append(0)
    differences = [coefficient[j]-coefficient[j+1] for j in range(1, last+1)]
    assert min(differences) >= 0 and sum(differences) == coefficient[1]
    return coefficient, differences, half_ranges, raised_before_repair, repaired


def original_weight(deficit, half_ranges):
    complete = int(64*deficit)
    remainder = deficit - F(complete, 64)
    base_lo, base_hi = half_ranges[complete]
    unit_lo, unit_hi = unit_exp_range(remainder)
    return F(base_lo*unit_lo, GUARD**2), F(base_hi*unit_hi, GUARD**2)


def local_tree_check():
    r, sample_size = 4, 12288
    rows = sample_size + 3
    delta = ETA/(2*r)
    assert F(3, rows) < delta  # Total variation, attained by the omitted three.
    cutoff = sample_size//r
    def estimate(count, sample_count):
        # Four contiguous assigned children, all raw. The sparse answer is exact.
        return F(rows*sample_count, sample_size) if sample_count > cutoff else F(count)
    worst_relative = F(0)
    dense = ties = 0
    for prefix in range(rows+1):
        s = max(0, prefix-3)
        for count, hits in ((prefix, s), (rows-prefix, sample_size-s)):
            answer = estimate(count, hits)
            dense += hits > cutoff
            ties += hits == cutoff
            assert abs(F(hits, sample_size)-F(count, rows)) <= delta
            assert abs(answer-count) <= ETA*count
            assert sample_size % answer.denominator == 0
            if count:
                worst_relative = max(worst_relative, abs(answer-count)/count)
    left_count, right_count = cutoff+3, cutoff+4
    left = estimate(left_count, cutoff)
    right = estimate(right_count, cutoff+1)
    assert left == left_count and right < left and right_count > left_count
    p = rows.bit_length()+32
    coefficients, differences, _, rises, repairs = coefficient_grid(p)
    cut_sum = ordinary_bin_sum = F(0)
    previous = F(0)
    for j, diff in enumerate(differences, 1):
        count = min(j+1, rows)  # row i has deficit (i-1)/32.
        value = estimate(count, max(0, count-3))
        cut_sum += diff*value
        ordinary_bin_sum += coefficients[j]*(value-previous)
        previous = value
    direct = sum(coefficients[max(1, i-1)] for i in range(1, rows+1))
    assert ordinary_bin_sum == cut_sum
    assert abs(cut_sum-direct) <= ETA*direct
    return {
        "sample": sample_size, "rows": rows, "oriented_prefix_queries": 2*(rows+1),
        "dense_queries": dense, "at_sparse_boundary": ties,
        "maximum_relative_count_error": str(worst_relative),
        "uniform_discrepancy_upper": str(F(3, rows)),
        "adjacent_true_counts": [left_count, right_count],
        "adjacent_estimates": [str(left), str(right)],
        "signed_estimated_bin": str(right-left),
        "relative_step_mass_error": str(abs(cut_sum-direct)/direct),
        "all_coefficients_checked": len(differences),
        "upward_steps_before_repair": rises, "repaired_coefficients": repairs,
    }


def weighted_counts(histogram, coefficients, differences, p, mode):
    """Stress any admissible local count errors; counts use a common denominator."""
    count = estimate_units = 0
    rows = sum(histogram.values())
    for j, diff in enumerate(differences, 1):
        count += histogram.get(j, 0)
        # Full and empty ranges are exact in an actual tree.
        sign = 0 if count in (0, rows) else mode
        units = (512+sign)*count
        estimate_units += units*diff
    result = F(estimate_units, 512*2**p)
    direct = sum(number*coefficients[j] for j, number in histogram.items()
                 if j <= len(differences)) * F(1, 2**p)
    assert abs(result-direct) <= ETA*direct
    assert (512*2**p) % result.denominator == 0
    return result


def output_fixture(records, direction, perturbation):
    n = sum(count for count, _, _ in records)
    p = n.bit_length()+32
    coef, diff, half_ranges, _, _ = coefficient_grid(p)
    # Physical 128-D keys and a rational query with cancellation of huge terms.
    correction = F(2**357+7, 3**47)
    offset = F(2**260+3, 5**31)
    q = (direction*F(3,7), direction*F(-5,11)) + (F(0),)*126
    keys = [(F(7,3)*(offset+correction-deficit), F(11,5)*correction) + (F(0),)*126
            for _, deficit, _ in records]
    scores = [sum(a*b for a, b in zip(q, key, strict=True)) for key in keys]
    assert scores == [direction*(offset-deficit) for _, deficit, _ in records]
    maximum = max(scores)
    groups = []
    den_lo = den_hi = energy_lo = F(0)
    histogram = Counter()
    for (count, _, vector), score in zip(records, scores, strict=True):
        deficit = maximum-score
        j = max(1, ceil(32*deficit))
        assert len(vector) == 128
        if j <= len(diff):
            assert score >= maximum-F(j, 32)
            if j > 1:
                assert score < maximum-F(j-1, 32)
        lo, hi = original_weight(deficit, half_ranges)
        step = F(coef[j], 2**p) if j <= len(diff) else F(0)
        assert step <= lo <= hi and hi-step <= ALPHA*lo + F(2, 2**p)
        den_lo += count*lo
        den_hi += count*hi
        values = tuple(map(bf_value, vector))
        energy_lo += count*lo*sum(v*v for v in values)
        histogram[j] += count
        groups.append((count, j, vector, lo, hi))
    assert perturbation in ("exact", "cancellation", "outward")
    denominator = weighted_counts(histogram, coef, diff, p, -int(perturbation != "exact"))
    assert DEN_FACTOR*den_hi < denominator <= (1+ETA)*den_lo
    upper = denominator / DEN_FACTOR
    assert den_hi <= upper < F(33,32)*den_lo
    for h in (1, 11):
        budget = h*2**18
        tau = two_power_ceiling(upper/budget)
        assert den_hi/budget <= tau < F(33,16)*den_lo/budget
    cache = {}
    error2 = F(0)
    clamped = 0
    emitted = []
    for t in range(128):
        coordinate = tuple(row[2][t] for row in groups)
        if coordinate not in cache:
            buckets = {}
            num_lo = num_hi = approx = F(0)
            for (count, j, _, lo, hi), word in zip(groups, coordinate, strict=True):
                val = bf_value(word)
                low, high = sorted((count*val*lo, count*val*hi))
                num_lo += low
                num_hi += high
                buckets.setdefault(word, Counter())[j] += count
            for word, counts in buckets.items():
                val = bf_value(word)
                sign = {"exact": 0, "cancellation": 1 if val > 0 else -1,
                        "outward": 1}[perturbation]
                approx += val * weighted_counts(counts, coef, diff, p, sign)
            assert (512*2**(p+133)) % approx.denominator == 0
            candidate = approx / denominator
            limited = min(BF_MAX, max(-BF_MAX, candidate))
            word = round_word(limited)
            target_interval = [v/d for v in (num_lo, num_hi) for d in (den_lo, den_hi)]
            squared = max((fp_value(word)-x)**2 for x in target_interval)
            cache[coordinate] = (word, limited != candidate, squared)
        word, changed, squared = cache[coordinate]
        clamped += changed
        emitted.append(word)
        error2 += squared
    if energy_lo:
        relative2 = error2*den_hi/energy_lo
        assert relative2 < F(19,1000)**2
        ppm = ceil(10**6*sqrt_upper(relative2))
    else:
        assert error2 == 0 and all(word == 0 for word in emitted)
        ppm = 0
    return {
        "rows": n, "coordinates": len(emitted), "distinct_coordinate_patterns": len(cache),
        "word_prefix": [f"0x{x:08x}" for x in emitted[:4]],
        "clamped_coordinates": clamped, "certified_rms_error_ppm_upper": ppm,
        "empty_last_bins_or_tail": sum(j > len(diff) or coef[j] == 0 for _, j, *rest in groups),
    }


def vector_checks():
    zero = (0,)*128
    mixing = (0x3f80, 0xc000, 0x8001, 0x007f, 0x7f7f, 0x8000, 0x7f7e, 0xbf80)*16
    opposite = tuple(x ^ 0x8000 for x in mixing)
    n = 174
    p = n.bit_length()+32
    endpoint = F(512*p,32)
    epsilon = F(1, 2**311+19)
    records = [
        (35, F(0), mixing), (34, F(0), opposite),
        (18, F(1,32)-epsilon, mixing), (19, F(1,32), opposite),
        (22, F(1,32)+epsilon, mixing), (21, F(3,64), opposite),
        (12, endpoint+F(1,64), mixing), (13, endpoint+F(1,64), opposite),
    ]
    assert sum(row[0] for row in records) == n
    output = {}
    output["first_query"] = output_fixture(records, +1, "cancellation")
    direction = -1 if int(output["first_query"]["word_prefix"][0], 16) < 0x80000000 else 1
    assert direction == -1
    output["query_selected_from_first_word"] = output_fixture(records, direction, "cancellation")
    output["exact_small_counter"] = output_fixture(records, +1, "exact")
    # Only large tail values are nonzero. They receive zero mathematical step mass.
    tiny_n = 10
    tail = F(512*(tiny_n.bit_length()+32),32) + F(1,64)
    tail_records = [(1, F(0), zero), (9, tail, (0xff7f,)*128)]
    output["only_nonzero_values_in_tail"] = output_fixture(tail_records, 1, "cancellation")
    assert output["only_nonzero_values_in_tail"]["word_prefix"] == ["0x00000000"]*4
    # Two buckets with independent denominator/numerator error may exceed the BF16 box.
    extremes = (0x7f7f, 0xff7f)*64
    for name, vector in (("clamp_both_signs", extremes), ("all_signed_zeros", (0,0x8000)*64)):
        output[name] = output_fixture([(1, F(0), vector), (9, tail, vector)], 1, "outward")
    assert output["clamp_both_signs"]["clamped_coordinates"] == 128
    return output


def square_root_loss():
    # Choose the first zero dyadic coefficient inside the retained grid.
    n = 4095
    p = n.bit_length()+32
    coef, diff, intervals, _, _ = coefficient_grid(p)
    j = next(j for j in range(1, len(diff)+1) if coef[j] == 0)
    deficit = F(j, 32)
    lo, hi = original_weight(deficit, intervals)
    unit = F(1, 2**p)
    assert unit < lo <= hi < 2*unit and j < len(diff)
    # One maximum with v=0, n-1 equal keys with v=-BF_MAX. With exact
    # count queries the computed numerator vanishes. The original weight
    # mass fraction of these rows equals the squared relative output error.
    square_lo = (n-1)*lo/(1+(n-1)*lo)
    square_hi = (n-1)*hi/(1+(n-1)*hi)
    assert F(20, 10**6)**2 < square_lo <= square_hi < F(21, 10**6)**2
    assert square_lo > F(3,4)*LAMBDA_MAX
    return {
        "rows": n, "bits": p, "first_zero_bin": j, "retained_bins": len(diff),
        "physical_weight_in_grid_units": [1, 2],
        "certified_rms_error_ppm_open_interval": [20, 21],
        "squared_error_over_lambda0_strict_lower": "3/4",
    }


def paid_threshold():
    heads = 1
    budget = heads * 2**18
    flat = {}
    for n in (1, budget-1, budget, budget+1, 2*budget):
        p = n.bit_length()+32
        coefficient = coefficient_grid(p)[0][1]
        # All cuts contain all rows. Every relative counter returns n exactly.
        U = n * F(coefficient, 2**p) / DEN_FACTOR
        tau = two_power_ceiling(U/budget)
        assert n <= U < F(33,32)*n and F(n,budget) <= tau < F(33,16)*F(n,budget)
        pool = n - min(n, 3)
        hits = pool*min(F(1), 1/tau)
        assert hits <= budget
        flat[str(n)] = {"tau": str(tau), "expected_pool_hits": str(hits)}
    assert flat[str(budget)]["tau"] == "2"
    # A second score makes downward finite-mark rounding strict.
    n = 3*budget + 19
    p = n.bit_length()+32
    coef, diff, intervals, _, _ = coefficient_grid(p)
    top = n//3
    others = n-top
    deficit = F(11,64)
    hist = Counter({1: top, ceil(32*deficit): others})
    U = weighted_counts(hist, coef, diff, p, 0)/DEN_FACTOR
    tau = two_power_ceiling(U/budget)
    lo, hi = original_weight(deficit, intervals)
    grid = 2**((n-1).bit_length())
    assert grid >= n and tau > 1
    lo_cont = (top+others*lo)/tau
    hi_cont = (top+others*hi)/tau
    j = int(grid*lo/tau)
    assert j == int(grid*hi/tau)
    finite_hits = top*F(int(grid/tau),grid) + others*F(j,grid)
    assert finite_hits < lo_cont <= hi_cont <= budget
    assert top+others*hi <= U < F(33,32)*(top+others*lo)
    return {
        "flat_actual_tree_counts": flat, "mixed_rows": n, "mixed_tau": str(tau),
        "per_head_hit_budget": budget, "finite_mark_denominator": grid,
        "mixed_finite_expected_pool_hits": str(finite_hits),
        "mixed_continuous_expected_hits_strictly_exceed_finite": True,
    }


def accounting_checks():
    # Exact endpoint bounds for all numerical substitutions in the proof.
    eps = F(19, 1000)
    exact_radical_upper = 2*(ALPHA + sqrt_upper(LAMBDA_MAX) + 2*ETA)/DEN_FACTOR
    exact_radical_upper += sqrt_upper(F(1, 2**17))
    assert exact_radical_upper < eps
    normalizer_ratio = (1+ETA)/DEN_FACTOR
    assert normalizer_ratio < F(33,32)
    threshold_cases = 0
    for heads in (1, 5, 257):
        for power in (-40, -1, 0, 17, 100):
            pivot = F(2)**power
            for small in (-1, 0, 1):
                U = heads*2**18*pivot*(1+small*F(1,2**170+3))
                tau = two_power_ceiling(U/(heads*2**18))
                for D in (U, U/normalizer_ratio):
                    assert D/(heads*2**18) <= tau < F(33,16)*D/(heads*2**18)
                    threshold_cases += 1
    # Raise Jensen's inequality to q for rational beta=p/q, avoiding real powers.
    # For each test group, use an outward q-th-root bound in fixed-point units.
    def ceil_qroot(number, degree):
        low, high = 0, 1 << ((number.bit_length()+degree-1)//degree)
        while low < high:
            mid = (low+high)//2
            if mid**degree >= number:
                high = mid
            else:
                low = mid+1
        return low
    beta_cases = 0
    for numerator, degree in ((64,65),(127,128),(128,129)):
        for buckets in ((1, 1, 11), (1, 2, 254, 987), (8021, 1, 33, 2, 4)):
            rows = sum(buckets)
            scale = 2**15
            bound = sum(ceil_qroot(m**numerator * scale**degree, degree) for m in buckets)
            assert bound**degree <= scale**degree * len(buckets)**(degree-numerator) * rows**numerator
            beta_cases += 1
    # Count observed entries across binary blocks; original IDs use one row copy per channel.
    prefixes = (1, 2, 7, 127, 255, 1025)
    for n in prefixes:
        blocks = [1 << e for e in range(n.bit_length()) if n & (1 << e)]
        copies = entries = 0
        for size in blocks:
            for t in range(128):
                buckets = Counter((i*(t+1)) % (1+t%11) for i in range(size))
                entries += len(buckets)
                copies += sum(buckets.values())
        assert copies+n == 129*n and entries <= 128*n
    return {
        "rounding_error_factor_ppm_upper": ceil(exact_radical_upper*10**6),
        "normalizer_ratio_upper": str(normalizer_ratio),
        "power_threshold_cases": threshold_cases,
        "jensen_integer_enclosure_cases": beta_cases,
        "observed_directory_prefixes": list(prefixes),
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    verdict = {
        "accounting": accounting_checks(), "conversion": conversion_checks(),
        "local_count_tree": local_tree_check(), "square_root_loss": square_root_loss(),
        "paid_threshold": paid_threshold(), "vectors": vector_checks(),
    }
    print(json.dumps(verdict, indent=2, sort_keys=True))
