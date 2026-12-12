"""Independent finite checks for the adaptive writer, query law and native feedback."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from math import isqrt


def stopped_writer():
    """A binary-carry writer with widths, inputs and stop chosen from past coins."""
    tape_count = 4**4
    actual_total = predictable_total = terminal_total = 0
    over_terminal = 0
    widths_by_stop = set()
    selected_first_charges = []
    units_by_append = []
    accrued = 0
    for t in range(1, 258):
        sizes = [1 << j for j in range(t.bit_length()) if t % (1 << j) == 0]
        units_by_append.append(sum(sizes))
        accrued += sum(sizes)
        blocks = [1 << j for j in range(t.bit_length())]
        assert accrued == sum(size * (t // size) for size in blocks)
        assert accrued <= t * t.bit_length()

    for words in product(range(4), repeat=4):
        previous = 0
        width = 1
        actual = predict = 0
        for t, word in enumerate(words, start=1):
            # This row and its stored width have already been committed.
            row = previous
            width = max(width, (1, 2, 5, 8)[row])
            ell = 1 + t.bit_length()
            base = units_by_append[t - 1] * (width + ell)
            heavy = word == row
            actual += base * (4 if heavy else 1)
            predict += base * F(7, 4)
            if heavy or t == 4:
                terminal = t * ell * F(7, 4) * (width + ell)
                assert predict <= terminal
                over_terminal += actual > terminal
                widths_by_stop.add((t, width))
                if t == 1:
                    selected_first_charges.append(actual)
                    assert actual == 12 > terminal == F(21, 2)
                break
            previous = word
        actual_total += actual
        predictable_total += predict
        terminal_total += terminal

    assert actual_total == predictable_total < terminal_total
    assert 0 < over_terminal < tape_count
    assert set(selected_first_charges) == {12}
    assert len(widths_by_stop) > 4
    assert 12 > F(21, 4)  # The latter is the unconditional first charge.

    # Fixed-history averages can hide a dependence on a published layout, even
    # when every next invocation actually uses its own independent coin.
    tag_count = 64
    fixed_cost = selected_cost = 0
    for tag, fresh_bit in product(range(tag_count), (0, 1)):
        fixed_cost += tag_count if tag == 0 and fresh_bit else 1
        selected_cost += tag_count if fresh_bit else 1  # input chosen equal to the tag
    fixed_mean = F(fixed_cost, 2 * tag_count)
    selected_mean = F(selected_cost, 2 * tag_count)
    assert fixed_mean == F(191, 128) and selected_mean == F(65, 2)

    # A one-row protocol chooses a width of 2**j with probability 2**(-j).
    # The tail after j=k contributes one to the mean of the capped width.
    truncated_means = {}
    for k in (1, 4, 16, 64):
        mean, remaining_mass = F(0), F(1)
        for j in range(1, k + 1):
            mass = remaining_mass / 2
            mean += (1 << j) * mass
            remaining_mass -= mass
        mean += (1 << k) * remaining_mass
        assert mean == k + 1
        truncated_means[str(k)] = int(mean)
    return {
        "padded_tapes": tape_count,
        "horizon_width_pairs": sorted(widths_by_stop),
        "expected_actual_charge": str(F(actual_total, tape_count)),
        "expected_predictable_charge": str(F(predictable_total, tape_count)),
        "expected_terminal_upper_charge": str(F(terminal_total, tape_count)),
        "tapes_with_actual_cost_above_terminal_upper_charge": over_terminal,
        "mean_first_charge": "21/4",
        "first_charge_given_one_append": 12,
        "dyadic_prefixes_checked": len(units_by_append),
        "fresh_coin_builder_with_public_layout_tag": {
            "tags": tag_count, "fixed_row_mean": str(fixed_mean),
            "nonanticipating_selected_row_mean": str(selected_mean),
        },
        "capped_one_row_width_means_by_cap_exponent": truncated_means,
    }


def stopped_queries():
    """Append a third equal-score row exactly when a stopped two-row call is empty."""
    atoms = range(1, 5)
    first_hits = second_started = fresh_second_hits = reused_second_hits = 0
    fresh_old = reused_old = 0
    reached_counts = Counter()
    for old_a, old_b, new_a, new_b, new_c in product(atoms, repeat=5):
        first = (old_a, old_b)
        level_one = {i for i, j in enumerate(first) if j <= 1}
        if level_one:
            actual_hits = level_one
            reached = 1
        else:
            actual_hits = {i for i, j in enumerate(first) if j <= 2}
            reached = 2
        reached_counts[reached] += 1
        first_hits += len(actual_hits)
        if actual_hits:
            continue
        second_started += 1
        fresh = {i for i, j in enumerate((new_a, new_b, new_c)) if j <= 1}
        reused = {i for i, j in enumerate((old_a, old_b, new_c)) if j <= 1}
        fresh_second_hits += len(fresh)
        reused_second_hits += len(reused)
        fresh_old += bool(fresh & {0, 1})
        reused_old += bool(reused & {0, 1})

    n = 4**5
    assert F(reached_counts[2], n) == F(9, 16)
    assert F(first_hits, n) == F(7, 8)
    assert F(second_started, n) == F(1, 4)
    assert F(fresh_second_hits, second_started) == F(3, 4)
    assert F(reused_second_hits, second_started) == F(1, 4)
    assert F(fresh_old, second_started) == F(7, 16)
    assert reused_old == 0
    return {
        "complete_tapes": n,
        "probability_reach_second_level": str(F(reached_counts[2], n)),
        "expected_distinct_hits_in_first_call": str(F(first_hits, n)),
        "probability_start_second_call": str(F(second_started, n)),
        "expected_total_hits_fresh": str(F(first_hits + fresh_second_hits, n)),
        "expected_total_hits_reused": str(F(first_hits + reused_second_hits, n)),
        "probability_of_old_row_in_second_call_given_it_starts": {
            "fresh": str(F(fresh_old, second_started)),
            "reused": str(F(reused_old, second_started)),
        },
    }


def stopped_confidence():
    """Exact product measure for at most three calls, ending at the first failure."""
    bad = F(1, 32)
    length_mass = Counter()
    any_failure = success_if_one = F(0)
    for mask in product((False, True), repeat=3):
        failures = sum(mask)
        mass = bad**failures * (1 - bad)**(3 - failures)
        length = mask.index(True) + 1 if failures else 3
        length_mass[length] += mass
        any_failure += mass * bool(failures)
        success_if_one += mass * (length == 1 and failures == 0)
    expected_length = sum(n * mass for n, mass in length_mass.items())
    assert sum(length_mass.values()) == 1
    assert any_failure == expected_length * bad == 1 - (1 - bad)**3
    assert any_failure > F(1, 20) and success_if_one == 0 and length_mass[1] == bad
    return {
        "per_call_failure": str(bad),
        "expected_calls_started": str(expected_length),
        "probability_any_started_call_fails": str(any_failure),
        "probability_all_succeed_given_one_call": str(success_if_one / length_mass[1]),
    }


def exp_minus_small(lo, hi):
    """Bracket exp(-x) for 0 <= lo <= x <= hi < 1 using alternating sums."""
    assert 0 <= lo <= hi < 1

    def partial(x, n):
        term = total = F(1)
        for k in range(1, n + 1):
            term *= -x / k
            total += term
        return total

    return partial(hi, 9), partial(lo, 10)


def fp32_normal_word(x):
    """Round the zero and normal rational values used in this fixture exactly."""
    if x == 0:
        return 0
    a = abs(x)
    e = a.numerator.bit_length() - a.denominator.bit_length()
    if a < F(2)**e:
        e -= 1
    n = round(a * F(2)**(23 - e))  # Fraction implements exact ties-to-even.
    if n == 1 << 24:
        n //= 2
        e += 1
    assert -126 <= e <= 127 and 1 << 23 <= n < 1 << 24
    return ((x < 0) << 31) | ((e + 127) << 23) | (n - (1 << 23))


def native_feedback():
    scale = 1 << 100
    low_root = isqrt(128 * scale**2)
    root_lo, root_hi = F(low_root, scale), F(low_root + 1, scale)
    assert root_lo**2 < 128 < root_hi**2
    weight_lo, weight_hi = exp_minus_small(1 / (64 * root_hi), 1 / (64 * root_lo))
    o_lo = (1 - weight_hi) / (1 + weight_hi)
    o_hi = (1 - weight_lo) / (1 + weight_lo)
    gate = F(1, 2048)
    assert gate < F(5, 8192) < o_lo <= o_hi < F(691, 10**6)
    ref_word = fp32_normal_word(o_lo)
    assert ref_word == fp32_normal_word(o_hi) == 0x3A3504F1

    dots = (F(0), F(-1, 64))
    key_width, query_width = 7, 1
    dot_width = key_width + query_width
    radius = 1 << (dot_width + 7 + 1)
    gap = F(1, 1 << (2 * 128 * dot_width))
    lower, upper = F(-radius), F(radius)
    probe_counts = Counter()
    while upper - lower >= gap:
        cut = (lower + upper) / 2
        count = sum(dot >= cut for dot in dots)
        if not probe_counts:
            assert cut == 0 and count == 1
        probe_counts[count] += 1
        if count:
            lower = cut
        else:
            upper = cut
    witnesses = [dot for dot in dots if dot >= lower]
    assert witnesses == [max(dots)] and probe_counts == {0: 2065, 1: 1}

    def issuer_on_one_occupied_bin(deficits, values):
        p = len(values).bit_length() + 32
        J = 512 * p
        plus = [idx for idx, v in enumerate(values) if v == 1]
        minus = [idx for idx, v in enumerate(values) if v == -1]
        assert len(plus) + len(minus) == len(deficits)
        # Check every cut of the issuer against actual raw-leaf group counts.
        for j in range(1, J + 1):
            bound = F(j, 32)
            assert sum(d <= bound for d in deficits) == len(values)
            assert sum(deficits[i] <= bound for i in plus) == len(plus)
            assert sum(deficits[i] <= bound for i in minus) == len(minus)
        g_lo, g_hi = exp_minus_small(1 / (32 * root_hi), 1 / (32 * root_lo))
        assert g_lo - F(2, 2**p) > 0  # Every allowed approximation has positive g1.
        assert (g_lo * 2**p) // 1 == (g_hi * 2**p) // 1
        return fp32_normal_word(F(len(plus) - len(minus), len(values))), J

    current, first_cuts = issuer_on_one_occupied_bin([witnesses[0] - d for d in dots], [1, -1])
    assert current == 0 and ref_word > fp32_normal_word(gate)
    next_values = (-1 if current <= fp32_normal_word(gate) else 1,
                   -1 if ref_word <= fp32_normal_word(gate) else 1)
    assert next_values == (-1, 1)
    next_words = []
    for val in next_values:
        result, second_cuts = issuer_on_one_occupied_bin([F(0)] * 3, [1, -1, val])
        next_words.append(result)
    assert next_words == [0xBEAAAAAB, 0x3EAAAAAB]
    return {
        "independent_sqrt_work_bits": 100,
        "first_and_each_followup_score_bin_cuts_checked": [first_cuts, second_cuts],
        "maximum_bisection_probes_by_matching_row_count": dict(sorted(probe_counts.items())),
        "maximum_final_witness_dot": str(witnesses[0]),
        "first_dense_fp32": f"0x{ref_word:08x}",
        "first_issuer_fp32": f"0x{current:08x}",
        "first_error_over_rms_ppm_upper": 691,
        "next_values_issuer_dense": list(next_values),
        "next_reference_difference": str(F(next_values[1] - next_values[0], 3)),
        "next_fp32_issuer_dense": [f"0x{x:08x}" for x in next_words],
    }


if __name__ == "__main__":
    print(json.dumps({
        "writer": stopped_writer(),
        "candidates": stopped_queries(),
        "confidence": stopped_confidence(),
        "native": native_feedback(),
    }, indent=2, sort_keys=True))
