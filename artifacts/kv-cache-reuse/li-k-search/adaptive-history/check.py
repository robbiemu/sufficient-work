"""Exact witnesses for adaptive appends, inter-call marks and native feedback."""

import json
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path
from runpy import run_path


def writer_selection():
    size = 8

    def cost(row, word):
        return size if row == word else 1

    pairs = size * size
    total_cost = 0
    continued = 0
    stopped_first = []
    reused_total = 0
    for first_word, new_word in product(range(size), repeat=2):
        first_cost = cost(0, first_word)
        total_cost += first_cost
        reused_total += first_cost
        if first_cost == size:
            stopped_first.append(first_cost)
        else:
            continued += 1
            next_row = first_word
            total_cost += cost(next_row, new_word)
            reused_total += cost(next_row, first_word)

    fixed_expected = Fraction(sum(cost(0, u) for u in range(size)), size)
    expected_length = 1 + Fraction(continued, pairs)
    fresh_expected = Fraction(total_cost, pairs)
    assert expected_length == fixed_expected == Fraction(15, 8)
    assert fresh_expected == expected_length * fixed_expected == Fraction(225, 64)
    assert stopped_first == [size] * size
    assert all(cost(u, u) == size for u in range(size))
    assert Fraction(reused_total, pairs) == Fraction(71, 8)
    return {
        "word_count": size,
        "fixed_input_mean_cost": str(fixed_expected),
        "mean_started_builds": str(expected_length),
        "mean_total_with_fresh_word": str(fresh_expected),
        "mean_total_with_reused_word": str(Fraction(reused_total, pairs)),
        "mean_total_conditional_on_stopping_first": size,
        "anticipating_input_cost": size,
    }


def candidate_marks():
    outcomes = {}
    for use_fresh in (True, False):
        counts = Counter()
        for first_mark, independent_mark in product(range(1, 5), repeat=2):
            first = first_mark * 2 <= 4
            threshold = 4 if first else 1
            second_mark = independent_mark if use_fresh else first_mark
            second = second_mark * threshold <= 4
            counts[first, second] += 1
        law = [Fraction(counts[pair], 16)
               for pair in ((True, True), (True, False),
                            (False, True), (False, False))]
        if use_fresh:
            assert law == [Fraction(1, 8), Fraction(3, 8), Fraction(1, 2), 0]
        else:
            assert law == [Fraction(1, 4), Fraction(1, 4), Fraction(1, 2), 0]
        name = "fresh" if use_fresh else "reused"
        outcomes[name] = dict(zip(("hit_hit", "hit_miss", "miss_hit", "miss_miss"),
                                  map(str, law)))
    return outcomes


def selected_confidence():
    per_call = Fraction(1, 32)
    wrong = sum(first == 0 or second == 0
                for first, second in product(range(32), repeat=2))
    selected = Fraction(wrong, 32**2)
    assert per_call < Fraction(1, 20) < selected == Fraction(63, 1024)
    return {"per_call_failure": str(per_call), "selected_failure": str(selected)}


def native_feedback():
    native_path = Path(__file__).resolve().parent.parent / "shallow-sampling" / "check_issuer.py"
    native = run_path(str(native_path))

    def raw_read(rows):
        groups = [(1, deficit, (word,) + (0,) * 127) for deficit, word in rows]
        result = native["native_fixture"](groups, "exact")
        first, *rest = result["fp32_words"]
        assert rest == ["0x00000000"] * 127
        return int(first, 16), result["certified_error_over_rms_ppm_upper"]

    positive, negative = 0x3F80, 0xBF80
    zero, gap = Fraction(0), Fraction(1, 64)
    issued, bound_ppm = raw_read([(zero, positive), (gap, negative)])
    weight_low, weight_high = native["physical_weight"](gap)
    dense_low = (1 - weight_high) / (1 + weight_high)
    dense_high = (1 - weight_low) / (1 + weight_low)
    gate = Fraction(1, 2048)
    assert gate < Fraction(5, 8192) < Fraction(1, 1537) < dense_low
    assert dense_low <= dense_high < Fraction(1, 512)
    dense_word = native["nearest_word"](dense_low)
    assert dense_word == native["nearest_word"](dense_high)
    assert issued == 0

    dense_third = 1 if native["word_value"](dense_word) > gate else -1
    issued_third = 1 if native["word_value"](issued) > gate else -1
    assert (dense_third, issued_third) == (1, -1)
    dense_next = Fraction(1 - 1 + dense_third, 3)
    issued_next_truth = Fraction(1 - 1 + issued_third, 3)
    third_word = positive if issued_third == 1 else negative
    second_answer, second_ppm = raw_read([(zero, positive), (zero, negative),
                                          (zero, third_word)])
    assert second_answer == native["nearest_word"](issued_next_truth) == 0xBEAAAAAB
    assert native["nearest_word"](dense_next) == 0x3EAAAAAB
    return {
        "gate": str(gate),
        "dense_first_fp32": f"0x{dense_word:08x}",
        "issuer_first_fp32": f"0x{issued:08x}",
        "issuer_first_error_over_rms_ppm_upper": bound_ppm,
        "appended_values_on_dense_and_issuer_runs": [dense_third, issued_third],
        "next_dense_means_on_dense_and_issuer_runs": [str(dense_next),
                                                     str(issued_next_truth)],
        "next_fp32_on_dense_and_issuer_runs": [f"0x{native['nearest_word'](dense_next):08x}",
                                               f"0x{second_answer:08x}"],
        "issuer_second_error_over_own_rms_ppm_upper": second_ppm,
    }


if __name__ == "__main__":
    print(json.dumps({
        "adaptive_writer": writer_selection(),
        "candidate_calls": candidate_marks(),
        "confidence": selected_confidence(),
        "native_feedback": native_feedback(),
    }, indent=2))
