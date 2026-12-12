"""Check a stopped Li/K3 example and reconstruct the two native comparison tables."""

from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path


STUDY = Path(__file__).resolve().parents[2]
LAYERS = (0, 13, 27)
CRITERIA = ("mass_1_over_40", "RMS_mass", "RMS_value")


def read_file(path):
    return json.loads(path.read_text())


def rational(value):
    return [value.numerator, value.denominator]


def flat_stopping_check():
    # Four equal physical weights. The two thresholds divide the four-atom grid.
    # Both heads use the same mark attached to each original row.
    count = Counter()
    for marks in product(range(1, 5), repeat=4):
        coarse = {row for row, mark in enumerate(marks) if mark <= 1}
        fine = {row for row, mark in enumerate(marks) if mark <= 2}
        assert coarse <= fine
        reached = [coarse]
        if not coarse:
            reached.append(fine)
        observed = set.union(*reached)
        count["coarse"] += len(coarse)
        count["fine"] += len(fine)
        count["actual_union"] += len(observed)
        count["coarse_omits_all_ordinary_mass"] += not coarse
        count["stopped_union_omits_all_ordinary_mass"] += not observed
        count["stopped_HT_denominator"] += (4 if coarse else 2) * len(observed)
        count["tapes"] += 1
    means = {k: Fraction(v, count["tapes"]) for k, v in count.items() if k != "tapes"}
    assert means == {
        "coarse": 1, "fine": 2, "actual_union": Fraction(91, 64),
        "coarse_omits_all_ordinary_mass": Fraction(81, 256),
        "stopped_union_omits_all_ordinary_mass": Fraction(1, 16),
        "stopped_HT_denominator": Fraction(155, 32),
    }
    independent_fine = means["coarse"] + means["coarse_omits_all_ordinary_mass"] * means["fine"]
    assert independent_fine == Fraction(209, 128)
    return {
        "physical_denominator": 4,
        "equally_likely_tapes": count["tapes"],
        "exact_expectations": {k: rational(v) for k, v in means.items()},
        "mean_union_if_fine_uses_a_new_independent_tape": rational(independent_fine),
        "flat_128_row_pool_64_row_window": {
            "iid_mark_bits": 8,
            "raised_threshold": 128,
            "expected_first_pool_hits": 1,
            "ordinary_mass_unreturned_on_no_hit": rational(Fraction(128, 192)),
            "no_hit_probability_exceeds_one_quarter": Fraction(127, 128) ** 128 > Fraction(1, 4),
        },
    }


def native_panel(development):
    base = STUDY / ("local-envelope" if development else "heldout-native/results")
    development_packing = {}
    if development:
        development_packing = {layer["layer"]: layer["calls"]
                               for layer in read_file(base / "packing.json")["layers"]}
    first_level = []
    comparisons = {criterion: Counter() for criterion in CRITERIA}
    ranges = []
    for layer in LAYERS:
        def calls(family):
            return read_file(base / f"{family}-{layer:02}.json")["result"]["calls"]

        packed = development_packing[layer] if development else calls("packing")
        for packet, adaptive, full in zip(packed, calls("adaptive"), calls("allkeys"), strict=True):
            rows = packet["rows"]
            assert rows == adaptive["rows"] == full["rows"]
            first = {kind: next(e for e in info["expected_marks"] if e["threshold"] == 1)
                     for kind, info in packet["variants"].items()}
            lazy_first = Fraction(first["lazy"]["packet_source_index_expectation_numerator"],
                                  first["lazy"]["denominator"])
            eager_first = Fraction(first["eager"]["best_global_source_index_expectation_numerator"],
                                   first["eager"]["denominator"])
            first_level.append({"layer": layer, "rows": rows, "lazy_wins": lazy_first < eager_first})

            writer = adaptive["writer"]
            eager_index = min(format_[field] for format_ in writer["global_eager_full_index_formats"].values()
                              for field in ("compressed_with_header_aligned_B", "raw_aligned_B"))
            full_k_wire = full["actual_whole_native_K_codec"]
            packed_keys = min(full_k_wire["raw_aligned_B"], full_k_wire["compressed_with_header_aligned_B"])
            for criterion in CRITERIA:
                lazy = adaptive["criteria"][criterion]["lazy"]
                eager = adaptive["criteria"][criterion]["eager"]
                full_criterion = full["criteria"][criterion]
                tally = comparisons[criterion]
                assert [head["retained_order_sha256"] for head in lazy["heads"]] == [
                    head["retained_order_sha256"] for head in eager["heads"]]
                assert [head["FP32_sha256"] for head in lazy["heads"]] == [
                    head["FP32_sha256"] for head in eager["heads"]]
                for key in ("source_key_ID_sha256", "source_value_ID_sha256"):
                    assert lazy[key] == eager[key]
                index = (writer["prefix_descriptor_B"] + writer["directory_B"] +
                         writer["mandatory_high_body_B"] + 128 * lazy["bought_low_lines"])
                assert index == lazy["score_index_B"]
                norm_cost = lazy["value_norm_metadata_B"]
                assert norm_cost == eager["value_norm_metadata_B"] == full_criterion["value_norm_metadata_B"]
                gate_and_k = index + norm_cost + 256 * lazy["original_key_rows"]
                lazy_total = gate_and_k + 256 * lazy["original_value_rows"]
                eager_total = eager_index + norm_cost + eager["original_K_B"] + eager["original_V_B"]
                full_v_cost = norm_cost + full_criterion["original_V_B"]
                assert lazy_total == lazy["cold_index_and_original_KV_B"]
                assert eager_total == eager["best_global_eager_index_and_KV_B"]
                tally["matching_ordered_head_outputs"] += len(lazy["heads"])
                tally["lazy_complete_below_eager"] += lazy_total < eager_total
                tally["lazy_complete_below_raw_K_select_V"] += lazy_total < 256 * rows + full_v_cost
                tally["lazy_complete_below_packed_K_select_V"] += lazy_total < packed_keys + full_v_cost
                tally["gate_and_K_below_raw_K"] += gate_and_k < 256 * rows
                tally["all_low_lines_acquired"] += lazy["bought_low_lines"] == lazy["all_low_lines"]
                tally["ordinary_mass_certified_heads"] += sum(
                    39 * h["sound_unopened_mass_upper_ticks"] <= h["retained_weight_floor_ticks"]
                    for h in lazy["heads"])
                tally["max_dense_RMS_error_upper_times_1e8"] = max(
                    tally["max_dense_RMS_error_upper_times_1e8"],
                    *(h["dense_original_RMS_error_upper_times_1e8"] for h in lazy["heads"]))
                if criterion == "mass_1_over_40":
                    ranges.append(Fraction(gate_and_k, 256 * rows))
    assert len(first_level) == 12
    assert all(t["matching_ordered_head_outputs"] == 24 for t in comparisons.values())
    return {
        "first_level_candidate_wins": sum(c["lazy_wins"] for c in first_level),
        "calls": first_level, "criteria": comparisons,
        "ordinary_gate_and_K_fraction_of_raw_K_range": [rational(min(ranges)), rational(max(ranges))],
    }


if __name__ == "__main__":
    print(json.dumps({
        "shared_marks_and_stopping": flat_stopping_check(),
        "development": native_panel(development=True),
        "separate_text": native_panel(development=False),
    }, indent=2, sort_keys=True))
