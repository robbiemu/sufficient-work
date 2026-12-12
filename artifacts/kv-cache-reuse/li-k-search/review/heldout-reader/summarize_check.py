"""Rebuild every published second-text row and aggregate from detached reader receipts."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys

import run

EXPECTED_SUMMARY = "b34b4f8d918b799e72a0eb3eea5aa961424ea2d590c9f47ded3628019af76d50"
EXPECTED_TABULATOR = "6f3a7e1e66252b6721baef07523e501b97d42df4336a61358ecd17e77600ce6b"
EXPECTED_EXECUTION = "a097a81d7aa66bc97a8b105259d13dc51895b1c7ed66791d81214b4ebc8c1ef1"


def tabulate(directory, independent_generic):
    tabulator = run.NATIVE / "summarize.py"
    summary_file = run.NATIVE / "summary.json"
    assert run.file_hash(tabulator) == EXPECTED_TABULATOR
    assert run.file_hash(summary_file) == EXPECTED_SUMMARY
    assert run.file_hash(run.NATIVE / "execution.json") == EXPECTED_EXECUTION
    author = json.loads(summary_file.read_text())
    direct = subprocess.run([sys.executable, "-B", str(tabulator)], check=True, capture_output=True).stdout
    assert direct == summary_file.read_bytes()
    calls = []
    ancillary = []
    check_files = []
    scale = run.common.T**4
    for layer in run.LAYERS:
        run.checked_inputs(layer)
        path = directory / f"layer-{layer:02}.json"
        identified = json.loads(path.read_text())
        assert identified["layer"] == layer and identified["capture_manifest_sha256"] == run.INPUT_SHA
        for family in run.FAMILIES:
            name = f"{family}-{layer:02}.json"
            first = run.RESULTS / name
            rerun = independent_generic / name
            assert first.read_bytes() == rerun.read_bytes()
            assert run.file_hash(first) == identified["input_receipt_sha256"][family]
            check_files.append({"family": family, "layer": layer, "identical_wrapper_sha256": run.file_hash(rerun)})
        tables = [identified[family]["calls"] for family in ("nested", "packet", "closures", "allkeys")]
        for j, (nested, packet, closures, full) in enumerate(zip(*tables, strict=True)):
            n = (4097, 4098, 16385, 16386)[j]
            assert all(row["rows"] == n for row in (nested, packet, closures, full))
            policy = nested["variants"]
            full_raw_index = nested["resident_raw_index_B"]
            packet_adjustment = packet["occupied_B"] - full_raw_index
            global_adjustment = packet["global_full_eager_index_B"] - full_raw_index
            lazy = policy["lazy"]["first_levels"][0]["expected_B_over_T4_numerator"] + packet_adjustment * scale
            eager = policy["eager"]["first_levels"][0]["expected_B_over_T4_numerator"] + global_adjustment * scale
            exact = Fraction(lazy, scale)
            reference = Fraction(eager, scale)
            row = {"layer": layer, "rows": n, "candidate_tau1": {
                    "lazy_packet_expected_B": float(exact), "globally_packed_eager_expected_B": float(reference),
                    "lazy_wins": exact < reference, "expected_saving_fraction": 1 - float(exact) / float(reference)},
                   "criteria": {}}
            for kind in run.KINDS:
                lr = closures["criteria"][kind]["lazy"]
                er = closures["criteria"][kind]["eager"]
                fr = full["criteria"][kind]
                events = [event for event in identified["observed_stops"]
                          if event["rows"] == n and event["kind"] == kind and event["variant"] == "lazy"]
                assert [event["head"] for event in events] == [0, 1]
                same = all(l["original_ID_sha256"] == e["original_ID_sha256"] and l["FP32_sha256"] == e["FP32_sha256"]
                           for l,e in zip(lr["heads"], er["heads"], strict=True))
                assert same
                row["criteria"][kind] = {
                    "lazy_cold_source_index_B": lr["source_index_B"],
                    "globally_packed_eager_cold_B": er["global_eager_B"],
                    "all_raw_K_select_V_B": fr["source_index_B"],
                    "all_packed_K_select_V_B": fr["globally_packed_K_plus_norm_V_B"],
                    "lazy_gate_and_K_B": lr["key_side_B"], "dense_BF16_K_B": run.common.ROW*n,
                    "lazy_gate_and_K_fraction": lr["key_side_B"] / (run.common.ROW*n),
                    "lazy_low_lines": lr["low_pages"], "total_low_lines": lr["total_pages"],
                    "matched_ids_and_FP32_words": same,
                    "mass_certificate_heads": [event["ordinary_gate"] for event in events],
                    "dense_RMS_error_upper_fraction": [event["dense_observer_ceil_1e8"] / 1e8 for event in events]}
            calls.append(row)
            true = identified["fixed_default_true_omission"][j]
            assert true["rows"] == n
            z = run.probability.POW_SCALE
            lazy_cat = [v + z * packet_adjustment for v in policy["lazy"]["categorical_B_ticks_at_2p112"]]
            eager_cat = [v + z * global_adjustment for v in policy["eager"]["categorical_B_ticks_at_2p112"]]
            full_cat = [(full["globally_packed_BF16_K_B"] + run.common.LINE) * z + run.common.ROW * t
                        for t in nested["categorical_value_occupancy_ticks_at_2p112"]]
            assert lazy_cat[1] < eager_cat[0] or eager_cat[1] < lazy_cat[0]
            assert lazy_cat[1] < full_cat[0] or full_cat[1] < lazy_cat[0]
            ancillary.append({"layer": layer, "rows": n, "first_level_true_pool_hits": true["pool_hits"],
                              "fixed_default_true_omission_at_most_1_over_40": [v["at_most_1_over_40"] for v in true["heads"]],
                              "fixed_default_true_omitted_fractions": [float(Fraction(v["true_fraction_interval"][1])) for v in true["heads"]],
                              "lazy_plus_full_external_tape_expected_B": float(exact + packet["external_tape_B"]),
                              "external_packed_tape_B": packet["external_tape_B"],
                              "after_max_low_pages": policy["lazy"]["max_low_pages"],
                              "after_max_original_keys": policy["lazy"]["max_keys"],
                              "fixed_candidate_cold_B": packet["variants"]["lazy"][0]["fixed_B"],
                              "categorical_lazy_outward_B": [lazy_cat[0]//z, -(-lazy_cat[1]//z)],
                              "categorical_global_eager_outward_B": [eager_cat[0]//z, -(-eager_cat[1]//z)],
                              "categorical_global_allK_outward_B": [full_cat[0]//z, -(-full_cat[1]//z)],
                              "conditional_categorical_beats_eager_global": lazy_cat[1] < eager_cat[0],
                              "conditional_categorical_beats_full_K_global": lazy_cat[1] < full_cat[0]})
    assert len(calls) == 12 and len(check_files) == 18
    aggregate = {"calls": len(calls), "heads": 2 * len(calls),
                 "tau1_wins": sum(x["candidate_tau1"]["lazy_wins"] for x in calls), "criteria": {}}
    for kind in run.KINDS:
        groups = [r["criteria"][kind] for r in calls]
        fractions = [r["lazy_gate_and_K_fraction"] for r in groups]
        aggregate["criteria"][kind] = {
            "lazy_wins_globally_packed_eager": sum(g["lazy_cold_source_index_B"] < g["globally_packed_eager_cold_B"] for g in groups),
            "lazy_wins_all_raw_K_select_V": sum(g["lazy_cold_source_index_B"] < g["all_raw_K_select_V_B"] for g in groups),
            "lazy_wins_all_packed_K_select_V": sum(g["lazy_cold_source_index_B"] < g["all_packed_K_select_V_B"] for g in groups),
            "lazy_gate_K_under_dense_K_calls": sum(g["lazy_gate_and_K_B"] < g["dense_BF16_K_B"] for g in groups),
            "gate_K_fraction_min": min(fractions), "gate_K_fraction_max": max(fractions),
            "mass_certificate_heads": sum(sum(g["mass_certificate_heads"]) for g in groups),
            "max_dense_RMS_error_upper_fraction": max(max(g["dense_RMS_error_upper_fraction"]) for g in groups),
            "max_low_lines_omitted": max(g["total_low_lines"]-g["lazy_low_lines"] for g in groups)}
    assert author == {"script_sha256": EXPECTED_TABULATOR, "aggregate": aggregate, "calls": calls}
    return {"capture_manifest_sha256": run.INPUT_SHA, "frozen_programs_sha256": run.CODE_SHA,
            "review_programs_sha256": run.REVIEW_SHA, "selection_plan_sha256": run.DESIGN_SHA,
            "execution_record_sha256": EXPECTED_EXECUTION, "source_summary_sha256": EXPECTED_SUMMARY,
            "every_source_summary_field_equal": True, "direct_replays": check_files,
            "aggregate": aggregate, "ancillary_checks": ancillary}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--receipts", type=Path, required=True)
    p.add_argument("--generic-replay", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    run.common.dumps(a.output, tabulate(a.receipts, a.generic_replay))
