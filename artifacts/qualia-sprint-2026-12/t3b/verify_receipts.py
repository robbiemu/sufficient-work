#!/usr/bin/env python3
"""Recheck published-order pins, saved cutoff decisions and paired timing receipts."""

from fractions import Fraction
import gzip
import json
from math import ceil, floor, isclose, isfinite
from pathlib import Path


EVIDENCE = Path(__file__).resolve().parent
ARMS = ("fresh_fused", "retained_refresh")
POLICIES = {"full_stable": "full_stable", "fp64_anchor": "anchor", "fp32_anchor_pair": "pair"}
DUPLICATE_ORDER = [137, 348, 69, 207, 0]
BOUNDARY_CASES = {"56", "57", "58"}


def load(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return json.load(handle)


def quantile(values, q):
    ordered = sorted(values)
    position = q * (len(ordered) - 1)
    low = floor(position)
    high = min(low + 1, len(ordered) - 1)
    return ordered[low] + (position - low) * (ordered[high] - ordered[low])


def check_quantiles(samples, summary, p95_key="p95_ms", p50_key="p50_ms"):
    assert samples and all(value > 0 and isfinite(value) for value in samples)
    for q, key in ((0.5, p50_key), (0.95, p95_key)):
        value = quantile(samples, q)
        assert isclose(value, summary[key], abs_tol=1e-7), (key, value, summary[key])


def wall_times(samples, arm):
    return [sample["wall_ms"][arm] for sample in samples]


def verify_panels(ranking, spark):
    published = {row["details"]["seed"]: row for row in spark["results"]}
    seen = set()
    totals = 0
    fallback_counts = {(37, 5): 72, (37, 64): 162, (83, 5): 54, (83, 64): 171}
    for run in ranking["historical_panels"]:
        data, status = run["data"], run["status"]
        seed, k = data["details"]["seed"], data["k"]
        assert (seed, k) not in seen
        seen.add((seed, k))
        assert status["checkpoint_complete"] and status["retained_graphs"] == 8
        expected = published[seed]
        expected_case = next(case for case in expected["cases"] if case["k"] == k)
        assert data["checkpoint_sha256"] == expected["checkpoint_sha256"]
        assert data["details"]["split_sha256"] == expected["details"]["split_sha256"]
        case = data["case"]
        assert not case["graph_id_mismatches_vs_eager_fp32"]
        assert not case["graph_id_mismatches_vs_cpu_fp64"]
        assert len(case["panels"]) == len(expected_case["panels"]) == 22
        method_times = {}
        for panel, ref in zip(case["panels"], expected_case["panels"], strict=True):
            for key in ("panel", "index_sha256", "ordered_cpu_fp64_ids_sha256"):
                assert panel[key] == ref[key], (seed, k, key)
            assert panel["eager_fused_fp32_matches_cpu_fp64"]
            assert not any(panel["fp32_mismatch_counts"].values())
            assert not any(panel["fp64_mismatch_counts"].values())
            for method, samples in panel["samples_ms"].items():
                assert len(samples) == 9 and all(x > 0 and isfinite(x) for x in samples)
                method_times.setdefault(method, []).extend(samples)
                totals += len(samples)
        assert set(method_times) == {"fused", "cached_fused", "shortlist_15",
                                     "shortlist_63", "shortlist_127"}
        assert sum(row["fallbacks"]["shortlist_15"] for row in case["panels"]) == fallback_counts[(seed, k)]
        p95 = {arm: quantile(samples, 0.95) for arm, samples in method_times.items()}
        assert p95["cached_fused"] < p95["fused"] < min(p95[f"shortlist_{x}"] for x in (15, 63, 127))
        print(f"Panels seed {seed}, k={k}: fresh p95 {p95['fused']:.3f} ms, "
              f"retained p95 {p95['cached_fused']:.3f} ms")
    assert seen == set(fallback_counts) and totals == 3960


def verify_capture_and_holdout(ranking):
    for mode, wins in (("rank-graph", 13), ("update-rank-graph", 396)):
        run = ranking["capture_boundary"][mode]
        samples = run["timing"]["samples"]
        assert run["summary"]["process_exit"] == 0 and len(samples) == 396
        assert not any(s["fallback"] for s in samples)
        assert len(run["audit"]["rows"]) == 44
        for row in run["audit"]["rows"]:
            for key in ("fresh_fp32_slots", "rebuild_fp32_slots", "refreshed_fp32_slots"):
                assert row[key] == row["fp64_slots"]
        for arm in ARMS:
            check_quantiles(wall_times(samples, arm), run["summary"]["wall_ms"][arm])
        assert sum(s["wall_ms"][ARMS[1]] < s["wall_ms"][ARMS[0]] for s in samples) == wins
        print(f"{mode}: retained wins {wins}/396 pairs")

    cpu, cuda = ranking["held_out_cpu"], ranking["held_out_cuda"]
    for label, changes in (("held_out", [0] * 5), ("directed_turnover", [0, 1, 1, 1, 1])):
        steps = cpu[label]["steps"]
        assert sum(s["panel_orders_checked"] for s in steps) == 110
        assert [len(s["changed_panel_orders"]) for s in steps] == changes
        assert all(s["cache_tensors_word_identical"] == 9 and s["natural_fallbacks"] == 0 for s in steps)
    assert cpu["directed_cutoff_tie"]["forced_fallback_slots"] == cuda["forced_tie"] == DUPLICATE_ORDER
    assert cuda["blind_orders"] == 110 and len(cuda["samples"]) == 264
    fresh, retained = (wall_times(cuda["samples"], arm) for arm in ARMS)
    assert quantile(retained, 0.95) < 0.9 * quantile(fresh, 0.95)
    for step in range(1, 5):
        step_delta = [r - f for s, f, r in zip(cuda["samples"], fresh, retained, strict=True) if s["step"] == step]
        assert len(step_delta) == 66 and quantile(step_delta, 0.5) < 0


def verify_chronological(ranking):
    report, fixture = ranking["chronological"], ranking["chronological_fixture"]
    samples, setup = report["samples"], report["setup"]
    assert report["status"] == "complete" and len(samples) == 40
    assert report["ordered_returns"] == 80 and report["oracle_fallbacks"] == 0
    assert report["candidate_changes_per_arm"] == sum(s["edit_rows"] for s in samples) == 195
    assert [phase["continuation_step"] for phase in setup] == [0, 1, 4, 16]
    assert report["checkpoint_sha256"] == [row["checkpoint_sha256"] for row in fixture["checkpoints"]]
    shared = report["host_load_and_input_check_ms"] + report["shared_device_runtime_ms"]
    for arm in ("fresh", "retained"):
        rows = [s["arms"][arm] for s in samples]
        for sample, row in zip(samples, rows, strict=True):
            assert row["slots"] == sample["reference_slots"]
            assert row["source_ids"] == sample["reference_source_ids"]
        pooled = report["pooled"][arm]
        for metric in ("query", "charged"):
            check_quantiles([r[f"{metric}_ms"] for r in rows], pooled[metric])
        charged = sum(r["charged_ms"] for r in rows)
        arm_setup = sum(phase["arms"][arm]["total_ms"] for phase in setup)
        assert isclose(arm_setup, pooled["setup_ms"], abs_tol=1e-7)
        assert isclose(charged, sum(r["query_ms"] for r in rows) + arm_setup, abs_tol=1e-7)
        assert isclose(charged + shared + report["final_capture_release_ms"][arm],
                       pooled["session_total_ms"], abs_tol=1e-7)
        print(f"Chronological {arm}: query p95 {pooled['query']['p95_ms']:.3f} ms, "
              f"setup-charged p95 {pooled['charged']['p95_ms']:.3f} ms")


def verify_table(table):
    audit = table["cpu_table_audit"]
    cases = [case for path in ("blind", "directed") for case in audit[path].values()]
    assert sum(c["exact_real_certified"] for c in cases) == 560
    assert sum(c["native_orders_equal"] for c in cases) == 560
    assert sum(c["scaled_native_scores_inside_real_boxes"] for c in cases) == 329840
    assert audit["tie"]["conservative_guard_refused"]
    assert audit["tie"]["fresh_native_fallback"] == DUPLICATE_ORDER
    assert table["capture_ownership"]["prediction_matches_failure"]
    assert not table["owned_regular"]["comparator_mismatches"]
    original = table["original_boundary"]
    bad_stock = [row for row in original["comparator_mismatches"]
                 if row["arm"] == "stock_retained" and row["round"] >= 0]
    assert len(bad_stock) == 9 and {row["panel"] for row in bad_stock} == {56, 57, 58}

    ingress = table["pageable_replay"]
    replay, verified = ingress["timing"], ingress["verified"]
    assert len(replay["samples"]) == 1680 and verified["timed_order_checks"] == 10080
    assert not replay["comparator_mismatches"] and verified["regular_fallbacks"] == 0
    for mode in ("resident", "pageable_host"):
        assert replay["forced_fallback_control"][mode]["returned"] == DUPLICATE_ORDER
        assert not any(row["fallback"][mode] for row in replay["samples"])
        for arm, summary in verified["wall_ms"][mode].items():
            check_quantiles([r["wall_ms"][mode][arm] for r in replay["samples"]],
                            summary, p95_key="p95", p50_key="p50")
    retained = table["owned_fallback"]
    assert len(retained["samples"]) == 177 and sum(r["refused"] for r in retained["samples"]) == 9
    assert retained["bitwise_queries"] == 33
    for row in retained["samples"]:
        assert row["fresh"]["order"] == row["retained"]["order"]
    for arm in ("fresh", "retained"):
        check_quantiles([r[arm]["wall_ms"] for r in retained["samples"]],
                        retained["summary"]["all"][arm], p95_key="p95_linear_ms")


def verify_repair(table):
    cuda, cpu = table["native_repair_cuda"], table["native_repair_cpu"]
    assert cuda["status"] == cpu["status"] == "complete" and cpu["exit"] == 0
    assert cuda["fixture_sha256"] == cpu["fixture_sha256"]
    assert len(cuda["mixed_samples"]) == 177 and len(cuda["duplicate_samples"]) == 3
    assert len(cpu["expected_orders"]) == cpu["reference"]["cases"] == 60
    assert cpu["expected_orders"]["duplicate"] == DUPLICATE_ORDER
    for audit in (cuda["independent_reference"], cpu["reference"]):
        assert audit["cases"] == 60 and audit["enclosed_packed_pair_cases"] == 4
        for control in audit["boundary_cases"]:
            pair = control["packed_audit"]
            assert pair["denominator_words_equal"] and pair["all_native_scores_enclosed"]
            assert pair["completion"]["strict"] == (control["case"] in BOUNDARY_CASES)
            for full, repaired, check in zip(pair["full_words"]["score"],
                                             pair["completion_words"]["score"],
                                             pair["exact_radius_checks"], strict=True):
                delta = abs(Fraction(float.fromhex(full)) - Fraction(float.fromhex(repaired)))
                assert delta <= Fraction(check["outward_allowance"])
            if control["case"] in BOUNDARY_CASES:
                assert len(control["prefix"]) == 4 and control["exclusions"] == 583
                assert pair["independent_lower_gap"] > 0
            else:
                assert pair["independent_lower_gap"] <= 0

    mixed, duplicates = cuda["mixed_samples"], cuda["duplicate_samples"]
    refusals = 0
    for row in mixed + duplicates:
        case = row["case"]
        expected = cpu["expected_orders"][case]
        accepted = case not in BOUNDARY_CASES | {"duplicate"}
        refusals += not accepted
        assert set(row["arms"]) == set(POLICIES)
        frame = row["arms"]["full_stable"]["raw_table_frame"]
        assert bool(frame[0]) == accepted
        for arm, result in row["arms"].items():
            branch = "table" if accepted else POLICIES[arm]
            if case == "duplicate":
                branch = "full_stable"
            assert result["raw_table_frame"] == frame and result["ordered_slots"] == expected
            assert result["branch"] == branch
    assert refusals == 12
    for arm in POLICIES:
        summary = cuda["summary"][arm]
        mixed_ms = [r["arms"][arm]["wall_ms"] for r in mixed]
        duplicate_ms = [r["arms"][arm]["wall_ms"] for r in duplicates]
        check_quantiles(mixed_ms, summary["mixed"], p95_key="p95_linear_ms")
        p95_nearest = sorted(mixed_ms)[ceil(0.95 * len(mixed_ms)) - 1]
        assert p95_nearest == summary["mixed"]["p95_nearest_rank_ms"]
        charged = cuda["setup"]["common_setup_ms"] + sum(mixed_ms) + sum(duplicate_ms)
        assert isclose(charged, summary["session_with_duplicate_and_common_setup_ms"], abs_tol=1e-7)
        print(f"Native repair {arm}: mixed p95 {summary['mixed']['p95_linear_ms']:.3f} ms, "
              f"session {charged:.3f} ms")
    events = cuda["device_table_events"]
    check_quantiles([r["device_ms"] for r in events["samples"]], events["summary"], p95_key="p95_linear_ms")


def main():
    ranking = load(EVIDENCE / "ranking.json.gz")
    table = load(EVIDENCE / "fixed-table.json.gz")
    spark = load(EVIDENCE.parents[1] / "tc_cosine_topk_spark.json.gz")
    verify_panels(ranking, spark["changing_validation_panels"])
    verify_capture_and_holdout(ranking)
    verify_chronological(ranking)
    verify_table(table)
    verify_repair(table)
    print("PASS: T3b panel, capture, turnover, fixed-table and native repair receipts")


if __name__ == "__main__":
    main()
