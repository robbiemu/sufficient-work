"""Compare the fixed paid run to authenticated, matched later-window receipts."""
import argparse
import json
import math
from pathlib import Path
from statistics import median

from replay import RAW_BYTES, SCHEDULE, digest, json_dump, sha


PINS = {
    "fresh-rolling/L17-G0.json": "b658fe701f696ce6ff1a7f1ee86517242b129b109f505dd096a1dafc029b225a",
    "fresh-fp32-g0.json": "a7ba25737ed9fb4871e6e92b2c27fc98773797d35b188d2c65cea5435689b0ef",
    "review/life-g0.json": "16fcd620ce3d934649154b348f1de7c553ed99c9d8489cef99223ebf580e4c8d",
    "regional-hull/conditional/ladder.json": "61810cccdbc86ce7643f4472a75ad8c02e2cbc80718f6c0ffe3dce5bf4ef04a3",
    "regional-hull/packed-backing/ladder-final-center.json": "3e9edffc538d40bd079e1231caddc94001eb0443f9e7374a9cced81a83020b3a",
}


def load(path):
    return json.loads(path.read_bytes())


def distribution(values):
    ordered = sorted(values)
    return dict(min=ordered[0], median=median(ordered), p95=ordered[math.ceil(.95*len(ordered))-1],
                maximum=ordered[-1], sum=sum(values))


def packed_seal_totals(stages):
    return dict(
        packed_writes_and_overlap_reads_B=sum(
            val for stage in stages for key, val in stage["packed"].items()
            if key.endswith(("_write_B", "_reread_B"))),
        old_packed_K_reads_B=sum(stage["old_packed_K_B"] for stage in stages),
        fine_B=sum(stage["fine_transfers_B"] for stage in stages),
        coarse_B=sum(stage["coarse_transfers_B"] for stage in stages),
    )


def lifecycle(paid, pairs, archive):
    end = paid["rows"][-1]
    cold = paid["rows"][0]["visible"] - paid["rows"][0]["pool"]
    raw_tail = (cold + end["offset"]) * RAW_BYTES
    candidate_seals = packed_seal_totals(paid["publication"])
    candidate = raw_tail+sum(candidate_seals.values())
    extra_read = sum(stage["input_raw_K_if_reread_B"] for stage in paid["publication"])
    common_v = end["visible"]*RAW_BYTES
    common_norm = sum(stage["value_norm_write_B"] for stage in paid["publication"])
    pub = {"candidate_K": dict(seal_parts_B=candidate_seals, common_raw_tail_write_B=raw_tail,
                               original_sealed_K_input_if_reread_B=extra_read)}
    accounting = {}
    for name in ("candidate", "signed", "split", "full"):
        query = sum(r["query_K_B"][name] for r in pairs)
        if name in ("signed", "split"):
            ref = archive["lifecycle"]["signed" if name == "signed" else "2+1+1"]
            fused = raw_tail+ref["new_K_data_B"]+ref["directory_write_B"]
            reread = ref["unfused_directory_line_read_B"]
            assert fused+common_v+common_norm == ref["direct_fused_total_B"]
        else:
            fused = candidate if name == "candidate" else end["visible"]*RAW_BYTES
            reread = 0
        accounting[name] = dict(
            sum_query_K_B=query, fused_K_publishing_B=fused, prior_directory_reread_K_B=reread,
            query_plus_fused_K_B=query+fused, query_plus_fused_and_prior_directory_reread_K_B=query+fused+reread,
        )
    candidate_totals = accounting["candidate"]
    for name in ("signed", "split"):
        baseline = accounting[name]
        baseline["margin_with_old_comparator_directory_reads_K_B"] = (
            baseline["query_plus_fused_and_prior_directory_reread_K_B"]-candidate_totals["query_plus_fused_K_B"])
        baseline["fully_fused_margin_K_B"] = (
            baseline["query_plus_fused_K_B"]-candidate_totals["query_plus_fused_K_B"])
        baseline["candidate_input_reread_margin_K_B"] = baseline["margin_with_old_comparator_directory_reads_K_B"]-extra_read
    return dict(
        offsets_with_query_reads=SCHEDULE, append_pairs=end["offset"],
        raw_cold_tail_key_write_B=cold*RAW_BYTES, chronological_append_key_write_B=end["offset"]*RAW_BYTES,
        common_V_writes_B=common_v, common_norm_writes_B=common_norm, candidate_publications=pub,
        candidate_peak_resident_K_B=max(r["resident_K_B"] for r in paid["rows"]),
        candidate_peak_resident_index_B=max(
            sum(value for field,value in r["resident_K"].items()
                if field not in ("exact_packed_B", "exact_suffix_B"))
            for r in paid["rows"]),
        candidate_peak_resident_exact_backing_B=max(r["resident_K"]["exact_packed_B"] for r in paid["rows"]),
        candidate_peak_resident_KV_with_norm_B=max(r["resident_K_B"]+r["visible"]*RAW_BYTES+128 for r in paid["rows"]),
        fused_candidate_extra_input_pass_B=extra_read, costs=accounting,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    packet = args.repo / "artifacts/kv-cache-reuse/rolling-pilots"
    paid, verified = [load(args.out / f"{name}.json") for name in ("paid", "verification")]
    # Open comparator receipts only after verifying that the paid run and
    # dense check have each completed the entire predeclared schedule.
    assert tuple(r["offset"] for r in paid["rows"]) == tuple(r["offset"] for r in verified["rows"]) == SCHEDULE
    loaded = {}
    for name, expected in PINS.items():
        path = (packet if name.startswith("regional-hull") else packet/"fresh-holdout") / name
        assert digest(path) == expected
        loaded[name] = load(path)
    conditional = loaded["regional-hull/conditional/ladder.json"]["cases"][-1]
    packed = loaded["regional-hull/packed-backing/ladder-final-center.json"]
    assert conditional["nominal"] == 65536 and tuple(conditional["two_prospective_phases"]) == tuple(paid["phases"])
    assert paid["basis_sha256"] == conditional["fine_basis_sha256"]
    assert paid["coarse_bank_sha256"] == conditional["coarse_bank_sha256"]
    assert paid["exponent_bank_sha256"] == packed["exponent_bank_sha256"]
    reference = loaded["fresh-rolling/L17-G0.json"]
    assert tuple(reference["offsets"]) == SCHEDULE and reference["archive_sha256"] == paid["archive_sha256"]
    assert reference["group"] == 0 and reference["layer"] == 17
    fp32 = loaded["fresh-fp32-g0.json"]
    assert fp32["archive_sha256"] == paid["archive_sha256"]
    life = loaded["review/life-g0.json"]
    pairs = []
    for own, audit, baselines, words, physical in zip(
            paid["rows"], verified["rows"], reference["rows"], fp32["checks"], life["paid_split_rows"], strict=True):
        off = own["offset"]
        assert off == audit["offset"] == baselines["offset"] == words["offset"] == physical["offset"]
        nominal = baselines["progressive"]
        assert own["pool"] == nominal["pool"] and own["visible"] == nominal["pool"]+nominal["tail"]
        assert sha(bytes.fromhex(own["emitted_FP32_le_hex"])) == own["output_sha256"] == audit["output_sha256"]
        assert physical["signed_K_B"] == nominal["signed_K_B"]
        assert physical["terminal_K_B"] == baselines["shorter_prefix"]["paid_K_B"]
        sparse = not own["fallback"]
        same = ({
            "shared_mark": audit["shared_mark_sha256"] == words["posthoc"]["tape_sha256"],
            "stops": own["stops"] == words["stops"] == nominal["stops"],
            "first_entry_and_terminal_heavy": audit["transcript"] == nominal["transcript"],
            "FP32_word_hash": own["output_sha256"] == words["output_words_sha256"],
            "V_bytes": own["V_B"] == nominal["common_V_B"],
        } if sparse else {})
        if sparse:
            assert same["shared_mark"]
        query_bytes = dict(candidate=own["paid_K_B"], signed=physical["signed_K_B"],
                           split=physical["paid_K_B"], full=own["full_BF16_K_B"])
        pairs.append(dict(
            offset=off, visible=own["visible"], pool=own["pool"], query_K_B=query_bytes,
            sampled_equivalence=same, K_parts=own["ledger"],
            candidate_paid_V_B=own["V_B"], candidate_fallback=own["fallback"],
            signed_and_split_paid_V_B=nominal["common_V_B"], query_norm_B=own["norm_B"],
        ))
    stats = {}
    for name in ("full", "signed", "split", "candidate"):
        values = [r["query_K_B"][name] for r in pairs]
        stats[name] = distribution(values)
        if name != "candidate":
            stats[name]["candidate_wins"] = sum(v > r["query_K_B"]["candidate"] for v,r in zip(values,pairs,strict=True))
            stats[name]["candidate_sum_margin_B"] = stats[name]["sum"]-sum(r["query_K_B"]["candidate"] for r in pairs)
    cohort = paid["rows"]
    sparse = [(r,a) for r,a in zip(cohort,verified["rows"],strict=True) if not r["fallback"]]
    report = dict(
        source_sha256=PINS, authenticated_capture_archive_sha256=paid["archive_sha256"],
        run_sha256={name: digest(args.out / f"{name}.json") for name in ("paid", "verification")},
        paid_K_B=stats, lifecycle=lifecycle(paid, pairs, life), rows=pairs, device_timing=None,
        pivot_K_B=distribution([r["pivot_reads"]["K_B"] for r,a in sparse]),
        pivot_exact_pool_rows=distribution([r["pivot_pool_rows"] for r,a in sparse]),
        pivot_fine_rows=distribution([r["pivot_reads"]["fine_rows"] for r,a in sparse]),
        fine_rows=distribution([r["native_rows_with_fine_codes"] for r,a in sparse]),
        fine_fraction=distribution([r["native_rows_with_fine_codes"]/r["pool"] for r,a in sparse]),
        calls_with_full_fine_coverage=sum(r["native_rows_with_fine_codes"] == r["pool"] for r,a in sparse),
        calls_with_full_fine_coverage_at_pivot=sum(r["pivot_reads"]["fine_rows"] == r["pool"] for r,a in sparse),
        calls_with_99p9pct_fine_coverage_at_pivot=sum(r["pivot_reads"]["fine_rows"]/r["pool"] >= .999 for r,a in sparse),
        exact_pool_rows=distribution([r["unique_pool_rows"] for r,a in sparse]),
        conditional_line_B=distribution([r["ledger"]["conditional_lines"] for r,a in sparse]),
        fine_code_B=distribution([r["ledger"]["fine_codes"] for r,a in sparse]),
        spent_K_pivot_share=distribution([r["pivot_reads"]["K_B"]/r["paid_K_B"] for r,a in sparse]),
        candidate_V_B=distribution([r["V_B"] for r in cohort]),
        exact_cap_inequalities_checked=sum(a["exact_cap_checks"] for r,a in sparse),
        head_levels_verified=sum(a["exact_head_level_checks"] for r,a in sparse),
        maximum_paid_directed_RMS=max(max(r.get("upper_RMS", r.get("normalized_error_ceiling"))) for r in cohort),
        maximum_directed_realized_RMS_billionths=max(max(a["directed_realized_RMS_billionths"]) for a in verified["rows"]),
        max_head_ordinary_mass_cap=distribution([max(a["ordinary"]["ordinary_upper"]) for r,a in sparse]),
        max_head_ordinary_mass_realized_directed=distribution([max(a["ordinary_unopened_fraction_directed"]) for r,a in sparse]),
        calls_certifying_ordinary_2p5pct_all_heads=sum(max(a["ordinary"]["ordinary_upper"]) <= .025 for r,a in sparse),
        calls_with_realized_ordinary_2p5pct_all_heads=sum(max(a["ordinary_unopened_fraction_directed"]) <= .025 for r,a in sparse),
        paid_fallbacks=sum(r["fallback"] for r in cohort),
        matching_calls={field: sum(r["sampled_equivalence"].get(field, False) for r in pairs)
                       for field in ("shared_mark","stops","first_entry_and_terminal_heavy","FP32_word_hash","V_bytes")},
    )
    json_dump(args.out / "summary.json", report)
    print(json.dumps({name: val for name,val in report.items() if name not in ("rows","lifecycle","source_sha256")}, indent=2))
    print(json.dumps(report["lifecycle"], indent=2))


if __name__ == "__main__":
    main()
