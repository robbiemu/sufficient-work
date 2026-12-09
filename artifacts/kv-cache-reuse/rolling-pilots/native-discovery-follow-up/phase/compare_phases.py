"""Compare complete paid phase runs to the pinned packed-reader cohort."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import sys

COHORT_SUMMARY = "acbb0ca18f7db4593b6ff7abf392184246f11c683f294f2829dbbd25969d9031"


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def summarize(slot_count, base, base_paid, base_checked, run, compare):
    paid, checked = (read(run / f"{name}.json") for name in ("paid", "verification"))
    layout_identity = (paid["archive_sha256"], paid["basis_sha256"], paid["exponent_bank_sha256"])
    assert layout_identity == (base_paid["archive_sha256"], base_paid["basis_sha256"], base_paid["exponent_bank_sha256"])
    assert paid["schedule"] == base_paid["schedule"] == list(compare.SCHEDULE)
    slots = tuple(paid["regional_phase_positions"])
    bank_digests = paid["coarse_bank_sha256"]
    assert len(bank_digests) == len(slots) == slot_count
    assert [bank_digests[0], bank_digests[-1]] == base_paid["coarse_bank_sha256"]
    assert [slot for slot in slots if slot in base_paid["phases"]] == base_paid["phases"]
    pairs = []
    for item, original, verified, original_check, baseline in zip(
        paid["rows"], base_paid["rows"], checked["rows"], base_checked["rows"], base["rows"], strict=True
    ):
        offset = item["offset"]
        assert original["offset"] == verified["offset"] == original_check["offset"] == baseline["offset"] == offset
        assert item["visible"] == original["visible"] and item["pool"] == original["pool"]
        assert item["fallback"] == original["fallback"] is False
        chosen = min(slots, key=lambda slot: (abs(item["visible"] - 1 - slot), slot))
        assert chosen == item["selected_phase"] and slots[item["phase_slot"]] == chosen
        assert sha256(bytes.fromhex(item["emitted_FP32_le_hex"])).hexdigest() == item["output_sha256"]
        assert item["output_sha256"] == verified["output_sha256"] == original["output_sha256"]
        assert item["stops"] == original["stops"] and item["upper_RMS"] == original["upper_RMS"]
        assert verified["shared_mark_sha256"] == original_check["shared_mark_sha256"]
        assert verified["transcript"] == original_check["transcript"]
        assert verified["exact_pivot"] == original_check["exact_pivot"]
        assert verified["directed_realized_RMS_billionths"] == original_check["directed_realized_RMS_billionths"]
        assert item["V_B"] == original["V_B"] and item["norm_B"] == original["norm_B"]
        k_reads = {**baseline["query_K_B"], "candidate": item["paid_K_B"]}
        pairs.append(dict(
            offset=offset, selected_phase=chosen, phase_gap=abs(item["visible"] - 1 - chosen),
            pool=item["pool"], query_K_B=k_reads, V_B=item["V_B"], norm_B=item["norm_B"],
            original_K_B=original["paid_K_B"], pivot_K_B=item["pivot_reads"]["K_B"],
            pivot_fine_rows=item["pivot_reads"]["fine_rows"], fine_rows=item["native_rows_with_fine_codes"],
            ordinary_upper=max(verified["ordinary"]["ordinary_upper"]),
            realized_ordinary_upper=max(verified["ordinary_unopened_fraction_directed"]),
            realized_RMS_billionths=max(verified["directed_realized_RMS_billionths"]),
            paid_RMS_upper=max(item["upper_RMS"]),
        ))
    assert len(pairs) == len(compare.SCHEDULE)
    ledger = base["lifecycle"]["costs"]
    costs = {}
    stage_parts = compare.packed_seal_totals(paid["publication"])
    candidate_pub = sum(stage_parts.values()) + base["lifecycle"]["candidate_publications"]["candidate_K"]["common_raw_tail_write_B"]
    for reader, old in ledger.items():
        k_reads = [pair["query_K_B"][reader] for pair in pairs]
        v_reads = [pair["query_K_B"]["full"] if reader == "full" else pair["V_B"] + pair["norm_B"] for pair in pairs]
        k_writes = candidate_pub if reader == "candidate" else old["fused_K_publishing_B"]
        v_writes = base["lifecycle"]["common_V_writes_B"]
        if reader != "full":
            v_writes += base["lifecycle"]["common_norm_writes_B"]
        costs[reader] = dict(
            K_B=compare.distribution(k_reads),
            combined_query_KV_B=compare.distribution([k + v for k,v in zip(k_reads,v_reads,strict=True)]),
            fused_K_publication_B=k_writes, fused_V_including_norm_B=v_writes,
            K_fused_lifecycle_B=sum(k_reads) + k_writes,
            KV_fused_lifecycle_B=sum(k_reads) + sum(v_reads) + k_writes + v_writes,
            candidate_query_key_wins=sum(pair["query_K_B"]["candidate"] < k for pair,k in zip(pairs,k_reads,strict=True)),
        )
    return dict(
        slots=slots, source_sha256={file: digest(run / f"{file}.json") for file in ("paid", "verification")},
        publication=dict(parts_B=stage_parts, additional_unfused_K_reread_B=sum(
            stage["input_raw_K_if_reread_B"] for stage in paid["publication"])),
        costs=costs, pivots_K_B=compare.distribution([r["pivot_K_B"] for r in pairs]),
        fine_rows=compare.distribution([r["fine_rows"] for r in pairs]),
        full_fine_calls=sum(r["fine_rows"] == r["pool"] for r in pairs),
        nearly_full_fine_pivots=sum(r["pivot_fine_rows"] / r["pool"] >= .999 for r in pairs),
        peak_resident_key_B=max(r["resident_K_B"] for r in paid["rows"]),
        peak_witness_bank_B=max(r["resident_K"]["conditional_B"] for r in paid["rows"]),
        ordinary_2p5_caps=sum(r["ordinary_upper"] <= .025 for r in pairs),
        ordinary_2p5_realized=sum(r["realized_ordinary_upper"] <= .025 for r in pairs),
        ordinary_upper=compare.distribution([r["ordinary_upper"] for r in pairs]),
        largest_directed_guard=max(r["paid_RMS_upper"] for r in pairs),
        largest_directed_realized_RMS_billionths=max(r["realized_RMS_billionths"] for r in pairs),
        checked_head_levels=sum(r["exact_head_level_checks"] for r in checked["rows"]),
        paired_fp32_vectors=4 * len(pairs), rows=pairs,
    )


def main():
    parser = ArgumentParser(description=__doc__)
    for name in ("cohort", "two", "nine", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.cohort))
    import compare
    base = read(args.cohort / "summary.json")
    base_paid = read(args.cohort / "paid.json")
    base_checked = read(args.cohort / "verification.json")
    assert digest(args.cohort / "summary.json") == COHORT_SUMMARY
    for path in ("paid", "verification"):
        assert digest(args.cohort / f"{path}.json") == base["run_sha256"][path]
    results = {count: summarize(count, base, base_paid, base_checked, run, compare)
               for count, run in ((2, args.two), (9, args.nine))}
    output = dict(matched_summary_sha256=digest(args.cohort / "summary.json"), results=results)
    compare.json_dump(args.output, output)
    for count, result in results.items():
        print(json.dumps(dict(banks=count, **{key: value for key, value in result.items() if key != "rows"}),
                         indent=2))


if __name__ == "__main__":
    main()
