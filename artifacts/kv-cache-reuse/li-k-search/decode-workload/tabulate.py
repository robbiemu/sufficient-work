"""Cross-check the sealed receipts and expose every requested cold call as a CSV."""
import argparse
import csv
from pathlib import Path

from account import METHODS, PHASES, SCHEDULES
from protocol import ARMS, HERE, KINDS, LAYERS, LINE, POSITIONS, ROW, SEARCH, file_sha, load_json, save


def gate(head, kind):
    a = head["retained_lower_ticks"]
    u = head["unopened_upper_ticks"]
    if a <= 0:
        return False
    if kind == "mass_1_over_40":
        return 39*u <= a
    e = u+head["retained_rounding_allowance_ticks"]
    if u == 0 and 512*e <= a:
        return True
    b = head["unopened_upper_weight_times_norm"] + head["retained_rounding_times_norm"]
    sa = head["retained_lower_weight_times_norm"]
    sa2 = head["retained_lower_weight_times_squared_norm"]
    return e <= a and sa2 > 0 and (500*129*(a*b+e*sa))**2 <= (23*128)**2 * a**3 * sa2


def check(directory, summary):
    old_frames_path = SEARCH / "review" / "root-aggregate-controls" / "full-key-codecs.json"
    old_frames = {(r["layer"], r["rows"]): r["codec"]
                  for r in load_json(old_frames_path)["calls"] if r["panel"] == "cpython"}
    out = {"prior_seven_transform_receipt_sha256": file_sha(old_frames_path), "layers": []}
    counts = {}
    for layer in LAYERS:
        writer = load_json(directory / f"writer-{layer:02}.json")
        result = load_json(directory / f"receipt-{layer:02}.json")
        old_path = SEARCH / "aggregate-native" / "results" / f"writer-{layer:02}.json"
        before = load_json(old_path)
        snapshots = writer["fine_snapshot_events"]
        assert len(snapshots) == 127
        prior_events = before["fine_global_archive_events"]
        assert all(all(a[k] == v for k,v in b.items()) for a,b in zip(snapshots,prior_events,strict=True))
        prior_bytes = before["spectral_extra_cumulative_publication_reads_writes_B"]
        source_matches = all(all(all(r["checks"].values()) for r in c["checks"])
                             for c in result["checks_against_preexisting_four_call_controls"])
        count = {"attempted": 0, "issued": 0, "head_certificates_recomputed": 0,
                 "reported_failures": [], "eager_control_failures": [], "full_K_control_failures": []}
        selected_forms = set()
        for j,c in enumerate(result["calls"]):
            assert c["position"] == POSITIONS[j]
            assert {(r["arm"],r["criterion"]) for r in c["compact"]} == {(a,k) for a in ARMS for k in KINDS}
            assert len(c["compact"]) == len(ARMS)*len(KINDS)
            for r in c["compact"]:
                count["attempted"] += 1
                if r["status"] != "issued":
                    count["reported_failures"].append([c["rows"],r["criterion"],r["arm"],r["exception"]])
                    continue
                count["issued"] += 1
                selected_forms.add(r["opening"]["base_layout"])
                assert r["cold_source_index_B"] == sum(r["charged_sources"].values())
                assert r["bought_original_K_rows"] * ROW == r["charged_sources"]["original_K_B"]
                assert r["bought_original_V_rows"] * ROW == r["charged_sources"]["original_V_B"]
                assert r["charged_sources"]["external_tape_B"] == 0
                for h in r["head_results"]:
                    assert gate(h, r["criterion"])
                    assert h["dense_omitted_upper_ticks"] <= h["unopened_upper_ticks"]
                    if r["criterion"] == "RMS_value":
                        assert h["dense_omitted_upper_weight_times_norm"] <= h["unopened_upper_weight_times_norm"]
                        assert h["dense_original_RMS_error_upper_times_1e8"] <= 5_000_000
                    count["head_certificates_recomputed"] += 1
            for kind, b in c["controls"].items():
                for name in ("eager","full_key_issuer"):
                    if b[name].get("status") == "failure":
                        field = "eager_control_failures" if name == "eager" else "full_K_control_failures"
                        count[field].append([c["rows"],kind,b[name]["exception"]])
                if b["full_key_issuer"].get("status") != "failure":
                    for name in ("append_complete_blocks","append_frozen_pool"):
                        v = b[name]
                        cold = v["sources"]
                        f = writer["append_block_events"][v["blocks"]-1]["end_byte"]
                        assert cold == {"descriptor_B": LINE, "directory_B": ((v["blocks"]+15)//16)*LINE,
                                        "all_immutable_frames_B": f, "unsealed_original_K_B": v["tail_rows"]*ROW}
            if j < 4:
                known = old_frames[layer,c["rows"]]
                measured = c["whole_prefix_seven"]
                assert measured["original_words_sha256"] == known["source_sha256"]
                assert measured["winner"]["frame_B"] == known["selected_frame_B"]
                assert measured["winner"]["codec"] == known["selected_codec"]
                for a,b in zip(measured["candidates"],known["candidates"],strict=True):
                    assert all(a[k] == b[k] for k in ("id","codec","payload_B","frame_B","frame_sha256"))
        for row in (r for r in summary["lifecycle"] if r["layer"] == layer and r["phase"] == "long_sixteen"):
            lines = row["methods"]["quadratic"]["build_ledger"]
            assert sum(v for k,v in lines.items() if k.startswith("spectral_")) == prior_bytes
        first_strict = {}
        for kind in KINDS:
            long_rows = [r for r in summary["per_call"] if r["layer"] == layer
                         and r["criterion"] == kind and r["position"] >= POSITIONS[2]]
            differences = {r["cold_source_index_B"]["raw_K"] - r["cold_source_index_B"]["append_complete_blocks"]
                           for r in long_rows if r["cold_source_index_B"]["raw_K"] is not None}
            if len(differences) == 1 and len(long_rows) == 16 and all(
                    r["cold_source_index_B"]["raw_K"] is not None for r in long_rows):
                gain, = differences
                curve = next(r["cumulative"] for r in summary["long_prefix_trajectory"]
                             if r["layer"] == layer and r["criterion"] == kind)
                construction = curve[0]["build_plus_observed_cold_B"]["append_complete_blocks"] - (
                    curve[0]["build_plus_observed_cold_B"]["raw_K"] - gain)
                observed = [r["count"] for r in curve if r["build_plus_observed_cold_B"]["append_complete_blocks"]
                            < r["build_plus_observed_cold_B"]["raw_K"]]
                implied = [j for j in range(1,17) if j*gain > construction]
                assert observed == implied
                first_strict[kind] = {"raw_minus_append_per_cold_call_B":gain,
                                      "append_archive_extra_build_B":construction,
                                      "first_observed_count_strictly_below_raw":min(observed,default=None)}
        counts[layer] = count
        out["layers"].append({"layer":layer,"prior_writer_sha256":file_sha(old_path),
             "all_127_fine_snapshot_reads_writes_equal_archived_writer":True,
             "all_overlapping_seven_layout_payloads_frames_and_hashes_equal":True,
             "all_overlapping_old_control_fingerprints_equal":source_matches,
             "long_spectral_write_and_RMW_equals_archived_writer_B":prior_bytes,
             "fine_snapshot_forms_used_for_queries":sorted(selected_forms),"issuance":count,
             "complete_block_archive_vs_raw_control":first_strict})
    out["totals"] = {k:sum(c[k] for c in counts.values()) for k in
                     ("attempted","issued","head_certificates_recomputed")}
    return out


def export(directory, summary_path, output):
    table = load_json(summary_path)
    output.mkdir(exist_ok=True, parents=True)
    with (output/"calls.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["layer","zero_based_position","rows","span","criterion",*METHODS])
        for r in sorted(table["per_call"],key=lambda r:(r["layer"],r["position"],r["criterion"])):
            writer.writerow([r["layer"],r["position"],r["position"]+1,
                             "early" if r["position"] < 16384 else "consecutive_long",r["criterion"],
                             *[r["cold_source_index_B"][m] for m in METHODS]])
    with (output/"lifecycle.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["layer","span","criterion","fine_publication","method","build_B","cold_sum_B",
                         "build_plus_cold_B","common_original_KV_ingress_B","common_query_and_output_B",
                         "with_common_ingress_and_Q_output_B"])
        for scope, rows in ((None,table["lifecycle"]),("all_three_layers",table["sum_fixed_method_over_three_layers"])):
            for r in rows:
                for m in METHODS:
                    row = r["methods"][m]
                    writer.writerow([scope if scope is not None else r["layer"],r["phase"],r["criterion"],
                        r["fine_publication"],m,row["build_B"],row["cold_sum_B"],row["build_plus_cold_B"],
                        r["common_original_KV_ingress_B"],r["common_query_plus_output_B"],
                        row["with_common_ingress_and_Q_output_B"]])
    result = check(directory,table)
    result.update({"summary_sha256":file_sha(summary_path),"calls_csv_sha256":file_sha(output/"calls.csv"),
                   "lifecycle_csv_sha256":file_sha(output/"lifecycle.csv")})
    save(output/"author-checks.json",result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipts", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args=parser.parse_args()
    export(args.receipts,args.summary,args.output_dir)
