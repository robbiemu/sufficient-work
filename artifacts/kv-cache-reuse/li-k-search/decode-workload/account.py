"""Join measured cold data with the physical writer and three registered schedules."""
import argparse
from pathlib import Path

from protocol import ARMS, HERE, KINDS, LAYERS, LEAF, LINE, POSITIONS, ROW, file_sha, load_json, save

EAGER = "fine_eager"
RAW = "raw_K"
BLOCK = "append_complete_blocks"
MATCH = "append_frozen_pool"
WHOLE = "whole_prefix_seven"
NATIVE = "whole_prefix_native"
CONTROLS = ("cap", EAGER, RAW, BLOCK, MATCH, WHOLE, NATIVE)
METHODS = (*ARMS, EAGER, RAW, BLOCK, MATCH, WHOLE, NATIVE)
PHASES = {"early_two": [0, 1], "long_sixteen": list(range(2, 18)), "all_eighteen": list(range(18))}
SCHEDULES = ("requested_pools", "every_fine_seal")


def total_or_none(values):
    return None if any(v is None for v in values) else sum(values)


def cold(call, kind):
    controls = call["controls"][kind]
    rows = {}
    scratch = {}
    for a in (r for r in call["compact"] if r["criterion"] == kind):
        arm = a["arm"]
        if a["status"] != "issued":
            rows[arm] = None
            scratch[arm] = None
            continue
        rows[arm] = a["cold_source_index_B"]
        assert rows[arm] == sum(a["charged_sources"].values())
        private = a["compact_private_scratch"]
        scratch[arm] = {"named_common_buffers_B": a["common_scratch"]["sum_named_common_buffers_B"],
                        "materialized_private_logical_accesses_B": private["private_accesses"]["logical_total_B"] if private else 0,
                        "private_peak_payload_upper_B": private["private_buffer_peak_including_fused_tile_upper_B"] if private else 0}
    eager = controls["eager"]
    rows[EAGER] = eager.get("best_global_eager_index_and_KV_B")
    full = controls["full_key_issuer"]
    if full.get("status") == "failure":
        rows.update({m: None for m in (RAW, BLOCK, MATCH, WHOLE, NATIVE)})
        return rows, scratch
    scores_and_values = full["original_V_B"] + full["value_norm_metadata_B"]
    assert full["value_norm_metadata_B"] == (call["frozen_pool"]*2 if kind == "RMS_value" else 0)
    rows[RAW] = full["cold_raw_score_index_and_KV_B"]
    assert rows[RAW] == scores_and_values + call["rows"]*ROW
    for label in (BLOCK, MATCH):
        charges = controls[label]
        assert charges["cold_K_B"] == sum(charges["sources"].values())
        assert charges["sources"]["all_immutable_frames_B"] % LINE == 0
        rows[label] = scores_and_values + charges["cold_K_B"]
    rows[WHOLE] = scores_and_values + call[WHOLE]["winner"]["frame_B"]
    rows[NATIVE] = scores_and_values + call["native_prefix"]["selected_B"]
    assert rows[NATIVE] == full["cold_whole_packed_K_plus_norm_and_V_B"]
    return rows, scratch


def writer(calls, events, method, kind, schedule):
    end = calls[-1]
    g = end["frozen_pool"] // LEAF
    fields = {}
    if kind == "RMS_value":
        fields.update({"original_V_read_for_sealed_norms_B": g*LEAF*ROW,
                       "immutable_norm_writes_B": g*LEAF*2})
    if method in (*ARMS, EAGER):
        fields.update({"raw_original_K_at_fine_seals_B": g*LEAF*ROW,
                       "raw_fine_immutable_writes_B": g*8704,
                       "fine_descriptor_prior_reads_B": g*LINE,
                       "fine_descriptor_writes_including_initial_B": (g+1)*LINE})
        needed = set(c["frozen_pool"]//LEAF for c in calls)
        snapshots = [s for s in events["fine_snapshot_events"] if s["seal"] <= g and
                     (s["seal"] in needed or schedule == "every_fine_seal")]
        assert len(snapshots) == (len(needed) if schedule == "requested_pools" else g)
        fields.update({"global_raw_fine_snapshot_reads_B": sum(s["raw_snapshot_read_B"] for s in snapshots),
                       "global_selected_fine_snapshot_writes_B": sum(s["global_snapshot_write_B"] for s in snapshots)})
        if method in ("chord", "quadratic"):
            radius_extent = ((g*2 + LINE-1)//LINE)*LINE
            fields.update({"spectral_immutable_mean_writes_B": g*256,
                           "spectral_radius_line_writes_B": g*LINE,
                           "spectral_prior_radius_line_reads_B": g*LINE-radius_extent,
                           "spectral_descriptor_writes_including_initial_B": (g+1)*LINE,
                           "spectral_descriptor_prior_reads_B": g*LINE})
    elif method in (BLOCK, MATCH):
        limit = end["complete_K_blocks"] if method == BLOCK else g
        selected = events["append_block_events"][:limit]
        assert len(selected) == limit and selected[-1]["block"] == limit-1
        fields["block_archive_initial_descriptor_write_B"] = events["initial_block_archive_descriptor_write_B"]
        for e in selected:
            for name, value in e["writer"].items():
                label = "block_archive_" + name
                fields[label] = fields.get(label, 0) + value
        assert fields["block_archive_frame_write_B"] == selected[-1]["end_byte"]
        assert fields["block_archive_directory_prior_line_read_B"] == (
            limit - (limit+15)//16)*LINE
    elif method in (WHOLE, NATIVE):
        fields["whole_prefix_original_K_reads_B"] = sum(c["rows"]*ROW for c in calls)
        fields["whole_prefix_selected_frame_writes_B"] = sum(
            c[WHOLE]["winner"]["frame_B"] if method == WHOLE else c["native_prefix"]["selected_B"]
            for c in calls)
    elif method != RAW:
        raise KeyError(method)
    return fields


def compare(costs):
    report = {}
    for arm in ARMS:
        control = [n for n in CONTROLS if n != arm]
        values = [costs[m] for m in [arm, *control]]
        if any(v is None for v in values):
            report[arm] = None
            continue
        delta = {n: costs[n]-costs[arm] for n in control}
        report[arm] = {"savings_relative_to_control_B": delta,
                       "strictly_beats_every_control": min(delta.values()) > 0,
                       "margin_vs_lowest_control_B": min(delta.values())}
    return report


def compute(directory):
    per_call, lifecycle, trajectories = [], [], []
    for layer in LAYERS:
        source = load_json(directory / f"receipt-{layer:02}.json")
        artifact = directory / f"writer-{layer:02}.json"
        assert source["writer_sha256"] == file_sha(artifact)
        events = load_json(artifact)
        assert source["capture_layer_sha256"] == events["capture_layer_sha256"]
        calls = source["calls"]
        assert [c["position"] for c in calls] == list(POSITIONS)
        assert [c["frozen_pool"]//128 for c in calls] == [31]*2 + [127]*16
        assert [c["complete_K_blocks"] for c in calls] == [32]*2 + [128]*16
        for kind in KINDS:
            costs = []
            for c in calls:
                row, scratch = cold(c, kind)
                costs.append(row)
                per_call.append({"layer": layer, "position": c["position"], "criterion": kind,
                                 "cold_source_index_B": row, "comparisons": compare(row), "scratch": scratch})
            for phase, indices in PHASES.items():
                selected = [calls[i] for i in indices]
                for sched in SCHEDULES:
                    ingress = selected[-1]["rows"]*2*ROW
                    q_io = sum(c["common_query_B"]+c["common_FP32_result_B"] for c in selected)
                    results = {}
                    for method in METHODS:
                        bill = writer(selected, events, method, kind, sched)
                        build = sum(bill.values())
                        reads = total_or_none([costs[i][method] for i in indices])
                        subtotal = None if reads is None else reads+build
                        results[method] = {"build_ledger": bill, "build_B": build,
                            "cold_sum_B": reads, "build_plus_cold_B": subtotal,
                            "with_common_ingress_and_Q_output_B": None if subtotal is None else subtotal+ingress+q_io}
                    body = {m: v["build_plus_cold_B"] for m, v in results.items()}
                    lifecycle.append({"phase": phase, "layer": layer, "criterion": kind, "fine_publication": sched,
                        "count": len(selected), "common_original_KV_ingress_B": ingress,
                        "common_query_plus_output_B": q_io, "methods": results, "comparisons": compare(body)})
                    if phase == "long_sixteen" and sched == "requested_pools":
                        curve = []
                        for j in range(1, len(selected)+1):
                            prefix = selected[:j]
                            totals = {}
                            for method in METHODS:
                                amount = total_or_none([costs[i][method] for i in indices[:j]])
                                totals[method] = (None if amount is None else amount +
                                                  sum(writer(prefix, events, method, kind, sched).values()))
                            curve.append({"count": j, "build_plus_observed_cold_B": totals,
                                          "comparisons": compare(totals)})
                        trajectories.append({"layer": layer, "criterion": kind, "cumulative": curve})
    combined = []
    cold_summary = []
    for phase, indices in PHASES.items():
        positions = {POSITIONS[i] for i in indices}
        for kind in KINDS:
            for scope in (*LAYERS, "all_three_layers"):
                rows = [r for r in per_call if r["criterion"] == kind and r["position"] in positions
                        and (scope == "all_three_layers" or r["layer"] == scope)]
                sums = {m: total_or_none([r["cold_source_index_B"][m] for r in rows]) for m in METHODS}
                cold_summary.append({"phase": phase, "layer": scope, "criterion": kind, "n": len(rows),
                    "cold_sum_B": sums, "comparisons_of_fixed_sums": compare(sums),
                    "calls_strictly_beating_all_controls": {a: sum(bool(r["comparisons"][a] and
                        r["comparisons"][a]["strictly_beats_every_control"]) for r in rows) for a in ARMS}})
            for sched in SCHEDULES:
                rows = [r for r in lifecycle if (r["phase"], r["criterion"], r["fine_publication"]) == (phase, kind, sched)]
                assert len(rows) == len(LAYERS)
                totals = {m: {k: total_or_none([r["methods"][m][k] for r in rows])
                              for k in ("build_B", "cold_sum_B", "build_plus_cold_B", "with_common_ingress_and_Q_output_B")}
                          for m in METHODS}
                combined.append({"phase": phase, "criterion": kind, "fine_publication": sched,
                    "common_original_KV_ingress_B": sum(r["common_original_KV_ingress_B"] for r in rows),
                    "common_query_plus_output_B": sum(r["common_query_plus_output_B"] for r in rows),
                    "methods": totals, "comparisons": compare({m: v["build_plus_cold_B"] for m,v in totals.items()})})
    return {"per_call": per_call, "cold_summary": cold_summary, "lifecycle": lifecycle,
            "sum_fixed_method_over_three_layers": combined, "long_prefix_trajectory": trajectories,
            "policy_sha256": file_sha(HERE / "policy.sha256")}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipts", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    save(args.output, compute(args.receipts))
