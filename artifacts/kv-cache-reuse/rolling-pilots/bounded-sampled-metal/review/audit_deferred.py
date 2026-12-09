"""Recompute v2 ordering, paired wall-time differences and paid traffic from raw receipts."""
import argparse
from collections import Counter
from itertools import permutations
from pathlib import Path
import json
from math import ceil

from audit import load, stats


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("packet",type=Path)
    ap.add_argument("individual",type=Path)
    ap.add_argument("output",type=Path)
    a=ap.parse_args()
    initial=load(a.individual)
    cd=load(a.packet/"controls.json")
    comp=load(a.packet/"component.json")
    data=load(a.packet/"deferred.json")
    assert len(initial)==len(data)==len(cd)==len(comp)==2
    result=[]
    full_set=("deferred","eager_trim","complete")
    for meta,ctl,component,row in zip(initial,cd,comp,data):
        assert row["offset"]==meta["offset"]==ctl["offset"]==component["offset"]
        n,pool,tail=meta["QKV_rows"]
        assert (row["n"],row["pool"])==(n,pool)
        assert row["publication"] is None if row["offset"]==382 else row["publication"]==ctl["publication"]
        assert row["sparse_driver_explicit_fixed_workspace_B"]==2048*4+2048*4*8+64*4*129*8+4*128*4
        assert row["common_raw_V_capacity_B"]==data[1]["n"]*256
        assert row["sparse_driver_allocated_at_init_B"]>=row["common_raw_V_capacity_B"]+row["sparse_driver_explicit_fixed_workspace_B"]
        assert row["native_input_delta_B"]==row["native_live_with_inputs_B"]-row["native_live_before_B"]
        assert row["native_live_before_B"]==row["native_after_releasing_this_phase_B"]
        assert row["native_input_delta_B"]>=n*2*128*2+4*128*2
        trials=row["trials"]
        assert len(trials)%6==0
        assert [r["trial"] for r in trials]==list(range(len(trials)))
        counts=Counter(tuple(r["order"]) for r in trials)
        assert counts=={combo:len(trials)//6 for combo in permutations(full_set)}
        expr=meta["sampled_all_gate_levels"]
        chosen=meta["nonzero_coeffs_by_head"]
        st=sum(min(64,ceil(rs/32)) for rs in chosen)
        retained=meta["sampled_metrics"]
        for e in trials:
            for arm in full_set:
                receipt=e[arm]
                assert len(receipt["bounds"])==4 and max(receipt["bounds"])<=.05
                if arm=="complete":
                    assert max(receipt["bounds"])==meta["complete_max_final_cert"]
                    assert receipt["word_sha256"]==component["issued_sha256"]["fused_dense"]
                    continue
                assert receipt["bounds"]==ctl["issuer_upper"]
                assert receipt["stops"]==ctl["stop"] and receipt["transcript"]==ctl["transcript"]
                assert receipt["word_sha256"]==meta["returned_fp32_sha256"]
                assert receipt["matches_CPU_FP32_words"]==512
                met=receipt["metrics"]
                assert met["submissions"]+met["skipped_by_radius"]==met["evaluated_head_levels"]==expr
                for k in ('distinct_K_B','distinct_V_B','measured_miss_K_B','no_retention_K_request_B',
                          'host_gate_cache_current_size','occupied_line_payload_B','source_seen_diagnostic_B',
                          'physical_line_cache_payload_capacity_B','score_cert_and_event_arrays_B','dense_source_V_seen_by_host_guard_B'):
                    assert met[k]==retained[k]
                if arm=="eager_trim":
                    for k in ('explicit_staging_B','summed_logical_V_B','peak_rows_in_dispatch',
                              'submissions','partials_write_read_B'):
                        assert met[k]==retained[k]
                    assert met["skipped_by_radius"]==0
                else:
                    assert met["submissions"]==4 and met["skipped_by_radius"]==expr-4
                    assert met["explicit_staging_B"]==sum(chosen)*12+4*(512+32)
                    assert met["partials_write_read_B"]==2*st*129*8
                    assert met["peak_rows_in_dispatch"]==max(chosen)
                    assert met["summed_logical_V_B"]==sum(chosen)*256
        summaries={name:stats([r[name]["wall_us"] for r in trials]) for name in full_set}
        pairs={}
        for target in ("eager_trim","complete"):
            deltas=[r["deferred"]["wall_us"]-r[target]["wall_us"] for r in trials]
            pairs[target]={"delta_us":stats(deltas),"deferred_wins":sum(d<0 for d in deltas)}
        result.append({"offset":row["offset"],"rounds":len(trials),"time_us":summaries,"paired":pairs,
              "stops":ctl["stop"],"skips":expr-4,"emits":4,
              "deferred_device_us":stats([r["deferred"]["metrics"]["device_us"] for r in trials]),
              "eager_device_us":stats([r["eager_trim"]["metrics"]["device_us"] for r in trials]),
              "complete_native_us":stats([r["complete"]["native_us"] for r in trials]),
              "unique_partial_extent_read_write_B":2*st*129*8,
              "partial_all_read_operand_and_unique_write_B":st*(129+2*128)*8,
              "candidate_common_raw_V_capacity_B":row["common_raw_V_capacity_B"],
              "candidate_device_workspace_B":row["sparse_driver_explicit_fixed_workspace_B"],
              "sampled_only_driver_allocation_B":row["sparse_driver_allocated_at_init_B"],
              "native_input_delta_B":row["native_input_delta_B"],
              "native_live_with_warmed_kernels_B":row["native_after_warmed_and_output_released_B"]})
    a.output.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")

if __name__=="__main__":
    main()

