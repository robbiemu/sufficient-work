"""Bind independent frames, head decisions and logical ledgers to the sealed author receipts."""
import argparse
from pathlib import Path
from types import SimpleNamespace
import sys

import numpy as np

from sources import ARMS, CAP, HERE, KINDS, LAYERS, POSITIONS, SEARCH, SUBJECT, arrays, file_hash, manifest, read, sha, write
sys.path.insert(0,str(HERE.parent/"small-scratch"))
from traffic import compact_ledger
sys.path.insert(0,str(HERE.parent/"aggregate-mass"))
from arithmetic import scalar_norms


def common(a, i, r, nr):
    n,p=i["rows"],i["pool"]
    buffers={"raw_native_dot_table_B":16*n,"original_K_seen_bitmap_B":n,"retained_lower_upper_tick_tables_B":32*n,
             "native_support_cap_tickets_B":16*p,"raw_support_bound_current_and_coarse_B":32*p,
             "low_plane_paid_bitmap_B":p//4,"probe_order_IDs_B":8*i["rank_count"],"original_V_staging_capacity_B":256*n,
             "original_V_seen_bitmap_B":n,"block_support_vectors_B":2080*(p//128),
             "prepaid_decoded_index_payload_B":128+8704*(p//128),"decoded_norms_B":0 if nr is None else nr.nbytes}
    assert a["common_scratch"]["named_common_buffers_B"]==buffers
    assert a["common_scratch"]["sum_named_common_buffers_B"]==sum(buffers.values())
    assert a["common_scratch"]["native_exp_cache_entries"]==r["expected_native_exp_cache_entries"]
    assert a["common_scratch"]["native_exp_factor_interval_count"]==2048
    return sum(buffers.values())


def expect(a, names):
    for k,v in names.items():
        assert a[k]==v,(k,a[k],v)


def check_call(a, i, b, words):
    n,p=i["rows"],i["pool"]
    norm_codes,norms,unit=scalar_norms(words[:n])
    assert unit==i["norm_unit"]
    expect(a,{"position":n-1,"rows":n,"frozen_pool":p,"complete_K_blocks":n//128,
              "common_query_B":512,"common_FP32_result_B":1024,"spectral_wire_sha256":i["spectral_sha256"],
              "norm_wire_sha256":i["norm_wire_sha256"],"globally_packed_fine_B":i["fine_B"],
              "whole_prefix_seven":b["whole_prefix_seven"],"native_prefix":b["native_prefix"]})
    assert sha(norm_codes[:p].tobytes())==i["norm_wire_sha256"]
    cases, scratch=[],{}
    initial=np.unpackbits(np.frombuffer(bytes.fromhex(i["initial_selected_K_bitmap_hex"]),dtype="u1"),bitorder="little")[:n].astype(bool)
    assert int(initial.sum())==i["initial_K_rows"] and len(initial)==n
    # The independent traffic formula consults per-block Q0 and just the SUM of nonzero digit lookups.
    # Reconstitute precisely those sufficient inputs from our decision transcript.
    groups=[]
    for h in (0,1):
        indices=set(i["second_pass_blocks_by_head"][h])
        digits=i["expanded_nonzero_digit_refs_by_head"][h]
        groups.append([SimpleNamespace(Q0=g in indices,digit_refs=digits if g==0 else 0) for g in range(p//128)])
    matched={ (r["criterion"],r["arm"]):r for r in a["compact"]}
    assert len(matched)==6
    for r in i["compact"]:
        k,arm=r["criterion"],r["arm"]
        item=matched[k,arm]
        assert item["status"]=="issued" and item["whole_cold_query_tracemalloc_live_peak_B"] is None
        for field in ("arm","criterion","charged_sources","cold_source_index_B","bought_K_ID_sha256","retained_ID_union_sha256",
                "postdecision_original_K_words_in_ID_order_sha256","postdecision_original_V_words_in_ID_order_sha256",
                "bought_original_K_rows","bought_original_V_rows","norm_common_divisor","initial_unopened_bounds_by_head"):
            assert r[field]==item[field],(n,k,arm,field)
        assert item["cold_source_index_B"]==sum(item["charged_sources"].values())
        opening={"actual_max_dot":i["maxima"],"base_code_B":i["fine_B"],"base_layout":i["fine_format"],"base_wire_sha256":i["fine_sha256"],
                 "external_tape_B":0,"external_tape_wire_sha256":None,"fine_lines":i["paid_fine_lines"],
                 "frozen_firstlevel_source_index_B":i["fine_B"]+256*(i["initial_K_rows"]+i["initial_V_rows"]),
                 "initial_K":i["initial_K_rows"],"initial_K_ID_sha256":i["initial_K_IDs"],"initial_V":i["initial_V_rows"],
                 "pool_hit_IDs":[],"max_search":[{"head":h,"new_pool_keys":v[0],"new_low_lines":v[1],"source_open_order_sha256":v[2]}
                    for h,v in enumerate(i["opening_order"])]}
        assert item["opening"]==opening
        for h,(rec,observed) in enumerate(zip(r["head_results"],item["head_results"],strict=True)):
            expect(observed,rec)
            raw=bytes.fromhex(observed["FP32_words_little_endian_hex"])
            assert len(raw)==512 and sha(raw)==rec["FP32_sha256"]
            assert r["independent_dense_RMS_upper_x1e8"][h]<=observed["dense_original_RMS_error_upper_times_1e8"]
            if k==KINDS[1]:
                assert observed["dense_original_RMS_error_upper_times_1e8"]<=5_000_000
        nr=norms if k==KINDS[1] else None
        shared=common(item,i,r,nr)
        private=None
        if arm!="cap":
            stops=[x["additional_K_probes"] for x in r["head_results"]]
            private=compact_ledger(item,p,nr,initial,groups,stops)
        else:
            assert item["compact_private_scratch"] is None
        scratch[k,arm]={"common_named_B":shared,"private":private}
        cases.append({"criterion":k,"arm":arm,"cold_B":r["cold_source_index_B"],"common_named_B":shared,
                      "private_peak_B":private["peak_named_B"] if private else 0,
                      "private_logical_B":private["logical_named_traffic_B"] if private else 0})
    for k in KINDS:
        full,eager=i["controls"][k]["full"],i["controls"][k]["eager"]
        controls=a["controls"][k]
        assert controls["all_decoded_K_words_verified_identical"]
        for lbl in ("append_complete_blocks","append_frozen_pool"):
            assert controls[lbl]==b[lbl]
        aa,ee=controls["full_key_issuer"],controls["eager"]
        expect(aa,{"all_original_K_B":n*256,"value_norm_metadata_B":full["norm_B"],"original_V_B":full["V_B"],
                   "cold_raw_score_index_and_KV_B":full["cold_B"],"bought_V_ID_union_sha256":full["V_IDs"],
                   "cold_whole_packed_K_plus_norm_and_V_B":full["cold_B"]-n*256+b["native_prefix"]["selected_B"]})
        expect(ee,{"actual_global_index_B":i["fine_B"],"actual_global_index_form":i["fine_format"],
            "actual_global_index_sha256":i["fine_sha256"],"bought_low_lines":p//4,"all_low_lines":p//4,
            "fixed_query_input_B":512,"fixed_FP32_output_B":1024,"best_global_eager_index_and_KV_B":eager["cold_B"],
            "best_global_eager_gate_plus_K_B":eager["cold_B"]-eager["V_B"],"original_K_B":eager["K_B"],
            "original_V_B":eager["V_B"],"original_key_rows":eager["K_rows"],"original_value_rows":eager["V_rows"],
            "value_norm_metadata_B":eager["norm_B"],"source_key_ID_sha256":eager["K_IDs"],"source_value_ID_sha256":eager["V_IDs"],
            "original_keys_after_max":i["initial_K_rows"]})
        for j in (0,1):
            f,e=full["heads"][j],eager["heads"][j]
            fh,eh=aa["heads"][j],ee["heads"][j]
            expect(fh,{"pool_retained":f["pool_retained"],"retained_ID_order_sha256":f["order"],"FP32_sha256":f["FP32_sha256"],
                       "unopened_upper_ticks":f["unopened_upper"],"retained_floor_ticks":f["retained_floor"]})
            expect(eh,{"pool_retained":e["pool_retained"],"retained_order_sha256":e["order"],"FP32_sha256":e["FP32_sha256"],
                  "eager_unopened_cap_lower_ticks":e["unopened_upper"],"sound_unopened_mass_upper_ticks":e["unopened_upper"],
                  "retained_weight_floor_ticks":e["retained_floor"],"retained_rounding_error_upper_ticks":e["rounding_allowance"],
                  "dense_actual_omitted_upper_ticks":e["dense_omitted"],"uncertain_stop_line_reads":0,"next_row_order_line_reads":0})
            if k==KINDS[1]:
                expect(eh,{"unopened_cap_norm_product_upper":e["unopened_norm_upper"],"retained_error_norm_product_upper":e["rounding_norm"],
                           "retained_lower_norm_product":e["retained_norm"],"retained_lower_squared_norm_product":e["retained_norm2"]})
            assert f["dense_RMS_upper_x1e8"]<=fh["dense_original_RMS_error_upper_times_1e8"]
            assert e["dense_RMS_upper_x1e8"]<=eh["dense_original_RMS_error_upper_times_1e8"]
            if k==KINDS[1]:
                assert max(eh["dense_original_RMS_error_upper_times_1e8"],fh["dense_original_RMS_error_upper_times_1e8"])<=5_000_000
    return cases


def run(digest):
    cap=manifest(digest)
    result=[]
    for layer in LAYERS:
        writer_path=SUBJECT/"results"/f"writer-{layer:02}.json"
        receipt_path=SUBJECT/"results"/f"receipt-{layer:02}.json"
        a=read(receipt_path)
        wr=read(writer_path)
        i=read(HERE/f"decisions-{layer:02}.json")
        b=read(HERE/f"backing-{layer:02}.json")
        expected=cap["captures"][f"layer-{layer:02}.npz"]["file_sha256"]
        assert a["capture_layer_sha256"]==wr["capture_layer_sha256"]==i["layer_sha256"]==b["layer_sha256"]==expected
        assert a["manifest_sha256"]==i["capture_manifest_sha256"]==b["capture_manifest_sha256"]==digest
        assert a["policy_sha256"]==file_hash(SUBJECT/"policy.sha256")
        assert a["writer_sha256"]==file_hash(writer_path)
        assert (wr["fine_seal_count"],wr["full_K_complete_block_count"],wr["initial_block_archive_descriptor_write_B"])==(127,128,128)
        assert wr["complete_fine_original_K_refetch_B"]==127*32768
        assert wr["append_block_events"]==b["blocks"]
        for fw,fb in zip(wr["fine_snapshot_events"],b["fine_snapshots"],strict=True):
            expect(fb,fw)
        for row in a["checks_against_preexisting_four_call_controls"]:
            assert all(all(item["checks"].values()) for item in row["checks"])
        old=read(SEARCH/"small-scratch-native"/"results"/f"receipt-{layer:02}.json")["calls"]
        for new,prior in zip(a["calls"][:4],old,strict=True):
            for ar,br in zip(new["compact"],prior["results"],strict=True):
                for field in ("arm","criterion","cold_source_index_B","charged_sources","opening","head_results","bought_K_ID_sha256",
                              "retained_ID_union_sha256","compact_private_scratch","common_scratch"):
                    assert ar[field]==br[field],(layer,new["rows"],field)
        source=arrays(cap,layer)
        checks=[]
        for actual,ind,bs in zip(a["calls"],i["calls"],b["calls"],strict=True):
            snap=b["fine_snapshots"][ind["pool"]//128-1]
            assert ind["fine_sha256"]==snap["selected_sha256"] and ind["fine_format"]==snap["format"]
            assert snap["norm_wire_sha256"]==ind["norm_wire_sha256"] and snap["spectrum_wire_sha256"]==ind["spectral_sha256"]
            cases=check_call(actual,ind,bs,source["value_words"])
            checks.append({"rows":ind["rows"],"compact":cases,"per_call_comparison_controls_checked":4})
        assert len(checks)==18 and [c["rows"]-1 for c in checks]==list(POSITIONS)
        result.append({"layer":layer,"author_receipt_sha256":file_hash(receipt_path),"author_writer_sha256":file_hash(writer_path),
                     "capture_layer_sha256":expected,"all_128_append_block_seals_all_seven_frames":True,
                     "all_127_fine_seals_both_global_candidates_checked":True,"calls":checks})
        print(f"Layer {layer} complete: writer and all 18 cold receipt groups matched",flush=True)
    return {"manifest_sha256":digest,"layers":result,"append_block_candidates":3*128*7,
            "prefix_candidates":3*18*7,"compact_head_vectors":3*18*6*2,
            "raw_full_head_vectors":3*18*2*2,"fine_eager_head_vectors":3*18*2*2}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest_sha256")
    p.add_argument("--output",type=Path,default=HERE/"reconciliation.json")
    a=p.parse_args()
    write(a.output,run(a.manifest_sha256))
