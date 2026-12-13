"""Exhaustive reconciliation of independent measurements, the sealed writer/decisions, and all four tables."""
import argparse
from collections import Counter
import csv
from pathlib import Path

import charges
import streams
import wire
from charges import EVERY, FINE, FORMATS, FULL, KINDS, METHODS, NEW, PERIODS, REQUESTED
from streams import HERE, LAYERS, POSITIONS, PREVIOUS, SEARCH, SUBJECT, file_hash, read, write

SCHEDULE = {NEW:"append_fine_frames", REQUESTED:"requested_pools", EVERY:"every_fine_seal"}
STAGES = {"build_B":"build_B","cold_B":"cold_sum_B","life_B":"build_plus_cold_B","inclusive_B":"with_common_ingress_and_Q_output_B"}
CONTROLS = ("cap","fine_eager",*FULL)
FINE_FIELDS = {"original_K_B":"original_sealed_K_B", "descriptor_read_B":"descriptor_prior_read_B",
               "descriptor_write_B":"descriptor_write_B", "frame_write_B":"frame_write_B",
               "previous_directory_read_B":"directory_prior_line_read_B","directory_write_B":"directory_line_write_B"}
SPECTRUM_FIELDS = {"descriptor_read_B":"spectral_descriptor_prior_reads_B","descriptor_write_B":"spectral_descriptor_writes_B",
    "mean_write_B":"spectral_immutable_mean_writes_B","previous_radius_read_B":"spectral_prior_radius_line_reads_B",
    "radius_write_B":"spectral_radius_line_writes_B"}
NORM_FIELDS={"original_V_B":"original_V_read_for_sealed_norms_B","norm_write_B":"immutable_norm_writes_B"}


def rename(row,field_map):
    assert set(row) == set(field_map)
    return {field_map[k]:v for k,v in row.items()}


def candidate(row):
    return {"encoding":row["codec"],"layout":row["layout"],"payload_B":row["payload_B"],
            "frame_B":row["frame_B"],"frame_sha256":row["sha256"]}


def cold_sources(src):
    return {"fine_"+k:v for k,v in src.items()}


def expected_view(review, events):
    return {"count":review["blocks"],"prefix_grid":review["grid"],"sources":cold_sources(review["sources"]),
        "cold_fine_B":review["cold_B"],"stored_prefix_sha256":review["wire_sha256"],
        "legacy_planes_sha256":review["canonical_sha256"],"legacy_decoded_payload_B":review["canonical_B"],
        "largest_frame_B":review["max_frame_B"],"literal_frame_count":sum(x["winner"]["codec"]==0 for x in events),
        "nibble_frame_count":sum(x["winner"]["layout"]==1 for x in events),
        "zlib_payload_input_B":sum(x["winner"]["payload_B"] for x in events if x["winner"]["codec"]==1),
        "inverse_fine_output_B":len(events)*8704,
        "retained_descriptor_and_directory_during_decode_B":review["sources"]["descriptor_B"]+review["sources"]["directory_B"]}


def check_archive(layer, subject_summary, expected_checks, where):
    saved=read(SUBJECT/"results"/f"writer-{layer:02}.json")
    local=read(where/f"streams-{layer:02}.json")
    assert saved["all_seal_prefixes_checked"]==len(saved["events"])==len(local["events"])==127
    assert (saved["initial_fine_descriptor_B"],saved["initial_spectral_descriptor_B"]) == (local["initial_writes_B"]["fine"], local["initial_writes_B"]["spectral"])
    assert saved["sealed_original_K_B"]==sum(ev["writes"]["fine"]["original_K_B"] for ev in local["events"])
    assert saved["capture_layer_sha256"]==file_hash(streams.CAPTURE/f"layer-{layer:02}.npz")
    results_dir=SUBJECT/"results"/f"layer-{layer:02}"
    selected=Counter()
    with (results_dir/"frames.bin").open("rb",buffering=0) as body:
        for j,(a,b) in enumerate(zip(local["events"],saved["events"],strict=True)):
            begin=a["end"]-a["winner"]["frame_B"]
            actual=wire.exact_read(body,begin,a["end"]-begin)
            canonical,e=wire.inverse(actual,j)
            assert wire.sha(actual)==a["winner"]["sha256"] and wire.sha(canonical)==a["raw_fine_sha256"]
            assert e==a["block_grid"]
            decoded={"seal":j+1,"first_row":a["first_row"],"start_B":begin,"end_B":a["end"],
                "block_grid":a["block_grid"],"prefix_grid":a["prefix_grid"],"directory_extent_B":wire.aligned((j+1)*8),
                "canonical_fine_sha256":a["raw_fine_sha256"],"descriptor_sha256":a["descriptor_sha256"],
                "directory_sha256":a["directory_sha256"],"frame_stream_sha256":a["frame_prefix_sha256"],
                "selected":candidate(a["winner"]),"candidates":[candidate(v) for v in a["trials"]],
                "two_DEFLATE_input_B":2*8704,"four_inverse_output_B":4*8704,
                "four_inverse_payload_input_B":sum(t["payload_B"] for t in a["trials"]),
                "immutable_norm_packet_sha256":a["norm_sha256"],"spectral_mean_sha256":a["mean_sha256"],
                "spectral_radius_sha256":a["radius_sha256"],"writer":rename(a["writes"]["fine"],FINE_FIELDS),
                "spectral":rename(a["writes"]["spectral"],SPECTRUM_FIELDS),"norm":rename(a["writes"]["norm"],NORM_FIELDS)}
            assert b==decoded,(layer,j,"writer event")
            selected[a["winner"]["layout"],a["winner"]["codec"]]+=1
        assert body.read(1)==b""
    prefix_checked=[]
    for g in (31,127):
        paths=[results_dir/f"root-{g:03}.bin",results_dir/f"ends-{g:03}.bin",results_dir/"frames.bin"]
        assert paths[0].stat().st_size==128 and paths[1].stat().st_size==wire.aligned(g*8)
        _,disk=wire.read_paths(paths,g)
        data=local["views"][str(g)]
        assert disk==data["index"]
        ev=local["events"][:g]
        got=expected_view(disk,ev)
        legacy=data["legacy"]
        info={**got,"historical_archive_sha256":legacy["sha256"],"historical_archive_B":legacy["global_frame_B"],
              "historical_layout":legacy["layout"],"legacy_words_equal_historical_index":True}
        assert saved["queried_views"][str(g)]==info
        counts=Counter((a["winner"]["layout"],a["winner"]["codec"]) for a in ev)
        fields={"cold_fine_B":got["cold_fine_B"],"global_fine_B":legacy["global_frame_B"],
            "decoded_legacy_payload_B":got["legacy_decoded_payload_B"],"largest_frame_B":got["largest_frame_B"],
            "min_frame_B":min(a["winner"]["frame_B"] for a in ev),
            "codec_counts":dict(plane_literal=counts[0,0],plane_zlib9=counts[0,1],nibble_literal=counts[1,0],nibble_zlib9=counts[1,1]),
            "append_cap_fine_build_B":local["initial_writes_B"]["fine"]+sum(sum(a["writes"]["fine"].values()) for a in ev),
            "two_DEFLATE_input_B":2*8704*g,"four_inverse_output_B":4*8704*g}
        assert fields==subject_summary["fine_archives"][str(layer)][str(g)]
        prefix_checked.append({"count":g,"disk_prefix_sha256":disk["wire_sha256"],"canonical_legacy_sha256":disk["canonical_sha256"]})
    assert expected_checks["all_six_deposited_archive_prefixes_checked_by_alternate_slot_decoder"][str(layer)]==prefix_checked
    return local,{"plane_zlib9":selected[0,1],"nibble_zlib9":selected[1,1],"literal":selected[0,0]+selected[1,0]}


def get_bills(b):
    names={"descriptor_B":"fine_descriptor_B","directory_B":"fine_directory_B","frames_B":"fine_frames_B",
           "spectral_B":"spectral_summary_B","norm_B":"value_norm_metadata_B","original_K_B":"original_K_B",
           "original_V_B":"original_V_B","tape_B":"external_tape_B"}
    return rename(b,names)


def check_issuance(layer,local,where):
    fresh=read(where/f"ports-{layer:02}.json")
    src=read(SUBJECT/"results"/f"receipt-{layer:02}.json")
    old=read(SEARCH/"decode-workload"/"results"/f"receipt-{layer:02}.json")
    oracle=read(PREVIOUS/f"decisions-{layer:02}.json")
    assert src["writer_sha256"]==file_hash(SUBJECT/"results"/f"writer-{layer:02}.json")
    assert src["historical_decisions_sha256"]==file_hash(SEARCH/"decode-workload"/"results"/f"receipt-{layer:02}.json")
    assert src["capture_manifest_sha256"]==streams.CAP_DIGEST
    lookup={(r["position"],r["criterion"],r["arm"]):r for r in fresh["calls"]}
    assert len(lookup)==len(fresh["calls"])==144
    maxratio=(0,1)
    maxerr=0
    for j,c in enumerate(src["calls"]):
        pos=POSITIONS[j]
        g=(pos+1-64)//128
        assert (c["position"],c["rows"],c["eligible_count"])==(pos,pos+1,g)
        for a in c["decisions"]:
            arm,kind=a["method"],a["criterion"]
            o=lookup[pos,kind,arm]
            assert a["status"]=="issued" and a["all_paid_IDs_orders_integer_gates_dense_audits_and_output_words_match"]
            assert a["cold_B"]==o["total_B"] and a["sources"]==get_bills(o["bill"])
            assert a["bought_K_ID_sha256"]==o["paid_K"] and a["bought_V_ID_sha256"]==o["paid_V"]
            assert a["cold_archive"]==expected_view(o["cold_view"],local["events"][:g])
            assert (a["source_port_caches_B"],a["max_K_gather_payload_B"],a["max_V_gather_payload_B"])==(
                o["combined_port_cache_B"],o["max_K_gather_B"],o["max_V_gather_B"])
            ori=old["calls"][j]
            verified=oracle["calls"][j]
            if arm=="fine_eager":
                och=ori["controls"][kind]["eager"]["heads"]
                rh=verified["controls"][kind]["eager"]["heads"]
                bounds=[x["dense_RMS_upper_x1e8"] for x in rh]
                mass=[(x["dense_omitted"],x["retained_floor"]) for x in rh]
            else:
                compact=next(x for x in ori["compact"] if (x["arm"],x["criterion"])==(arm,kind))
                och=compact["head_results"]
                independent=next(x for x in verified["compact"] if (x["arm"],x["criterion"])==(arm,kind))
                rh=independent["head_results"]
                bounds=independent["independent_dense_RMS_upper_x1e8"]
                mass=[(x["dense_omitted_upper_ticks"],x["retained_lower_ticks"]) for x in rh]
                assert a["initial_unopened_bounds_by_head"]==o["details"]["initial_bounds"]
                assert a["common_scratch"]==o["details"]["common_scratch"] and a["compact_private_scratch"]==o["details"]["private_scratch"]
                opening=dict(a["opening"])
                assert opening.pop("base_code_B")==o["cold_view"]["cold_B"]
                assert opening.pop("base_wire_sha256")==o["cold_view"]["wire_sha256"]
                assert opening.pop("base_layout")=="append_fine_frames"
                assert opening.pop("frozen_firstlevel_source_index_B")==o["cold_view"]["cold_B"]+256*(opening["initial_K"]+opening["initial_V"])
                assert opening==o["details"]["opening"]
            assert a["heads"]==och
            for authority,real,words,limit,ratio in zip(a["heads"],o["heads"],o["output_words"],bounds,mass,strict=True):
                assert all(authority[k]==v for k,v in real.items())
                assert wire.sha(bytes.fromhex(words))==authority["FP32_sha256"] and len(bytes.fromhex(words))==512
                assert limit<=authority["dense_original_RMS_error_upper_times_1e8"]
                if kind==KINDS[0]:
                    left,right=ratio
                    assert 39*left<=right
                    frac=(left,right+left)
                    if frac[0]*maxratio[1]>maxratio[0]*frac[1]:
                        maxratio=frac
                else:
                    assert limit<=authority["dense_original_RMS_error_upper_times_1e8"]<=5_000_000
                    maxerr=max(maxerr,limit)
    return fresh,{"max_direct_ordinary_mass_fraction_upper":list(maxratio),"max_direct_RMS_upper_times_1e8":maxerr}


def normalized_build(b, fmt):
    old=fmt!=NEW
    base={"norm_original_V_B":"original_V_read_for_sealed_norms_B","norm_norm_write_B":"immutable_norm_writes_B",
          "original_K_entire_prefix_B":"whole_prefix_original_K_reads_B","publication_entire_prefix_B":"whole_prefix_selected_frame_writes_B",
          "full_K_initial_B":"block_archive_initial_descriptor_write_B","raw_fine_block_write_B":"raw_fine_immutable_writes_B",
          "raw_complete_index_read_B":"global_raw_fine_snapshot_reads_B","global_complete_index_write_B":"global_selected_fine_snapshot_writes_B",
          "spectral_initial_B":"spectral_descriptor_writes_including_initial_B" if old else "initial_spectral_descriptor_B"}
    base.update({"spectral_"+k:v for k,v in SPECTRUM_FIELDS.items()})
    if old:
        base["spectral_descriptor_write_B"]="spectral_descriptor_writes_including_initial_B"
        base.update(fine_original_K_B="raw_original_K_at_fine_seals_B",fine_initial_B="fine_descriptor_writes_including_initial_B",
            fine_descriptor_read_B="fine_descriptor_prior_reads_B",fine_descriptor_write_B="fine_descriptor_writes_including_initial_B")
    else:
        base.update({"fine_"+k:v for k,v in FINE_FIELDS.items()})
        base["fine_initial_B"]="initial_fine_descriptor_B"
    for key in ("descriptor_prior_read_B","descriptor_write_B","directory_line_write_B","directory_prior_line_read_B",
                "frame_write_B","original_K_refetch_B"):
        base["full_K_"+key]="block_archive_"+key
    normalized=Counter()
    for k,v in b.items():
        normalized[base[k]]+=v
    return dict(normalized)


def csv_rows(name):
    with (SUBJECT/name).open(newline="") as f:
        return list(csv.DictReader(f))


def compare_costs(a,summary,checks,where):
    def layer_name(l):
        return str(l) if l!="all" else "all_three_layers"
    matrix={(layer_name(r["layer"]),r["phase"],r["criterion"],SCHEDULE[r["format"]]):r for r in a["phases"]}
    days={(str(r["layer"]),r["position"],r["criterion"],
            SCHEDULE[NEW] if r["format"]==NEW else "old_global_both_schedules"):r for r in a["per_call_costs"]}
    cold_csv=csv_rows("calls.csv")
    assert len(cold_csv)==len(days)==216
    for r in cold_csv:
        x=days[str(r["layer"]),int(r["position"]),r["criterion"],r["fine_publication"]]
        assert int(r["rows"])==int(r["position"])+1
        assert all(int(r[m])==sum(x["bills"][m].values()) for m in METHODS)
    life_csv=csv_rows("lifecycle.csv")
    assert len(life_csv)==len(summary["lifecycles"])==len(matrix)*9==648
    lifecycle=set()
    for marked,r in zip(life_csv,summary["lifecycles"],strict=True):
        assert all(str(r[k])==v for k,v in marked.items())
        scope=str(r["layer"])
        key=(scope,r["phase"],r["criterion"],r["fine_publication"])
        m=r["method"]
        assert (*key,m) not in lifecycle
        lifecycle.add((*key,m))
        source=matrix[key]
        cell=source["methods"][m]
        assert all(r[k]==cell[f] for f,k in STAGES.items())
        assert r["common_original_KV_ingress_B"]==source["common"]["common_KV_ingress_B"]
        assert r["common_query_plus_output_B"]==source["common"]["common_Q_and_FP32_output_B"]
        if scope!="all_three_layers":
            assert r["build_ledger"]==normalized_build(cell["build_components"],source["format"]),(key,m,r.get("build_ledger"),cell)
    snapshots={}
    for l in LAYERS:
        local=read(where/f"streams-{l:02}.json"); ports=read(where/f"ports-{l:02}.json")
        back=read(PREVIOUS/f"backing-{l:02}.json"); dec=read(PREVIOUS/f"decisions-{l:02}.json")
        per=charges.collect_cold(ports,local,back,dec)
        for k in range(1,17):
            for kind in KINDS:
                for fmt in FORMATS:
                    cell,_=charges.phase(local,back,per,list(range(2,k+2)),kind,fmt)
                    snapshots[str(l),kind,SCHEDULE[fmt],k]={m:cell[m]["life_B"] for m in METHODS}
    for k in range(1,17):
        for kind in KINDS:
            for fmt in FORMATS:
                snapshots["all_three_layers",kind,SCHEDULE[fmt],k]={
                    m:sum(snapshots[str(l),kind,SCHEDULE[fmt],k][m] for l in LAYERS) for m in METHODS}
    for line in a["long_running_totals"]:
        assert line["methods"]==snapshots[layer_name(line["layer"]),line["criterion"],SCHEDULE[NEW],line["completed"]]
    curves=csv_rows("cumulative.csv")
    assert len(curves)==len(snapshots)==384
    for r in curves:
        key=r["layer"],r["criterion"],r["fine_publication"],int(r["count"])
        assert all(int(r[m])==snapshots[key][m] for m in METHODS)
    mixed=csv_rows("heterogeneous.csv")
    assert len(mixed)==len(summary["descriptive_append_K_0_13_and_cap_27"])==18
    for x,r in zip(mixed,summary["descriptive_append_K_0_13_and_cap_27"],strict=True):
        assert all(str(r[k])==v for k,v in x.items())
        ls=[matrix[str(l),r["phase"],r["criterion"],r["fine_publication"]]["methods"][m] for l,m in ((0,"append_complete_blocks"),(13,"append_complete_blocks"),(27,"cap"))]
        fixed=matrix["all_three_layers",r["phase"],r["criterion"],r["fine_publication"]]["methods"]["quadratic"]
        assert all(r[k]==sum(row[z] for row in ls) for z,k in STAGES.items())
        assert r["hybrid_minus_fixed_quadratic_lifecycle_B"]==r["build_plus_cold_B"]-fixed["life_B"]
    assert len(summary["comparisons"])==len(matrix)*2
    for r in summary["comparisons"]:
        m=matrix[str(r["layer"]),r["phase"],r["criterion"],r["fine_publication"]]["methods"]
        metric="life_B" if r["metric"]=="build_plus_cold_B" else "cold_B"
        assert r["metric"]==STAGES[metric]
        minimum=min(m[c][metric] for c in CONTROLS)
        assert r["lowest_fixed_controls"]==[c for c in CONTROLS if m[c][metric]==minimum]
        assert r["quadratic_margin_vs_lowest_control_B"]==minimum-m["quadratic"][metric]
        assert r["same_fine_cap_minus_quadratic_B"]==m["cap"][metric]-m["quadratic"][metric]
        assert r["same_fine_chord_minus_quadratic_B"]==m["chord"][metric]-m["quadratic"][metric]
    for r in checks["shared_storage_effect"]:
        base=matrix[r["layer"],r["phase"],r["criterion"],r["against_global"]]["methods"]
        now=matrix[r["layer"],r["phase"],r["criterion"],SCHEDULE[NEW]]["methods"]
        for m in FINE:
            assert all(r["identical_new_minus_old_for_all_four_fine_backed_methods_B"][field]==now[m][k]-base[m][k] for k,field in STAGES.items())
    for r in checks["fixed_arm_opposed_to_registered_controls"]:
        l,kind,arm=r["layer"],r["criterion"],r["arm"]
        wins=[j for j in range(1,17) if snapshots[l,kind,SCHEDULE[NEW],j][arm] < min(
              snapshots[l,kind,SCHEDULE[NEW],j][c] for c in CONTROLS)]
        pts=[c for (layer,pos,crit,fmt),c in days.items() if pos>=16384 and crit==kind and fmt==SCHEDULE[NEW] and (layer==l or l=="all_three_layers")]
        inc=sum(sum(p["bills"][arm].values())<min(sum(p["bills"][c].values()) for c in CONTROLS) for p in pts)
        assert r["strictly_winning_long_cumulative_counts"]==wins and r["individual_call_count"]==len(pts)
        assert r["cold_individual_calls_strictly_beating_fixed_controls"]==inc
    return {"per_call_nine_method_rows":len(days),"per_call_costs":len(days)*9,"lifecycle_method_rows":len(life_csv),
            "cumulative_nine_method_rows":len(curves),"cumulative_costs":len(curves)*9,
            "mixed_method_rows":len(mixed),"fixed_comparisons":len(summary["comparisons"]),
            "common_format_comparisons":len(checks["shared_storage_effect"]),"fixed_arm_subgroup_comparisons":len(checks["fixed_arm_opposed_to_registered_controls"])}


def mrange(vals):
    data = list(vals)
    return [min(data), max(data)]


def memory(layer,ports,checks,where):
    m=read(where/f"allocations-{layer:02}.json")
    claimed=checks["terminal_scratch"][str(layer)]
    rows=[r for r in ports["calls"] if r["position"]>=16384 and r["arm"]=="quadratic"]
    assert len(rows)==32
    samples=m["repeated_registered_sections"]
    assert claimed=={"decode_sample_traced_peaks_B":{k:v["deposited"]["traced_peak_B"] for k,v in samples.items() if k.startswith("decode_pool")},
       "fine_seal_encode_sample_traced_peaks_range_B":mrange(v["deposited"]["traced_peak_B"] for k,v in samples.items() if k.startswith("original_K")),
       "spectrum_sample_traced_peaks_range_B":mrange(v["deposited"]["traced_peak_B"] for k,v in samples.items() if k.startswith("shared_block")),
       "long_quadratic_common_named_payload_range_B":mrange(r["details"]["common_scratch"]["sum_named_common_buffers_B"] for r in rows),
       "long_quadratic_private_logical_access_range_B":mrange(r["details"]["private_scratch"]["private_accesses"]["logical_total_B"] for r in rows),
       "long_quadratic_private_payload_peak_bound_range_B":mrange(r["details"]["private_scratch"]["private_buffer_peak_including_fused_tile_upper_B"] for r in rows),
       "long_quadratic_source_port_cached_native_payload_range_B":mrange(r["combined_port_cache_B"] for r in rows)}
    return {"registered_peaks_reproduced_exactly":sum(r["repeat_minus_deposited_peak_B"]==0 for r in samples.values()),
            "registered_peak_differences_B":{k:v["repeat_minus_deposited_peak_B"] for k,v in samples.items() if v["repeat_minus_deposited_peak_B"]},
            "max_K_gather_B":max(r["max_K_gather_B"] for r in rows),"max_V_gather_B":max(r["max_V_gather_B"] for r in rows),
            "quadratic_private_logical_sum_by_criterion":{k:sum(r["details"]["private_scratch"]["private_accesses"]["logical_total_B"] for r in rows if r["criterion"]==k) for k in KINDS},
            "independent_decoder":m["separate_independent_decoder"]}


def run(where):
    assert file_hash(SUBJECT/"SHA256SUMS")==streams.SUBJECT_INDEX
    assert __debug__
    accountant=read(where/"accounting.json")
    summary,checks=read(SUBJECT/"summary.json"),read(SUBJECT/"author-checks.json")
    assert checks["decisions"]==summary["outcomes"]=={"attempted_decisions":432,"failed_decisions":0,"verified_heads":864}
    assert summary["failures"]==[] and summary["capture_manifest_sha256"]==streams.CAP_DIGEST
    layer_rec={}
    for l in LAYERS:
        local,counts=check_archive(l,summary,checks,where)
        ports,dense=check_issuance(l,local,where)
        seven=read(where/f"controls-{l:02}.json")
        full=read(where/f"full-issuer-{l:02}.json")
        assert len(full["calls"])==180
        cells={(c["position"],c["criterion"],m):b for c in accountant["per_call_costs"] if c["format"]==NEW and c["layer"]==l for m,b in c["bills"].items()}
        assert all(r["bill"]==cells[r["position"],r["criterion"],r["method"]] for r in full["calls"])
        layer_rec[l]={"winner_counts":counts,"direct_prior_dense_audits":dense,"control_roundtrips":seven["strict_original_K_roundtrips"],
                      "fresh_full_K_two_head_calls":len(full["calls"]),"memory":memory(l,ports,checks,where)}
    return {"subject_index":streams.SUBJECT_INDEX,"capture_index":streams.CAP_DIGEST,"per_layer":layer_rec,
            "actual_fine_backed_two_head_decisions":432,"fine_backed_FP32_words":432*2*128,
            "actual_full_K_two_head_decisions_across_five_formats":540,"full_K_FP32_words_including_repeated_issuers":540*2*128,
            "archive_seals":381,"fine_candidate_roundtrips":4*381,"tables":compare_costs(accountant,summary,checks,where),
            "frozen_review_code_index":file_hash(HERE/"design.sha256"),"input_index":file_hash(HERE/"inputs.sha256"),
            "primary":{k:next(r["methods"] for r in accountant["phases"] if (r["layer"],r["phase"],r["criterion"],r["format"])==("all","long_sixteen",k,NEW)) for k in KINDS}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--receipts",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    write(a.output,run(a.receipts))
